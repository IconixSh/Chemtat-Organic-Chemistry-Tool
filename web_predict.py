import base64
import json
import sys
from urllib.parse import quote
from urllib.request import urlopen

from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from chemistry import (Chem, FALLBACK_NUCS, SOLVENTS, aromatic_strokes, best_leaving_group,
                       alkene_preferences, elimination_products, has_benzene_ring, library_donor, model, score_substitution, products, substitution_rates)
from trajectory import Trajectory
from elimination_trajectory import EliminationTrajectory
from local_naming import parse_names


def drawing(mol):
    drawer = rdMolDraw2D.MolDraw2DSVG(420, 250)
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return "data:image/svg+xml;base64," + base64.b64encode(drawer.GetDrawingText().encode()).decode()


def resolve_structure(name):
    name = name.strip()
    if not 0 < len(name) <= 160:
        raise ValueError("Enter a substrate name or SMILES (up to 160 characters).")
    parser = Chem.SmilesParserParams()
    parser.parseName = False
    mol = Chem.MolFromSmiles(name,parser)
    if mol is None:
        local = parse_names([name]).get(name)
        if local:
            mol = Chem.MolFromSmiles(local)
    if mol is None:
        try:
            with urlopen("https://opsin.ch.cam.ac.uk/opsin/" + quote(name, safe="") + ".json", timeout=8) as r:
                mol = Chem.MolFromSmiles(json.load(r)["smiles"])
        except Exception as exc:
            raise ValueError("Could not resolve this name. Try entering its SMILES.") from exc
    if mol is None or mol.GetNumAtoms() > 80:
        raise ValueError("Enter a supported molecule with at most 80 heavy atoms.")
    return mol


def calculate(data):
    mol = resolve_structure(data["substrate"])
    sub_smiles = Chem.MolToSmiles(mol)
    donor_index=None
    if data.get("nucleophileSmiles"):
        donor,idx=library_donor(data["nucleophileSmiles"])
        nuc_smiles=Chem.MolToSmiles(donor,rootedAtAtom=idx,canonical=False)
        donor_index=0
    else:
        nuc_smiles = FALLBACK_NUCS[data["nucleophile"].lower()]
    solvent, nuc_strength, temp = data["solvent"], data["strength"], data["temperature"]
    pred, mol, evidence, allylic = score_substitution(sub_smiles, solvent, nuc_strength, temp)
    if pred is None:
        raise ValueError("Choose an alkyl halide or activated alcohol with a leaving group on an sp3 carbon, and a supported solvent. Aryl and vinylic halides require different chemistry.")
    reaction = data.get("reaction", "Compare pathways")
    mechanism = reaction if reaction in ("E1","E2") else data.get("mechanism", "Automatic")
    if mechanism not in ("Automatic", "E1", "E2"):
        raise ValueError("Select Automatic, E1 or E2.")
    candidates = []
    uncertainties = []
    center = best_leaving_group(mol).GetNeighbors()[0]
    rates=substitution_rates(center)
    ring_junction=sum(b.IsInRing() for b in center.GetBonds())>=3
    carbon_neighbors = sum(n.GetAtomicNum()==6 for n in center.GetNeighbors())
    if allylic:
        uncertainties.append("SN1 allows resonance-site capture at either allylic terminus. Regioisomer proportions and SN2-prime competition require additional evidence.")
    if center.IsInRing():
        uncertainties.append("Ring conformation affects backside access and E2 geometry. Conformer sampling cannot establish experimental selectivity.")
    if rates["cyclopropylcarbinyl"]:
        uncertainties.append("The cyclopropylcarbinyl ion can interconvert with rearranged ions. Only direct substitution connectivity is displayed for SN1.")
    if sum(b.GetBondType()==Chem.BondType.DOUBLE for b in mol.GetBonds()) >= 2:
        uncertainties.append("Multiple double bonds are present. Direct pathways retain spectator bonds; competing additions, isomerization and E/Z ratios are unresolved.")
    if best_leaving_group(mol).GetSymbol()=="O":
        uncertainties.append("Alcohol departure assumes activation. The model does not simulate acid-base equilibria or specify an activator.")
    if carbon_neighbors <= 1 and not rates["sn1"]:
        uncertainties.append("Formation of an unstabilized primary or methyl carbocation is unfavorable. Any SN1 candidate here is especially uncertain.")
    unsupported_cation = not rates["sn1"]
    illustrative_sn1 = reaction == "SN1" and unsupported_cation
    if (nuc_smiles in ("O","CO","CCO","N") or donor_index is not None and donor.GetAtomWithIdx(idx).GetFormalCharge()==0) and mechanism == "Automatic":
        uncertainties.append("Substitution shows the immediate charged adduct. A donor bearing hydrogen can subsequently lose a proton.")
    if mechanism == "Automatic":
        for product, shift, score in products(sub_smiles,nuc_smiles,rearr=True,donor_index=donor_index):
            if rates["cyclopropylcarbinyl"]:
                if shift!="no shift":continue
            elif (unsupported_cation and not illustrative_sn1) or (carbon_neighbors<=1 and rates["sn1Trend"]=="geometry-dependent" and shift!="four-to-five ring expansion"):
                continue
            candidates.append((product,f"SN1 via {shift}",max(1,score)))
        if rates["sn2"]:
            for product, _, _ in products(sub_smiles,nuc_smiles,rearr=False,donor_index=donor_index):
                candidates.append((product,"SN2 (direct)",1))
    if mechanism != "Automatic" or pred["E1/E2"] > 0:
        alkenes = elimination_products(sub_smiles)
        if not alkenes and mechanism != "Automatic":
            if ring_junction:
                raise ValueError("No ordinary elimination product is predicted. A double bond at this small bridged ring junction is too strained.")
            raise ValueError("Elimination requires an alkyl halide with a hydrogen on an adjacent sp3 carbon.")
        stabilized = bool(rates["sn1"])
        paths = (["E1","E2"] if stabilized else ["E2"]) if mechanism=="Automatic" else [mechanism]
        for product in alkenes:
            for path in paths:
                candidates.append((product,path,1))
    solvent_type = SOLVENTS[solvent]["type"]
    solvent_reason = {
        "polar_protic": "can stabilize the ions formed during SN1",
        "polar_aprotic": "can leave anionic nucleophiles more available for SN2",
        "nonpolar": "provides little stabilization for separated ions",
    }[solvent_type]
    context = f"{solvent} {solvent_reason}. "
    if nuc_strength == "strong":
        context += "The strong nucleophile setting favors SN2. "
    elif nuc_strength == "weak":
        context += "The weak nucleophile setting favors SN1 in this model. "

    rows = []
    ring_strokes = aromatic_strokes(mol)
    for product, path, weight in candidates:
        row = dict(path=path, smiles=Chem.MolToSmiles(product), family=path.split()[0], weight=weight, percent=None,
                   image=drawing(product), frames=[], aromaticStrokes=ring_strokes,
                   hasBenzene=has_benzene_ring(mol) or has_benzene_ring(product))
        try:
            leaving = best_leaving_group(mol).GetIdx()
            reagent = Chem.MolFromSmiles(nuc_smiles)
            if path in ("E1", "E2"):
                track = EliminationTrajectory(mol,reagent,product,leaving,path,model,donor_index)
                row["cameraAtoms"] = track.camera_atoms
            else:
                if rates["cyclopropylcarbinyl"] and path.startswith("SN1"):
                    raise ValueError("A simple localized carbocation trajectory cannot represent delocalization into the adjacent cyclopropane.")
                if ring_junction and path.startswith("SN1"):
                    raise ValueError("This is a possible connectivity only. The cage may prevent a planar carbocation or allow neighboring bonds to participate.")
                if path.endswith("allylic resonance capture"):
                    raise ValueError("Capture at the other allylic terminus shifts the double bond. The product drawing shows that change.")
                if path.endswith("four-to-five ring expansion"):
                    raise ValueError("A neighboring ring bond migrates and expands the four-membered ring. The drawing shows the expanded product.")
                track = Trajectory(mol,reagent,product,leaving,path,model)
                row["cameraAtoms"] = {"nucleophile": track.donor, "target": track.target,
                                      "leaving group": track.leaving, "reaction center": track.center}
                if track.group is not None:
                    row["cameraAtoms"]["migrating atom"] = track.group
                row["teachingPoints"] = track.teaching_points()
            row["radii"] = track.radii.tolist()
            reagent_role="base" if path in ("E1","E2") else "nucleophile"
            donor_terms=[reagent_role,"incoming donor",CalcMolFormula(reagent)]
            donor_terms.extend(name for name,smiles in FALLBACK_NUCS.items()
                               if Chem.CanonSmiles(smiles)==Chem.MolToSmiles(reagent))
            row["textTargets"]=[
                dict(terms=["substrate",CalcMolFormula(mol)],atoms=list(range(track.offset))),
                dict(terms=donor_terms,atoms=list(range(track.offset,len(track.atoms))))]
            row["multipleBonds"] = [
                [bond.GetBeginAtomIdx()+offset, bond.GetEndAtomIdx()+offset, bond.GetBondTypeAsDouble()]
                for fragment, offset in ((mol,0),(reagent,track.offset))
                for bond in fragment.GetBonds() if bond.GetBondTypeAsDouble()>1
            ]
            for i in range(101):
                atoms, xyz, bonds, partial, contacts, note, *extra = track.frame(i/100)
                row["frames"].append([atoms, xyz.round(3).tolist(), bonds, partial, contacts, note, *extra])
        except (RuntimeError, ValueError, IndexError, StopIteration) as exc:
            row["frames"] = []
            if path=="E2" and "anti-periplanar" in str(exc):
                uncertainties.append(f"E2 toward {row['smiles']}: no anti-periplanar hydrogen was found in the sampled ring conformers. This candidate is excluded from scoring; this search alone cannot prove it impossible.")
                continue
            row["geometryNote"] = str(exc) or "Could not generate this geometry."
        if mechanism != "Automatic":
            row["percent"] = None
        rows.append(row)
    families = {}
    for row in rows:
        families.setdefault(row["family"], []).append(row)
    scores, explanations = {}, {}
    if "E1" in families:
        uncertainties.append("Only direct E1 elimination is enumerated. Carbocation rearrangements could produce other alkenes.")
    if any(f in families for f in ("E1","E2")):
        uncertainties.append("Alkene connectivity is modeled. Base size, conformer populations, E/Z ratios and regioisomer yields are unresolved.")
    if mechanism=="Automatic" and (ring_junction or rates["cyclopropylcarbinyl"]):
        context+=" Relative pathway shares are unresolved because ring geometry and neighboring bonds affect ionization."
        if reaction in ("SN1","SN2"): rows=[r for r in rows if r["family"]==reaction]
    elif mechanism == "Automatic" and not illustrative_sn1:
        elimination = [f for f in families if f in ("E1","E2")]
        raw = {f: pred[f] if f in ("SN1","SN2") else pred["E1/E2"]/len(elimination)
               for f in families}
        total = sum(raw.values()) or 1
        for family, members in families.items():
            share = 100*raw[family]/total
            scores[family] = round(share,1)
            if family in ("SN1","SN2"):
                reason = evidence
            else:
                reason = ("High temperature adds a fixed elimination weight of 50. "
                          f"It is divided among {len(elimination)} eligible elimination mechanism(s). "
                          "This rule cannot distinguish E1 from E2 selectivity when both qualify.")
            reason += f" {family} contributes {raw[family]:.2f} of {total:.2f} total mechanism weight."
            others = [f"{f} ({100*w/total:.1f}%)" for f,w in raw.items() if f!=family]
            if family in ("SN1","SN2") and {"SN1","SN2"} <= raw.keys():
                competitor = "SN2" if family=="SN1" else "SN1"
                ranking = ("higher than" if raw[family]>raw[competitor] else
                           "lower than" if raw[family]<raw[competitor] else "level with")
                reason += f" The combined rules rank {family} {ranking} {competitor} under these inputs."
            if others:
                reason += " Other modeled shares: " + ", ".join(others) + "."
            explanations[family] = reason
            subtotal = sum(r["weight"] for r in members)
            for row in members:
                row["percent"] = round(share*row["weight"]/subtotal,1)
                split = ("SN1 candidates divide its share using the model’s carbocation stability points. Carbon neighbors and adjacent pi systems add points; an alkyl migration costs one carbon neighbor at the donor."
                         if family=="SN1" else "Eligible products divide this mechanism's share equally.")
                row["explanation"] = (f"{row['path']} receives {row['weight']} of {subtotal} within-path points. "
                                      f"{split} " + reason)
        rows.sort(key=lambda row:-row["percent"])
        if reaction in ("SN1","SN2"):
            rows = [r for r in rows if r["family"]==reaction]
    elif illustrative_sn1:
        rows = [r for r in rows if r["family"]=="SN1"]
        context = "Illustrative SN1 pathway requested for an unfavorable carbocation. No percentage is assigned."
    else:
        context = f"Direct {mechanism} candidates, shown without a yield estimate."
        if mechanism=="E1" and unsupported_cation:
            context += " Ionization at a simple primary site is unfavorable."
    # Assign a regioselectivity trend only when the usual alkene substitution
    # comparison applies. Ring geometry, conjugation and bulky bases can reverse it.
    if any(r["family"] in ("E1","E2") for r in rows):
        ranks=alkene_preferences(mol,alkenes)
        for r in rows:
            if r["family"]=="E1" and not unsupported_cation or r["family"]=="E2" and nuc_smiles in ("[OH-]","CC[O-]","[O-]CC") and nuc_strength=="strong":
                if r["smiles"] in ranks:
                    r.update(ranks[r["smiles"]])
                    r["percent"]=None
        if mechanism in ("E1","E2"):rows.sort(key=lambda r:r.get("productRank")=="Predicted minor")
    sn1_rows=[r for r in rows if r["family"]=="SN1"]
    if allylic and len(sn1_rows)>1:
        for r in sn1_rows:r["percent"]=None
    if (not allylic and not mol.GetRingInfo().NumRings() and not illustrative_sn1
            and len({r["weight"] for r in sn1_rows})>1):
        greatest=max(r["weight"] for r in sn1_rows)
        for r in sn1_rows:
            favored=r["weight"]==greatest
            r["productRank"]="Predicted major" if favored else "Predicted minor"
            r["rankReason"]=("Capture at the more stabilized modeled carbocation favors this connectivity."
                             if favored else "This capture competes with rearrangement to a more stabilized carbocation. The balance depends on trapping and migration rates.")
    return dict(reactant=drawing(mol), scores=scores, explanations=explanations,rates=rates,
                uncertainties=uncertainties, context=context, rows=rows)


if __name__ == "__main__":
    try:
        print(json.dumps(calculate(json.load(sys.stdin)), separators=(",", ":")))
    except (ValueError, KeyError, TypeError, AttributeError) as exc:
        print(json.dumps({"error": str(exc)}))
