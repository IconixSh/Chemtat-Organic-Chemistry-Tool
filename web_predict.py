import base64
import json
import sys
from urllib.parse import quote
from urllib.request import urlopen

from rdkit.Chem.Draw import rdMolDraw2D
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from chemistry import (Chem, INPUTS, input_name, FALLBACK_NUCS, SOLVENTS, aromatic_strokes, best_leaving_group,
                       alkene_preferences, elimination_products, has_benzene_ring, library_donor, model, score_substitution, products, substitution_rates)
from trajectory import Trajectory, ProtonTransfer
from elimination_trajectory import EliminationTrajectory
from local_naming import parse_names


def drawing(mol):
    drawer = rdMolDraw2D.MolDraw2DSVG(420, 250)
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    return "data:image/svg+xml;base64," + base64.b64encode(drawer.GetDrawingText().encode()).decode()


def resolve_structure(name, *, local_only=False):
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
    if mol is None and not local_only:
        try:
            with urlopen("https://opsin.ch.cam.ac.uk/opsin/" + quote(name, safe="") + ".json", timeout=8) as r:
                mol = Chem.MolFromSmiles(json.load(r)["smiles"])
        except Exception as exc:
            raise ValueError("Could not resolve this name. Try entering its SMILES.") from exc
    if mol is None or mol.GetNumAtoms() > 80:
        raise ValueError("Enter a supported molecule with at most 80 heavy atoms.")
    return mol


SOLVENT_STRUCTURES = {name.lower(): entry["smiles"] for name, entry in SOLVENTS.items()}


def resolve_donor(text, structure=None):
    if structure is not None:
        return library_donor(structure)
    name = input_name("donors", text)
    if name:
        return library_donor(FALLBACK_NUCS[name.lower()])
    if text.strip().lower() in ("n", "o", "s", "cl", "br", "i", "f", "cn", "oh"):
        raise ValueError("Specify the charge, such as Br- or CN-, or enter the full molecule name.")
    try:
        mol = resolve_structure(text, local_only=True)
    except ValueError as exc:
        raise ValueError("Enter a recognised donor name, ion or SMILES with a single donor site.") from exc
    return library_donor(Chem.MolToSmiles(mol))


def nucleophilicity(donor, idx, solvent):
    """Qualitative SN2 attack on an accessible carbon, independent of basicity."""
    site = donor.GetAtomWithIdx(idx)
    element = site.GetSymbol()
    ref = SOLVENTS[solvent]
    protic = ref["type"] == "polar_protic"
    neighbours = list(site.GetNeighbors())
    crowded = any(a.GetHybridization() == Chem.HybridizationType.SP3 and a.GetDegree() >= 4
                  for a in neighbours)

    def estimate(level, reason):
        return {"level": level, "reason": reason}

    if site.GetFormalCharge() == 0:
        if element == "O":
            return estimate("weak", "Neutral oxygen holds its lone pairs tightly. " +
                            (f"{solvent} can also hydrogen-bond to these pairs, making attack harder." if protic else
                             f"{solvent} cannot give it the extra electron density of a negatively charged oxygen."))
        if element == "S":
            return estimate("moderate", f"Sulfur has a large electron cloud that can readily change shape, but this neutral thiol lacks the extra charge of a thiolate in {solvent}.")
        if any(a.GetIsAromatic() for a in neighbours):
            return estimate("weak", f"Even in {solvent}, the nitrogen lone pair is shared with the aromatic ring, leaving it less available to attack carbon.")
        if crowded or len(neighbours) == 3:
            return estimate("moderate", f"Nitrogen can donate its lone pair, but nearby groups can obstruct its approach to carbon in {solvent}.")
        return estimate("moderate" if not neighbours else "strong",
                        "Nitrogen has an available lone pair. " +
                        ("Alkyl groups push electron density towards it. " if neighbours else "Ammonia has no alkyl groups to increase that electron density. ") +
                        (f"{solvent} can hydrogen-bond to the lone pair." if protic else f"{solvent} does not shield it with strong hydrogen bonds."))

    if ref["eps"] < 10:
        return estimate("uncertain", f"In {solvent}, the negative ion may stay attached to its counterion or fail to dissolve. The amount free to attack is unknown.")
    if element == "O" and crowded:
        return estimate("weak", "Bulky groups around oxygen block its approach to carbon. It can still be a strong base because a proton is easier to reach.")
    if element == "Cl" and protic:
        return estimate("moderate", f"{solvent} forms hydrogen bonds around chloride. This shielding makes it harder for chloride to attack carbon than in a polar aprotic solvent.")
    if element in ("I", "Br", "S"):
        return estimate("strong", "The large, easily distorted electron cloud helps this ion form a bond with carbon. " +
                        (f"{solvent} shields it less effectively than a smaller ion." if protic else f"{solvent} leaves the ion relatively exposed."))
    if element == "O" and neighbours and neighbours[0].GetHybridization() == Chem.HybridizationType.SP2:
        return estimate("moderate", "The negative charge is spread over several atoms, so less is concentrated on oxygen. " +
                        (f"{solvent} also shields it through hydrogen bonding." if protic else f"{solvent} leaves the oxygen relatively exposed."))
    if element == "O" and neighbours and neighbours[0].GetDegree() == 3:
        return estimate("moderate", "Oxygen carries a negative charge, but branching next to it partly blocks attack. " +
                        (f"{solvent} further shields the ion." if protic else f"{solvent} leaves the ion relatively exposed."))
    return estimate("strong", "The negative charge makes a lone pair readily available to attack carbon. " +
                    (f"{solvent} can slow attack by surrounding the ion with hydrogen bonds." if protic else
                     f"{solvent} is polar aprotic, so it does not trap the ion in a shell of hydrogen bonds."))


def reagent_assessment(donor, idx, solvent):
    """Keep proton affinity separate from the rate of attack on carbon."""
    result = nucleophilicity(donor, idx, solvent)
    site = donor.GetAtomWithIdx(idx)
    element = site.GetSymbol()
    negative = site.GetFormalCharge() < 0
    neighbours = list(site.GetNeighbors())
    strong = (negative and element == "O"
              and all(n.GetHybridization() == Chem.HybridizationType.SP3 for n in neighbours))
    bulky = strong and any(n.GetDegree() == 4 for n in neighbours)
    level = "weak"
    if strong:
        level = "strong"
        reason = "Oxygen carries a concentrated negative charge and readily accepts a proton."
        if bulky:
            reason += " Bulky groups block attack on carbon, but a small, exposed hydrogen is easier to reach."
        if neighbours and solvent == "Water":
            reason += " In water this alkoxide can take a proton from water, producing hydroxide. The original reagent may not persist."
        elif neighbours and SOLVENTS[solvent]["type"] == "polar_protic":
            reason += " Proton exchange with the alcohol solvent can change which alkoxide is present."
        elif SOLVENTS[solvent]["eps"] < 10:
            reason += f" In {solvent}, poor solubility or ion pairing may limit its availability."
    elif element == "O":
        reason = ("The negative charge is spread over several atoms, reducing the tendency to take a proton."
                  if negative else "Neutral oxygen holds its electrons tightly. It can remove a proton next to a carbocation, where a double bond can form easily.")
    elif element == "N":
        if any(n.GetIsAromatic() for n in neighbours):
            reason = "The nitrogen lone pair is shared with the ring, so it is less available to accept a proton."
        else:
            level = "moderate"
            reason = "Nitrogen can accept a proton, but ordinary amines and ammonia are generally weaker bases than alkoxides."
    elif element == "S":
        reason = "Sulfur spreads its electrons over a large volume. It can attack carbon more readily than its basicity suggests."
    elif element == "C":
        level = "moderate"
        reason = "Cyanide readily attacks carbon but is a weaker base than hydroxide."
    else:
        reason = "This halide is the conjugate base of a strong acid. It has little tendency to take a proton, even when it attacks carbon readily."
    if bulky:
        effect = "E2 is favoured over SN2 if a neighbouring hydrogen can line up opposite the leaving group."
    elif strong:
        effect = "E2 competes strongly at crowded carbons. At an accessible primary carbon, SN2 often wins."
    elif result["level"] == "strong":
        effect = "SN2 is favoured at accessible carbons. This reagent is usually too weak a base for E2."
    else:
        effect = "E1 needs the leaving group to depart first. A stable carbocation and heat favour elimination over competing SN1 capture. A weak base alone cannot cause ionisation."
    result["base"] = dict(level=level, reason=reason, bulky=bulky, effect=effect)
    return result


def elimination_weights(rates, base, solvent, temperature, can_deprotonate):
    """Relative teaching weights on the existing 100-point substitution scale, not yields."""
    weights = {}
    hot = temperature == "High"
    strong = base["level"] == "strong"
    if strong:
        # Steric crowding impedes backside attack more than proton abstraction.
        favoured = base["bulky"] or rates["site"] in ("secondary", "tertiary") or rates["branched"]
        weight = 150 if favoured else 20
        if hot:
            weight *= 2
        elif temperature == "Low":
            weight *= 0.5
        weights["E2"] = weight
    if rates["sn1"] and can_deprotonate:
        if hot:
            weights["E1"] = 15 if strong else (120 if SOLVENTS[solvent]["type"] == "polar_protic" else 45)
        elif not strong and temperature == "Normal" and SOLVENTS[solvent]["type"] == "polar_protic":
            weights["E1"] = 25
    return weights


def common_substrates():
    """Preload short-chain haloalkanes without invoking OPSIN for each keystroke."""
    for size, alkane in enumerate(("methane", "ethane", "propane", "butane", "pentane"), 1):
        for prefix, halogen in (("chloro", "Cl"), ("bromo", "Br"), ("iodo", "I")):
            for site in range(1, (size+1)//2 + 1):
                locant = f"{site}-" if size > 2 else ""
                yield locant + prefix + alkane, "C"*site + f"({halogen})" + "C"*(size-site)


def scheme_drawings(data):
    """Draw locally while typing. Never send partial names to an external service."""
    images = {}
    resolved = None
    if data.get("assess"):
        images["assessment"] = None
        solvent = input_name("solvents", data["solvent"])
        if solvent:
            try:
                resolved = resolve_donor(data["nucleophile"], data.get("nucleophileSmiles"))
                images["assessment"] = reagent_assessment(*resolved, solvent)
            except ValueError:
                pass  # Incomplete or unsupported input while typing.
    if data.get("catalog"):
        for role, choices in (("solvent", SOLVENT_STRUCTURES), ("nucleophile", FALLBACK_NUCS),
                              ("substrate", dict(common_substrates()))):
            for name, smiles in choices.items():
                images[role + ":" + name] = drawing(Chem.MolFromSmiles(smiles))
    for role, text in data.get("fields", {}).items():
        if role + ":" + text in images:
            continue
        try:
            if role == "donor":
                if data.get("assess") and text == (data.get("nucleophileSmiles") or data["nucleophile"]):
                    images[role + ":" + text] = drawing(resolved[0]) if resolved else None
                    continue
                mol, _ = resolve_donor(text)
            elif role == "medium" and (name := input_name("solvents", text)):
                mol = Chem.MolFromSmiles(SOLVENTS[name]["smiles"])
            else:
                mol = resolve_structure(text, local_only=True)
            images[role + ":" + text] = drawing(mol)
        except ValueError:
            images[role + ":" + text] = None
    return images


def explain_mechanism(family, rates, in_ring, solvent, strength, nuc_smiles, base, temp):
    site = rates["site"]
    sol = SOLVENTS[solvent]
    if family in ("SN1", "E1"):
        reasons = ["The leaving group breaks away first, leaving a positive charge on carbon. This ion is called a carbocation."]
        if rates["resonance"]:
            reasons.append("The positive charge can spread over several carbon atoms, making the ion more stable.")
        elif rates["expanding"]:
            reasons.append("A nearby four-membered ring can expand as the group leaves, reducing ring strain.")
        else:
            reasons.append(f"Alkyl groups help stabilise this {site} carbocation by pushing electron density towards the positive carbon.")
        if family == "E1":
            reasons.append("Even a weak base can now remove a neighbouring proton to form a double bond.")
            if temp == "High":
                reasons.append("Heating favours elimination over capture by a nucleophile.")
            if base["level"] == "strong":
                reasons.append("A strong base can also remove the proton before a carbocation forms, favouring E2.")
        else:
            if sol["eps"] >= 15:
                reasons.append(f"{solvent} helps stabilise the ions as they form.")
            elif sol["eps"] < 10:
                reasons.append(f"{solvent} does little to stabilise the ions, making this step harder.")
            if site == "tertiary":
                reasons.append("Three alkyl groups block direct attack, so SN2 is unlikely.")
            elif strength == "weak":
                reasons.append("Even a weak nucleophile can attack once the carbocation forms.")
            elif strength == "strong":
                reasons.append("A strong nucleophile can also attack directly, so SN2 competes.")
    elif family == "E2":
        reasons = ["A strong base removes a neighbouring proton as the leaving group breaks away. A double bond forms in the same step."]
        if base["bulky"]:
            reasons.append("The bulky base can reach a hydrogen more easily than it can approach carbon for SN2.")
        elif site == "secondary":
            reasons.append("Two carbon groups hinder SN2, making proton removal more competitive.")
        if temp == "High":
            reasons.append("Heating further favours elimination.")
        if in_ring:
            reasons.append("The ring must allow the hydrogen and leaving group to point in opposite directions in the same plane.")
        elif not rates["sn1"]:
            reasons.append("This avoids forming an unstable carbocation, which E1 would need.")
        elif site == "tertiary":
            reasons.append("The crowded carbon blocks SN2, but a base can still reach a neighbouring hydrogen.")
    else:
        if rates["branched"]:
            approach = "Branches on the next carbon get in the way of the incoming nucleophile."
        elif in_ring:
            approach = "The ring limits the space for attack from the side opposite the leaving group."
        elif site == "secondary":
            approach = "Two alkyl groups partly block the carbon, so direct attack is harder than at a primary carbon."
        else:
            approach = f"The {site} carbon has room for the nucleophile to approach from the side opposite the leaving group."
        reasons = [approach, "The new bond forms as the old bond breaks."]
        if not rates["sn1"]:
            reasons.append("This avoids forming an unstable carbocation, which SN1 would need.")
        if strength == "strong":
            reasons.append("A strong nucleophile favours this direct attack.")
        elif strength == "weak":
            reasons.append("A weak nucleophile makes direct attack slower.")
        if Chem.GetFormalCharge(Chem.MolFromSmiles(nuc_smiles)) < 0:
            if strength == "uncertain":
                reasons.append("This assumes the salt dissolves and releases the negative ion.")
            elif sol["type"] == "polar_aprotic":
                reasons.append(f"{solvent} leaves the negative ion relatively free to attack.")
            elif sol["type"] == "polar_protic":
                reasons.append(f"{solvent} can form hydrogen bonds around the negative ion, slowing its attack.")
    return " ".join(reasons)


def viewer_compounds(mol, reagent, track, donor_terms, row):
    """Map the viewer's explicit atom indices to the source and protonated species."""
    leaving = row["cameraAtoms"]["leaving group"]
    info = dict(substrate=Chem.MolToSmiles(mol), reagent=Chem.MolToSmiles(reagent),
                reagentName=donor_terms[3] if len(donor_terms)>3 else CalcMolFormula(reagent),
                offset=track.offset, acceptorOffset=len(track.atoms), departing=track.departing)
    if "base" in row["cameraAtoms"] or "afterProtonLoss" in row:
        acid = Chem.Mol(reagent)
        acceptor = acid.GetAtomWithIdx(0)  # reagent SMILES is rooted at the donor
        acceptor.SetNumExplicitHs(acceptor.GetTotalNumHs()+1)
        acceptor.SetNoImplicit(True)
        acceptor.SetFormalCharge(acceptor.GetFormalCharge()+1)
        Chem.SanitizeMol(acid)
        info.update(acid=Chem.MolToSmiles(acid), acidFormula=CalcMolFormula(acid))
    if row["family"] in ("SN1","E1"):
        ion = Chem.RWMol(mol)
        carbon = ion.GetAtomWithIdx(row["cameraAtoms"]["reaction center"])
        carbon.SetFormalCharge(1)
        ion.RemoveAtom(leaving)
        info["cation"] = Chem.MolToSmiles(ion)
    return info


def calculate(data):
    mol = resolve_structure(data["substrate"])
    sub_smiles = Chem.MolToSmiles(mol)
    solvent = input_name("solvents", data["solvent"])
    if not solvent:
        raise ValueError("Choose a pure solvent with a known dielectric constant from the suggestions.")
    donor, idx = resolve_donor(data["nucleophile"], data.get("nucleophileSmiles"))
    nuc_smiles = Chem.MolToSmiles(donor, rootedAtAtom=idx, canonical=False)
    donor_index = 0
    site = donor.GetAtomWithIdx(idx)
    assessment = reagent_assessment(donor, idx, solvent)
    base = assessment["base"]
    strong_base = base["level"] == "strong"
    can_deprotonate = site.GetSymbol() in ("O", "N", "S")
    nuc_strength, temp = assessment["level"], data["temperature"]
    pred, mol, _, allylic = score_substitution(sub_smiles, solvent, nuc_strength, temp, anionic=site.GetFormalCharge() < 0)
    if pred is None:
        raise ValueError("Choose an alkyl halide or activated alcohol with a leaving group on an sp3 carbon, and a supported solvent. Aryl and vinylic halides require different chemistry.")
    reaction = data.get("reaction", "Compare pathways")
    mechanism = reaction if reaction in ("E1","E2") else data.get("mechanism", "Automatic")
    if mechanism not in ("Automatic", "E1", "E2"):
        raise ValueError("Select Automatic, E1 or E2.")
    if mechanism == "E2" and not strong_base:
        raise ValueError("For E2, choose a strong base such as hydroxide or ethoxide. Nucleophile strength alone does not establish basicity.")
    if mechanism == "E1" and not can_deprotonate:
        raise ValueError("Choose a supported proton acceptor such as water or an alcohol for E1.")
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
    elimination = elimination_weights(rates, base, solvent, temp, can_deprotonate)
    if mechanism != "Automatic" or elimination:
        alkenes = elimination_products(sub_smiles)
        if not alkenes and mechanism != "Automatic":
            if ring_junction:
                raise ValueError("No ordinary elimination product is predicted. A double bond at this small bridged ring junction is too strained.")
            raise ValueError("Elimination requires an alkyl halide with a hydrogen on an adjacent sp3 carbon.")
        paths = elimination if mechanism == "Automatic" else [mechanism]
        for product in alkenes:
            for path in paths:
                candidates.append((product,path,1))
    solvent_type = SOLVENTS[solvent]["type"]
    solvent_reason = {
        "polar_protic": "can stabilize the ions formed during SN1",
        "polar_aprotic": "can leave anionic nucleophiles more available for SN2",
        "nonpolar": "provides little stabilization for separated ions",
    }[solvent_type]
    ref = SOLVENTS[solvent]
    if solvent_type == "polar_aprotic" and (site.GetFormalCharge() == 0 or nuc_strength == "uncertain"):
        solvent_reason = "is a polar aprotic solvent"
    context = f"{solvent} (εᵣ = {ref['eps']} at {ref['temperature']} °C) {solvent_reason}. "
    if nuc_strength == "uncertain":
        uncertainties.append("Ionic reagents may be poorly soluble or form tight ion pairs in this solvent. The model assumes the donor is available.")

    rows = []
    ring_strokes = aromatic_strokes(mol)
    for product, path, weight in candidates:
        row = dict(path=path, smiles=Chem.MolToSmiles(product), family=path.split()[0], weight=weight, percent=None,
                   image=drawing(product), frames=[], aromaticStrokes=ring_strokes,
                   hasBenzene=has_benzene_ring(mol) or has_benzene_ring(product))
        # Keep the immediate adduct for the charge-balanced attack trajectory.
        # Remove H only from the newly bonded, positively charged donor.
        if product.HasProp("substitutionDonor"):
            neutral=Chem.Mol(product)
            attached=neutral.GetAtomWithIdx(product.GetIntProp("substitutionDonor"))
            if (site.GetFormalCharge()==0 and attached.GetSymbol() in ("O","N","S")
                    and attached.GetFormalCharge()==1 and attached.GetTotalNumHs()):
                attached.SetNumExplicitHs(attached.GetTotalNumHs()-1)
                attached.SetNoImplicit(True)
                attached.SetFormalCharge(0)
                Chem.SanitizeMol(neutral)
                row["afterProtonLoss"]=dict(smiles=Chem.MolToSmiles(neutral),image=drawing(neutral))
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
            motion = track
            info = row["molecules"] = viewer_compounds(mol,reagent,track,donor_terms,row)
            if "afterProtonLoss" in row:
                name = info["reagentName"]
                formula = {"CO":"CH₃OH₂⁺","CCO":"C₂H₅OH₂⁺","O":"H₃O⁺","N":"NH₄⁺",
                           "CN":"CH₃NH₃⁺","CNC":"(CH₃)₂NH₂⁺"}.get(info["reagent"],info["acidFormula"])
                motion = ProtonTransfer(track,row["teachingPoints"][-1]["frame"],name,formula)
                row["afterProtonLoss"].update(acceptor=name,acid=formula)
                row["cameraAtoms"].update({"proton acceptor":motion.acceptor,"transferred proton":motion.h})
                row["radii"].extend(track.radii[track.offset:].tolist())
                row["multipleBonds"] += [[i+motion.shift,j+motion.shift,order]
                                         for i,j,order in row["multipleBonds"] if i>=track.offset]
                row["textTargets"].append(dict(terms=["proton acceptor",formula,"second molecule of "+name],
                                               atoms=list(range(len(track.atoms),len(row["radii"])))))
            for i in range(101):
                atoms, xyz, bonds, partial, contacts, note, *extra = motion.frame(i/100)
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
    if any("afterProtonLoss" in row for row in rows):
        uncertainties.append("Proton loss assumes excess nucleophile acts as the base. The actual acceptor and final protonation depend on the mixture and pH.")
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
        raw = {f: elimination[f] if f in elimination else pred[f] for f in families}
        total = sum(raw.values()) or 1
        for family, members in families.items():
            share = 100*raw[family]/total
            scores[family] = round(share,1)
            explanations[family] = explain_mechanism(
                family, rates, center.IsInRing(), solvent, nuc_strength, nuc_smiles, base, temp)
            subtotal = sum(r["weight"] for r in members)
            for row in members:
                row["percent"] = round(share*row["weight"]/subtotal,1)
                row["explanation"] = explanations[family]
        rows.sort(key=lambda row:-row["percent"])
        if reaction in ("SN1","SN2"):
            if data.get("includeScoredPaths") and reaction in families:
                rows.sort(key=lambda row: row["family"] != reaction)
            else:
                rows = [r for r in rows if r["family"]==reaction]
    elif illustrative_sn1:
        rows = [r for r in rows if r["family"]=="SN1"]
        context = "Illustrative SN1 pathway requested for an unfavorable carbocation. No percentage is assigned."
    else:
        context = f"Direct {mechanism} candidates, shown without a yield estimate."
        if mechanism in ("E1","E2"):
            explanations[mechanism] = explain_mechanism(
                mechanism, rates, center.IsInRing(), solvent, nuc_strength, nuc_smiles, base, temp)
        if mechanism=="E1" and unsupported_cation:
            explanations["E1"] = "E1 needs a carbocation. This carbon would form an unstable one, so this pathway is shown only for illustration."
            context += " Ionization at a simple primary site is unfavorable."
        if mechanism == "E1" and strong_base:
            context += " This illustrates E1. With this strong base, E2 is normally favoured if the geometry allows it."
    # Assign a regioselectivity trend only when the usual alkene substitution
    # comparison applies. Ring geometry, conjugation and bulky bases can reverse it.
    if any(r["family"] in ("E1","E2") for r in rows):
        ranks=alkene_preferences(mol,alkenes)
        for r in rows:
            if r["family"]=="E1" and not unsupported_cation or r["family"]=="E2" and nuc_smiles in ("[OH-]","CC[O-]","[O-]CC"):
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
    return dict(assessment=assessment, solventReference=dict(name=solvent, source=INPUTS["source"], **ref),
                reactant=drawing(mol), scores=scores, explanations=explanations,rates=rates,
                uncertainties=uncertainties, context=context, rows=rows)


if __name__ == "__main__":
    try:
        request = json.load(sys.stdin)
        handler = scheme_drawings if request.get("mode") == "scheme-preview" else calculate
        print(json.dumps(handler(request), separators=(",", ":")))
    except (ValueError, KeyError, TypeError, AttributeError) as exc:
        print(json.dumps({"error": str(exc)}))
