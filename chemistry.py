import json
from pathlib import Path

from rdkit import Chem
from rdkit.Chem import AllChem

INPUTS = json.loads(Path(__file__).with_name("predictor_inputs.json").read_text(encoding="utf-8"))
SOLVENTS = INPUTS["solvents"]
NUCLEOPHILES = list(INPUTS["donors"])
TEMPERATURES = ["Low", "Normal", "High"]
FALLBACK_NUCS = {name.lower(): entry["smiles"] for name, entry in INPUTS["donors"].items()}


def input_name(group, text):
    value = text.strip().replace("−", "-").replace("⁻", "-")
    for name, entry in INPUTS[group].items():
        if value.lower() == name.lower() or any(value.lower() == alias.lower() for alias in entry["aliases"]):
            return name
        if len(value) > 1 and value == entry["smiles"]:
            return name
    return None


# ------------------ Helpers ------------------
def best_leaving_group(mol):
    priority = {"I": 4, "Br": 3, "Cl": 2, "F": 1}
    lgs = [a for a in mol.GetAtoms() if a.GetSymbol() in priority and a.GetDegree() == 1
           and a.GetNeighbors()[0].GetSymbol() == "C"
           and a.GetNeighbors()[0].GetHybridization() == Chem.HybridizationType.SP3]
    if lgs:
        return max(lgs, key=lambda a: priority[a.GetSymbol()])
    # Alcohol substitution is only schematic and assumes leaving-group activation.
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "O" and atom.GetDegree() == 1 and atom.GetTotalNumHs() > 0:
            nbr = atom.GetNeighbors()[0]
            if nbr.GetSymbol() == "C" and nbr.GetHybridization() == Chem.HybridizationType.SP3:
                return atom
    return None

def stability_score(atom):
    deg = sum(1 for n in atom.GetNeighbors() if n.GetSymbol()=="C")
    resonant=any(n.GetIsAromatic() and n.GetAtomicNum()==6 for n in atom.GetNeighbors()) or bool(allylic_sites(atom))
    return deg+3*resonant


def allylic_sites(center):
    return [(middle.GetIdx(),bond.GetOtherAtom(middle).GetIdx())
            for middle in center.GetNeighbors() if middle.GetAtomicNum()==6
            for bond in middle.GetBonds() if bond.GetBondType()==Chem.BondType.DOUBLE
            and bond.GetOtherAtom(middle).GetAtomicNum()==6 and bond.GetOtherAtom(middle).GetIdx()!=center.GetIdx()]


def adjacent_saturated_carbon_rings(center,size):
    if center.IsInRing():
        return []
    mol=center.GetOwningMol()
    neighbors={n.GetIdx() for n in center.GetNeighbors()}
    return [ring for ring in mol.GetRingInfo().AtomRings() if len(ring)==size and neighbors.intersection(ring)
            and all(mol.GetAtomWithIdx(i).GetAtomicNum()==6 and
                    mol.GetAtomWithIdx(i).GetHybridization()==Chem.HybridizationType.SP3 for i in ring)]


def substitution_rates(center):
    neighbors=[a for a in center.GetNeighbors() if a.GetAtomicNum()==6]
    degree=len(neighbors)
    resonance=stability_score(center)>degree
    sn1=(0,0,2,5)[degree]+(4 if resonance else 0)
    sn2=(8,6,2,0)[degree]
    branches=max((sum(n.GetAtomicNum()==6 for n in a.GetNeighbors())-1 for a in neighbors),default=0)
    if degree and degree<3:
        sn2=max(1,sn2+(1 if resonance else 0)-max(0,branches-1)*2-int(center.IsInRing()))
    site=("methyl","primary","secondary","tertiary")[degree]
    ion=f"The leaving group is on a {site} carbon. "
    ion+=("Resonance delocalizes the developing positive charge." if resonance else
          "Neighboring alkyl groups help stabilize the developing positive charge through hyperconjugation." if degree>=2 else
          "A localized methyl or primary carbocation is strongly disfavored.")
    attack=("A tertiary center blocks ordinary backside substitution." if degree==3 else
            "Branching on the adjacent carbon crowds the backside approach." if branches>=2 else
            "The ring constrains the backside approach." if center.IsInRing() else
            f"The {site} site determines how much room the donor has for backside attack.")
    if degree==1 and branches==3: sn2=1
    expanding=bool(adjacent_saturated_carbon_rings(center,4))
    if expanding:
        ion+=" A neighboring cyclobutane bond can migrate during ionization, expanding the strained ring."
        sn1=max(sn1,2)
    cyclopropylcarbinyl=bool(adjacent_saturated_carbon_rings(center,3))
    if cyclopropylcarbinyl:
        ion="An adjacent cyclopropane can delocalize the developing charge through its bent bonds and assist ionization. Ring opening and rearrangement compete with direct capture."
        sn1=max(sn1,4)
    if sum(b.IsInRing() for b in center.GetBonds())>=3:
        sn2=0
        attack="The bridged or fused ring junction restricts ordinary backside attack."
        ion+=" Ionization at a ring junction also depends on cage geometry and neighboring-bond participation."
    if center.IsInRingSize(3):
        sn2=0
        sn1=0
        attack="The three-membered ring severely constrains backside displacement at a ring carbon."
        ion="An ordinary planar cyclopropyl carbocation is strongly disfavored."
    return dict(sn1=sn1,sn2=sn2,ion=ion,attack=attack,cyclopropylcarbinyl=cyclopropylcarbinyl,
                site=site,resonance=resonance,branched=branches>=2,expanding=expanding,
                sn1Trend="geometry-dependent" if sum(b.IsInRing() for b in center.GetBonds())>=3 or expanding or cyclopropylcarbinyl else "strongly disfavored" if not sn1 else "favored" if sn1>=4 else "intermediate",
                sn2Trend="blocked" if not sn2 else "strongly hindered" if sn2==1 else "hindered" if sn2<=3 else "least hindered" if degree==0 else "accessible")

def rearrangements(mol, idx):
    atom = mol.GetAtomWithIdx(idx)
    curr_score = stability_score(atom)
    sites = [(idx, "no shift", curr_score, None)]
    for nbr in atom.GetNeighbors():
        if nbr.GetSymbol() != "C" or nbr.GetHybridization() != Chem.HybridizationType.SP3:
            continue
        donor = nbr.GetIdx()
        score = stability_score(nbr)
        if nbr.GetTotalNumHs() and score > curr_score:
            sites.append((donor, "hydride shift", score, None))
        # Moving an alkyl group costs the donor one carbon neighbour.
        if score - 1 > curr_score:
            seen = set()
            ranks = Chem.CanonicalRankAtoms(mol, breakTies=False)
            for bond in nbr.GetBonds():
                group = bond.GetOtherAtom(nbr)
                if (group.GetIdx() != idx and group.GetSymbol() == "C"
                        and bond.GetBondType() == Chem.BondType.SINGLE
                        and not bond.IsInRing() and ranks[group.GetIdx()] not in seen):
                    sites.append((donor, "alkyl shift", score - 1, group.GetIdx()))
                    seen.add(ranks[group.GetIdx()])
    return sites

def library_donor(smiles):
    """Resolve one modeled donor, retaining the charge of the active ion."""
    if not isinstance(smiles,str) or not 0<len(smiles)<=512:
        raise ValueError("Choose a nucleophile structure from the library.")
    parser = Chem.SmilesParserParams()
    parser.parseName = False
    mol = Chem.MolFromSmiles(smiles, parser)
    if mol is None or mol.GetNumAtoms()>80:
        raise ValueError("The nucleophile must have a valid structure of up to 80 atoms.")
    fragments=[m for m in Chem.GetMolFrags(mol,asMols=True)
               if Chem.MolToSmiles(m) not in ("[Na+]","[K+]","[Li+]")]
    if len(fragments)!=1:
        raise ValueError("Select a single donor or its sodium, potassium or lithium salt.")
    ion = fragments[0]
    if mol.GetNumAtoms() != ion.GetNumAtoms() and (Chem.GetFormalCharge(mol) or Chem.GetFormalCharge(ion) != -1):
        raise ValueError("Use a balanced salt with one negative donor and one positive counterion.")
    mol = ion
    if any(a.GetNumRadicalElectrons() or a.GetAtomicNum() not in (6,7,8,9,16,17,35,53)
           or a.GetFormalCharge() not in (-1,0) for a in mol.GetAtoms()) or Chem.GetFormalCharge(mol) < -1:
        raise ValueError("Use a neutral or singly negative donor without radicals or metal centres.")
    known = Chem.MolToSmiles(mol)
    if known in ("[Cl-]", "[Br-]", "[I-]", "[OH-]", "[SH-]", "[C-]#N"):
        return mol, next(a.GetIdx() for a in mol.GetAtoms() if a.GetFormalCharge() == -1)
    if known in ("N", "O"):
        return mol, 0
    patterns=["[O-,S-;X1;!$(*~[C,S,P]=[O,S])]","[N;X3;+0;!$(N~[C,S,P]=[O,N,S]);!$(N~[!#6])]","[O,S;X2;H1;+0;!$(*~C=[O,S])]"]
    patterns.append("[O-;X1;$([O-]C(=O)[#6])]")
    sites=set()
    for pattern in patterns:
        sites.update(i for (i,) in mol.GetSubstructMatches(Chem.MolFromSmarts(pattern)))
    if len(sites)!=1 or any(a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
        raise ValueError("This model needs one identifiable donor site, such as an amine, alcohol, alkoxide or thiolate. Select a different library entry.")
    idx = sites.pop()
    site = mol.GetAtomWithIdx(idx)
    if (site.GetFormalCharge() != Chem.GetFormalCharge(mol)
            or any(n.GetAtomicNum() != 6 for n in site.GetNeighbors())
            or (sum(a.GetAtomicNum() in (7,8,16) for a in mol.GetAtoms()) > 1
                and not mol.HasSubstructMatch(Chem.MolFromSmarts("[O-]C(=O)[#6]")))):
        raise ValueError("The model needs a single unambiguous donor site.")
    return mol, idx


def products(substrate_smiles, nuc_smiles, rearr=False, donor_index=None, *, leaving_index=None):
    mol = Chem.MolFromSmiles(substrate_smiles)
    if mol is None: return []
    lg = best_leaving_group(mol) if leaving_index is None else mol.GetAtomWithIdx(leaving_index)
    if lg is None: return []
    c = next((n for n in lg.GetNeighbors() if n.GetSymbol()=="C"), None)
    if c is None: return []
    ci, li = c.GetIdx(), lg.GetIdx()

    em = Chem.EditableMol(mol)
    em.RemoveAtom(li)
    core = em.GetMol()
    if li<ci: ci-=1
    Chem.SanitizeMol(core)

    nuc = Chem.MolFromSmiles(nuc_smiles)
    if nuc is None: return []
    attach_candidates = [a.GetIdx() for a in nuc.GetAtoms() if a.GetSymbol() in ("N","O","S")] or [0]
    if nuc_smiles in ("C#N", "[C-]#N"):
        attach_candidates = [next(a.GetIdx() for a in nuc.GetAtoms() if a.GetSymbol() == "C")]
    if donor_index is not None:
        attach_candidates=[donor_index]
    targets = [(ci, "no shift", stability_score(c), None)]
    if rearr: targets = rearrangements(core,ci)
    variants=[(target,shift,score,group,core) for target,shift,score,group in targets]
    if rearr:
        for ring in adjacent_saturated_carbon_rings(core.GetAtomWithIdx(ci),4):
            for j,site in enumerate(ring):
                if not core.GetBondBetweenAtoms(ci,site): continue
                for group in (ring[j-1],ring[(j+1)%4]):
                    variants.append((site,"four-to-five ring expansion",stability_score(core.GetAtomWithIdx(site)),group,core))
        for mid,far in allylic_sites(core.GetAtomWithIdx(ci)):
            conjugate=Chem.RWMol(core)
            for left,right,order in [(mid,far,Chem.BondType.SINGLE),(ci,mid,Chem.BondType.DOUBLE)]:
                bond=conjugate.GetBondBetweenAtoms(left,right)
                bond.SetStereo(Chem.BondStereo.STEREONONE)
                bond.SetBondType(order)
            for i in (ci,mid,far):
                for b in conjugate.GetAtomWithIdx(i).GetBonds():
                    if b.GetBondDir() in (Chem.BondDir.ENDUPRIGHT,Chem.BondDir.ENDDOWNRIGHT):
                        b.SetBondDir(Chem.BondDir.NONE)
            variants.append((far,"allylic resonance capture",stability_score(c),None,conjugate))

    out=[]
    for target_idx, shift, score, group, fragment in variants:
        combo = Chem.CombineMols(fragment,nuc)
        em2 = Chem.EditableMol(combo)
        if group is not None:
            em2.RemoveBond(target_idx, group)
            em2.AddBond(ci, group, Chem.BondType.SINGLE)
        em2.AddBond(target_idx, core.GetNumAtoms()+attach_candidates[0], Chem.BondType.SINGLE)
        prod = em2.GetMol()
        if group is not None:
            prod.SetIntProp("migratingAtom", group + int(group >= li))
        donor = prod.GetAtomWithIdx(core.GetNumAtoms() + attach_candidates[0])
        # Bond formation consumes a lone pair. Neutral water/alcohols form
        # oxonium adducts; anionic nucleophiles become neutral.
        donor.SetFormalCharge(donor.GetFormalCharge() + 1)
        prod.SetIntProp("substitutionDonor", donor.GetIdx())
        center = prod.GetAtomWithIdx(target_idx)
        if shift=="hydride shift":
            if center.GetNumExplicitHs():
                center.SetNumExplicitHs(center.GetNumExplicitHs()-1)
            acceptor=prod.GetAtomWithIdx(ci)
            if acceptor.GetNoImplicit():
                acceptor.SetNumExplicitHs(acceptor.GetNumExplicitHs()+1)
        if rearr:
            prod.GetAtomWithIdx(ci).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            center.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        else:
            original_order = [n.GetIdx() for n in c.GetNeighbors()]
            swaps = len(original_order) - 1 - original_order.index(li)
            if swaps % 2 == 0:
                center.InvertChirality()
        try: Chem.SanitizeMol(prod)
        except ValueError: continue
        if shift in ("allylic resonance capture","four-to-five ring expansion") and any(Chem.MolToSmiles(p)==Chem.MolToSmiles(prod) for p,_,_ in out):
            continue
        out.append((prod,shift,score))
    return out or []

def elimination_products(substrate_smiles, *, leaving_index=None):
    """Enumerate distinct alkene connectivities and retain their reactant atom indices."""
    mol = Chem.MolFromSmiles(substrate_smiles)
    if mol is None:
        return []
    lg = best_leaving_group(mol) if leaving_index is None else mol.GetAtomWithIdx(leaving_index)
    if lg is None or lg.GetSymbol() not in ("F", "Cl", "Br", "I") or lg.GetDegree() != 1:
        return []
    alpha = lg.GetNeighbors()[0]
    if alpha.GetSymbol() != "C" or alpha.GetHybridization() != Chem.HybridizationType.SP3:
        return []
    results = {}
    for beta in alpha.GetNeighbors():
        if beta.GetSymbol() != "C" or beta.GetHybridization() != Chem.HybridizationType.SP3 or not beta.GetTotalNumHs():
            continue
        alkene = Chem.RWMol(mol)
        ai, bi = alpha.GetIdx(), beta.GetIdx()
        # A small bridged bicyclic cage cannot accommodate a bridgehead C=C.
        # Fused junctions and larger bridges need a separate geometry assessment.
        junctions=[a for a in mol.GetAtoms() if sum(b.IsInRing() for b in a.GetBonds())==3]
        if (len(junctions)==2 and not mol.GetBondBetweenAtoms(*(a.GetIdx() for a in junctions))
                and any(a.GetIdx() in (ai,bi) for a in junctions)
                and sum(a.IsInRing() for a in mol.GetAtoms())<=7):
            continue
        alkene.GetBondBetweenAtoms(ai, bi).SetBondType(Chem.BondType.DOUBLE)
        for idx in (ai, bi):
            alkene.GetAtomWithIdx(idx).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        beta_copy = alkene.GetAtomWithIdx(bi)
        if beta_copy.GetNumExplicitHs():
            beta_copy.SetNumExplicitHs(beta_copy.GetNumExplicitHs() - 1)
        alkene.RemoveAtom(lg.GetIdx())
        Chem.SanitizeMol(alkene)
        alkene.SetIntProp("alpha", ai)
        alkene.SetIntProp("beta", bi)
        results.setdefault(Chem.MolToSmiles(alkene), alkene)
    return list(results.values())


def alkene_preferences(mol,products):
    """Compare substitution only for simple acyclic substrates and small-base conditions."""
    if mol.GetRingInfo().NumRings() or any(b.GetBondType()!=Chem.BondType.SINGLE for b in mol.GetBonds()):
        return {}
    degrees={}
    for product in products:
        carbons=[mol.GetAtomWithIdx(product.GetIntProp(k)) for k in ("alpha","beta")]
        degrees[Chem.MolToSmiles(product)]=sum(sum(n.GetAtomicNum()==6 for n in a.GetNeighbors())-1 for a in carbons)
    if len(set(degrees.values()))<2:return {}
    return {s:dict(productRank="Predicted major" if d==max(degrees.values()) else "Predicted minor",
                   rankReason="This beta site gives the more substituted alkene, generally favored here." if d==max(degrees.values())
                   else "This beta site gives a less substituted alkene, generally less stable than the competing alkene.")
            for s,d in degrees.items()}

# ------------------ Prediction ------------------
def score_substitution(smiles, solvent_name, nuc_strength, temp="Normal", *, anionic=True):
    mol = Chem.MolFromSmiles(smiles)
    if mol is None: return None, None, "", False
    lg_atom = best_leaving_group(mol)
    if lg_atom is None: return None, mol, "", False

    sol = SOLVENTS.get(solvent_name)
    if not sol: return None, mol, "", False
    eps, stype = sol["eps"], sol["type"]
    c = next((n for n in lg_atom.GetNeighbors() if n.GetSymbol()=="C"), None)
    if c is None: return None, mol, "", False
    deg = sum(1 for n in c.GetNeighbors() if n.GetSymbol()=="C")

    factors = []
    rates=substitution_rates(c)
    factors.append((rates["ion"]+" "+rates["attack"],rates["sn1"],rates["sn2"]))
    allylic = any(n.GetAtomicNum()==6 and any(
        bond.GetBondType()==Chem.BondType.DOUBLE and bond.GetOtherAtom(n).GetAtomicNum()==6
        for bond in n.GetBonds()) for n in c.GetNeighbors())
    if eps >= 15:
        factors.append((f"The dielectric rule for {solvent_name} favors charge separation.",
                        3 if eps>=50 else 2 if eps>=30 else 1,0))
    elif eps < 10:
        factors.append((f"The low dielectric constant of {solvent_name} disfavors ionization.",0,1))
    if stype == "polar_protic":
        factors.append(("A polar protic solvent stabilizes separated ions.",1,0))
    elif stype == "polar_aprotic" and anionic and nuc_strength != "uncertain":
        factors.append(("In a polar aprotic solvent anionic nucleophiles can attack more readily.",0,1))
    if nuc_strength=="strong":
        factors.append(("A strong nucleophile favors direct attack.",0,2))
    elif nuc_strength=="weak":
        factors.append(("A weak nucleophile gives the ionization pathway more weight.",1,0))
    sn1=sum(f[1] for f in factors) if rates["sn1"] else 0
    sn2=sum(f[2] for f in factors) if rates["sn2"] else 0
    total=sn1+sn2 or 1
    scores={"SN1":100*sn1/total,"SN2":100*sn2/total,"E1/E2":50 if temp=="High" else 0}
    explanation=" ".join(f"{reason} (SN1 +{one}, SN2 +{two})." for reason,one,two in factors)
    if deg==3:
        explanation+=" The tertiary-site exclusion overrides the SN2 points."
    explanation+=f" Final substitution points: SN1 {sn1}, SN2 {sn2}."
    return scores, mol, explanation, allylic

def predict(smiles, solvent_name, nuc_strength, temp="Normal"):
    scores, mol, _, _ = score_substitution(smiles, solvent_name, nuc_strength, temp)
    return scores, mol


BENZENE_RING = Chem.MolFromSmarts("c1:c:c:c:c:c:1")


def has_benzene_ring(mol):
    return mol.HasSubstructMatch(BENZENE_RING)


def aromatic_strokes(mol):
    """Pick one Kekulé drawing and the ring interior for each extra stroke."""
    rings = mol.GetRingInfo().AtomRings()
    drawing = Chem.Mol(mol)
    Chem.Kekulize(drawing, clearAromaticFlags=True)
    strokes = []
    for bond in mol.GetBonds():
        if not bond.GetIsAromatic() or drawing.GetBondWithIdx(bond.GetIdx()).GetBondType() != Chem.BondType.DOUBLE:
            continue
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        ring = min((r for r in rings if a in r and b in r), key=len)
        strokes.append((a, b, ring))
    return strokes


def model(mol):
    if mol is None:
        raise ValueError("Invalid structure")
    mol = Chem.AddHs(Chem.Mol(mol))
    settings = AllChem.ETKDGv3()
    settings.randomSeed = 182
    if AllChem.EmbedMolecule(mol, settings) < 0:
        settings.useRandomCoords = True
        if AllChem.EmbedMolecule(mol, settings) < 0:
            raise ValueError("Conformer generation failed")
    atoms = [a.GetSymbol() for a in mol.GetAtoms()]
    bonds = [(b.GetBeginAtomIdx(), b.GetEndAtomIdx()) for b in mol.GetBonds()]
    return atoms, mol.GetConformer().GetPositions(), bonds
