"""Atom-mapped scenes for introductory substitution and addition reactions."""
from rdkit import Chem
import numpy as np

from route_animation import leaving_groups

ACYL = {"acyl-water", "acyl-ammonia", "acyl-alcohol", "acyl-amine"}


def net_products(model, group, geometry):
    """Keep small coproducts visible only when every missing atom can be mapped."""
    products = {
        "acid-chloride": ("O=S=O", "Cl"),
        "alcohol-chlorination": ("O=S=O", "Cl"),
        "alcohol-bromination": ("OP(Br)Br",),
        "benzene-chlorination": ("Cl",),
        "benzene-ethylation": ("Cl",),
        "phenol-nitration": ("O",),
    }
    if group not in products or not model["reagentAtoms"]:
        return
    missing = [i for i, point in enumerate(model["end"]) if point is None]
    if group == "benzene-ethylation":
        missing.extend(i for i in model["reagentAtoms"] if model["symbols"][i]=="Cl" and i not in missing)
    parts = [geometry(s) for s in products[group]]
    if sorted(model["symbols"][i] for i in missing) != sorted(e for elements,*_ in parts for e in elements):
        return
    edge = max(p[0] for p in model["end"] if p is not None)
    model["annotations"] = [a for a in model["annotations"] if a["atom"] not in missing]
    for elements, xyz, _, bonds in parts:
        ids = []
        for symbol in elements:
            i = next(i for i in missing if model["symbols"][i] == symbol)
            missing.remove(i)
            ids.append(i)
        points = xyz - xyz.mean(axis=0)
        points[:,0] += edge + 2.7 - points[:,0].min()
        edge = points[:,0].max()
        for i, point in zip(ids, points):
            model["end"][i] = point.tolist()
            model["chargesAfter"].pop(i,None)
        model["after"].extend([ids[a], ids[b], n] for a,b,n in bonds)


def map_atom(atom, slot, index):
    atom.SetIntProp("react_idx", slot)
    atom.SetIntProp("react_atom_idx", index)


def carbonyl_stages(group, inputs, product, schematic, align):
    """Build the tetrahedral species at the actual reacting carbon, even for reversed inputs."""
    cyanide = group == "hydroxynitrile"
    by_map = {a.GetIntProp("old_mapno"):a for a in product.GetAtoms() if a.HasProp("old_mapno")}
    offsets = (0, inputs[0].GetNumAtoms())

    def source(atom):
        return offsets[atom.GetIntProp("react_idx")] + atom.GetIntProp("react_atom_idx")

    carbon, oxygen, donor = [source(by_map[n]) for n in (1, 2, 3)]
    middle = Chem.RWMol(Chem.CombineMols(*inputs))
    for i, atom in enumerate(middle.GetAtoms()):
        slot = int(i >= offsets[1])
        map_atom(atom, slot, i-offsets[slot])
    middle.GetBondBetweenAtoms(carbon, oxygen).SetBondType(Chem.BondType.SINGLE)
    middle.GetAtomWithIdx(oxygen).SetFormalCharge(-1)
    middle.GetAtomWithIdx(donor).SetFormalCharge(0 if cyanide else 1)
    middle.AddBond(carbon, donor, Chem.BondType.SINGLE)
    Chem.SanitizeMol(middle)
    order = []
    first = schematic(inputs, middle, order)
    first["productLabel"] = "Alkoxide" if cyanide else "Tetrahedral intermediate"
    endpoint = Chem.Mol(product)
    for atom in endpoint.GetAtoms():
        map_atom(atom, 0, source(atom))
    second = schematic((middle,), endpoint)
    second["participants"][0]["label"] = first["productLabel"]
    leaving_groups(second, group)
    if cyanide:
        # The alkoxide takes H from HCN, regenerating cyanide.
        h = next(i for i,p in enumerate(second["start"]) if p is None)
        tip = np.array(second["end"][h])
        direction = tip - second["end"][oxygen]
        direction /= np.linalg.norm(direction)
        c = len(second["symbols"])
        second["symbols"].extend(["C","N"])
        second["start"][h] = (tip + 1.5*direction).tolist()
        second["start"].extend([(tip+d*direction).tolist() for d in (2.57,3.73)])
        second["end"].extend([(tip+d*direction).tolist() for d in (3.1,4.26)])
        second["before"].extend([[h,c,1],[c,c+1,3]])
        second["after"].append([c,c+1,3])
        second["chargesAfter"][c]=-1
        second["participants"].append(dict(label="Hydrogen cyanide",structure="C#N",atoms=[h,c,c+1]))
        second["reagentAtoms"] = [h,c,c+1]
        attack = "The carbon end of cyanide donates an electron pair to the carbonyl carbon. The C=O double bond becomes a single bond and oxygen gains a negative charge."
        finish = "The alkoxide takes a proton from HCN, forming the hydroxynitrile and regenerating cyanide. The diagram shows one possible orientation."
    else:
        leaving = "chloride" if any(n.GetSymbol()=="Cl" for n in middle.GetAtomWithIdx(carbon).GetNeighbors()) else "carboxylate"
        element = "nitrogen" if middle.GetAtomWithIdx(donor).GetSymbol()=="N" else "oxygen"
        attack = f"The incoming {element} donates a lone pair to the carbonyl carbon. The C=O bond opens to give a tetrahedral intermediate with a negatively charged oxygen."
        finish = f"The carbonyl reforms and {leaving} leaves. Loss of a proton from the incoming {element} gives the neutral product. Proton exchange with the surrounding solution is summarised."
    align(first, order, second)
    return [dict(label="Nucleophilic addition", action=attack, model=first),
            dict(label="Protonation" if cyanide else "Elimination and proton transfer", action=finish, model=second)]


def ammonia_stages(inputs, product, schematic, align):
    ion = Chem.Mol(product)
    nitrogen = next(a for a in ion.GetAtoms() if a.GetSymbol()=="N")
    nitrogen.SetFormalCharge(1)
    nitrogen.SetNumExplicitHs(3)
    Chem.SanitizeMol(ion)
    order = []
    first = schematic(inputs, ion, order)
    first["productLabel"] = "Alkylammonium ion"
    leaving_groups(first, "alkyl-ammonia")
    endpoint = Chem.Mol(product)
    for atom in endpoint.GetAtoms():
        map_atom(atom, 0, atom.GetIdx())
    second = schematic((ion, Chem.MolFromSmiles("N")), endpoint)
    second["participants"][0]["label"] = first["productLabel"]
    hydrogen = next(i for i,p in enumerate(second["end"]) if p is None and i not in second["reagentAtoms"])
    acceptor = second["reagentAtoms"][0]
    ammonia = np.array(second["start"][acceptor])
    direction = np.array(second["start"][hydrogen]) - ammonia
    direction /= np.linalg.norm(direction)
    for i in second["reagentAtoms"]:
        second["end"][i] = second["start"][i]
    second["end"][hydrogen] = (ammonia+direction).tolist()
    second["after"].extend(edge for edge in second["before"] if acceptor in edge[:2])
    second["after"].append([acceptor,hydrogen,1])
    second["chargesAfter"][acceptor]=1
    align(first, order, second)
    return [dict(label="Ammonia substitution",model=first,
                 action="The lone pair on nitrogen forms a C–N bond as the halide leaves. Nitrogen now has four bonds and a positive charge."),
            dict(label="Proton transfer",model=second,
                 action="A second ammonia molecule accepts a proton, leaving a primary amine and an ammonium ion. Further alkylation can compete.")]
