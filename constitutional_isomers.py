"""Enumerate neutral, connected molecular graphs and compare them to one input."""
from collections import Counter
from itertools import combinations
from time import monotonic
from local_naming import verified_names

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from rdkit.Chem import rdqueries

from molecule_builder import COMMON_NAMES
from web_predict import drawing


VALENCE = {"C": 4, "N": 3, "O": 2, "S": 2, "F": 1, "Cl": 1, "Br": 1, "I": 1}
ORDERS = (None, Chem.BondType.SINGLE, Chem.BondType.DOUBLE, Chem.BondType.TRIPLE)
MAX_RESULTS = 2000


def single_carbon_framework(mol):
    """Canonical carbon-only graph, independent of substituents and bond orders."""
    graph = Chem.RWMol()
    indices = {a.GetIdx(): graph.AddAtom(Chem.Atom("C")) for a in mol.GetAtoms() if a.GetSymbol() == "C"}
    for bond in mol.GetBonds():
        a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if a in indices and b in indices:
            graph.AddBond(indices[a], indices[b], ORDERS[1])
    return Chem.MolToSmiles(graph)


def group_signature(mol):
    """Compare bonding environments without using the position along a carbon chain."""
    environments = []
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "C":
            neighbors = []
            for bond in atom.GetBonds():
                other = bond.GetOtherAtom(atom)
                neighbors.append((other.GetSymbol(), bond.GetBondTypeAsDouble(), other.GetIsAromatic()))
            environments.append((atom.GetSymbol(), atom.GetTotalNumHs(), tuple(sorted(neighbors))))
        else:
            # Distinguish aldehydes and ketones, and functional derivatives such
            # as esters and acids where two heteroatoms share a carbonyl carbon.
            hetero = [b for b in atom.GetBonds() if b.GetOtherAtom(atom).GetSymbol() != "C"]
            if any(b.GetBondTypeAsDouble() >= 2 for b in hetero):
                neighbors = tuple(sorted((b.GetOtherAtom(atom).GetSymbol(), b.GetBondTypeAsDouble()) for b in hetero))
                environments.append(("C=X", atom.GetTotalNumHs(), neighbors))
    carbon_bonds = [b.GetBondTypeAsDouble() for b in mol.GetBonds()
                    if b.GetBeginAtom().GetSymbol() == b.GetEndAtom().GetSymbol() == "C"
                    and b.GetBondTypeAsDouble() > 1]
    return sorted(environments), sorted(carbon_bonds)


def classify(mol, parent_ring_count, parent_groups, parent_skeleton):
    if mol.GetNumBonds() - mol.GetNumAtoms() + 1 != parent_ring_count:
        return "ring"
    if group_signature(mol) != parent_groups:
        return "functional"
    if single_carbon_framework(mol) != parent_skeleton:
        return "chain"
    return "positional"


class SearchLimit(Exception):
    pass


def aromatic_framework(mol):
    """Keep the aromatic ring graph, independent of substituent positions."""
    graph = Chem.RWMol()
    indices = {a.GetIdx(): graph.AddAtom(Chem.Atom(a.GetSymbol()))
               for a in mol.GetAtoms() if a.GetIsAromatic()}
    for bond in mol.GetBonds():
        if bond.GetIsAromatic():
            graph.AddBond(indices[bond.GetBeginAtomIdx()], indices[bond.GetEndAtomIdx()], ORDERS[1])
    return Chem.MolToSmiles(graph)


def ring_parts(mol):
    # Moving a side chain around a ring changes the carbon graph but can
    # still be positional. Preserve the root of each detached side chain.
    cuts = [b.GetIdx() for b in mol.GetBonds()
            if b.GetBeginAtom().IsInRing() != b.GetEndAtom().IsInRing()]
    if not cuts:
        return None
    ring = Chem.MolFragmentToSmiles(mol, [a.GetIdx() for a in mol.GetAtoms() if a.IsInRing()])
    fragments = Chem.FragmentOnBonds(mol, cuts, dummyLabels=[(0, 0)] * len(cuts))
    return ring, sorted(Chem.MolToSmiles(f) for f in Chem.GetMolFrags(fragments, asMols=True)
                        if not any(a.IsInRing() for a in f.GetAtoms()))


def strain_warnings(mol):
    """Screen common geometric problems. These flags do not predict lifetime."""
    warnings = []
    for ring in mol.GetRingInfo().BondRings():
        if len(ring) >= 8:
            continue
        bonds = [mol.GetBondWithIdx(i) for i in ring]
        if any(b.GetBondType() == ORDERS[3] for b in bonds):
            warnings.append("A triple bond in a small ring forces nearly linear atoms to bend.")
        doubles = [b for b in bonds if b.GetBondType() == ORDERS[2]]
        ends = [i for b in doubles for i in (b.GetBeginAtomIdx(), b.GetEndAtomIdx())]
        if len(ends) != len(set(ends)):
            warnings.append("Two consecutive double bonds in a small ring force the central atom to bend.")
        if len(ring) <= 4 and doubles:
            warnings.append("A double bond in a three- or four-membered ring can cause high angle strain.")
    if any(b.GetBondType() == ORDERS[2] and b.IsInRing() and
           any(b.IsInRingSize(n) for n in range(3, 8)) and
           any(rdqueries.IsBridgeheadQueryAtom().Match(a) for a in (b.GetBeginAtom(), b.GetEndAtom()))
           for b in mol.GetBonds()):
        warnings.append("A bridgehead double bond may be too strained to stay planar.")
    return list(dict.fromkeys(warnings))


def alternatives(parent, max_results=MAX_RESULTS, seconds=4, level="alevel"):
    if level not in ("alevel", "advanced"):
        raise ValueError("Choose A-level or Advanced for the isomer search.")
    school = level == "alevel"
    core = aromatic_framework(parent)
    branches = ring_parts(parent)
    formula = CalcMolFormula(parent)
    original = Chem.MolToSmiles(parent)
    counts = Counter(a.GetSymbol() for a in parent.GetAtoms())
    skeleton = single_carbon_framework(parent)
    groups = group_signature(parent)
    ring_count = parent.GetNumBonds() - parent.GetNumAtoms() + 1
    found = {original}
    results = {k: [] for k in ("chain", "positional", "functional", "ring")}
    deadline = monotonic() + seconds
    visited = set()

    def check_budget():
        if monotonic() > deadline or len(visited) >= 30000 or len(found) > max_results:
            raise SearchLimit()

    def record(graph):
        candidate = Chem.Mol(graph)
        if Chem.SanitizeMol(candidate, catchErrors=True):
            return
        if any(a.GetNumRadicalElectrons() for a in candidate.GetAtoms()):
            return
        smiles = Chem.MolToSmiles(candidate)
        if smiles in found or CalcMolFormula(candidate) != formula or len(Chem.GetMolFrags(candidate)) != 1:
            return
        if school and (candidate.GetNumBonds()-candidate.GetNumAtoms()+1 > max(1, ring_count)
                       or aromatic_framework(candidate) != core or strain_warnings(candidate)):
            return
        found.add(smiles)
        category = classify(candidate, ring_count, groups, skeleton)
        if category == "chain" and branches and ring_parts(candidate) == branches:
            category = "positional"
        results[category].append(smiles)

    def free_valences(graph):
        return [VALENCE[a.GetSymbol()] - sum(int(b.GetBondTypeAsDouble()) for b in a.GetBonds())
                for a in graph.GetAtoms()]

    def increase(graph, a, b):
        bond = graph.GetBondBetweenAtoms(a, b)
        if bond is None:
            graph.AddBond(a, b, ORDERS[1])
        else:
            bond.SetBondType(ORDERS[int(bond.GetBondTypeAsDouble()) + 1])

    # Seed larger searches with neighbors of the input. Moving one bond unit
    # can relocate a branch, substituent or multiple bond, or open/close a ring.
    def near_input():
        graph = Chem.RWMol(parent)
        Chem.Kekulize(graph, clearAromaticFlags=True)
        for bond in graph.GetBonds():
            a, b = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
            cut = Chem.RWMol(graph)
            order = int(bond.GetBondTypeAsDouble())
            if order == 1:
                cut.RemoveBond(a, b)
            else:
                cut.GetBondBetweenAtoms(a, b).SetBondType(ORDERS[order - 1])
            fragments = Chem.GetMolFrags(cut)
            first = set(fragments[0])
            free = [i for i, n in enumerate(free_valences(cut)) if n]
            for i, j in combinations(free, 2):
                check_budget()
                if len(fragments) > 1 and ((i in first) == (j in first)):
                    continue
                old = cut.GetBondBetweenAtoms(i, j)
                if old and old.GetBondTypeAsDouble() == 3:
                    continue
                edited = Chem.RWMol(cut)
                increase(edited, i, j)
                record(edited)

    # Every connected graph has a spanning tree. Grow all element-labelled
    # trees, then add the remaining bond units as ring closures or π bonds.
    def grow(graph, remaining, extra):
        check_budget()
        graph.UpdatePropertyCache(strict=False)
        key = Chem.MolToSmiles(graph)
        if key in visited:
            return
        visited.add(key)
        if not remaining and extra == 0:
            record(graph)
            return
        free = [i for i, n in enumerate(free_valences(graph)) if n]
        if remaining:
            for element in remaining:
                rest = remaining.copy()
                rest[element] -= 1
                if not rest[element]:
                    del rest[element]
                for i in free:
                    child = Chem.RWMol(graph)
                    child.AddBond(i, child.AddAtom(Chem.Atom(element)), ORDERS[1])
                    grow(child, rest, extra)
        else:
            for i, j in combinations(free, 2):
                bond = graph.GetBondBetweenAtoms(i, j)
                if bond and (bond.GetBondTypeAsDouble() == 3 or bond.HasProp("fixed")):
                    continue
                child = Chem.RWMol(graph)
                increase(child, i, j)
                grow(child, remaining, extra - 1)

    try:
        hydrogens = sum(a.GetTotalNumHs() for a in parent.GetAtoms())
        bond_units = (sum(VALENCE[s] * n for s, n in counts.items()) - hydrogens) // 2
        if parent.GetNumAtoms() >= 8 and not (school and core):
            near_input()
        seed = Chem.MolFromSmiles("C")
        if school and core:
            # Grow from the existing rings instead of exhausting the search
            # budget on unrelated formula matches. Use integral bond orders.
            kekule = Chem.Mol(parent)
            Chem.Kekulize(kekule, clearAromaticFlags=True)
            seed = Chem.RWMol()
            indices = {a.GetIdx(): seed.AddAtom(Chem.Atom(a.GetSymbol()))
                       for a in parent.GetAtoms() if a.GetIsAromatic()}
            for b in parent.GetBonds():
                if b.GetIsAromatic():
                    i, j = indices[b.GetBeginAtomIdx()], indices[b.GetEndAtomIdx()]
                    seed.AddBond(i, j, kekule.GetBondWithIdx(b.GetIdx()).GetBondType())
                    seed.GetBondBetweenAtoms(i, j).SetBoolProp("fixed", True)
        counts -= Counter(a.GetSymbol() for a in seed.GetAtoms())
        used = sum(int(b.GetBondTypeAsDouble()) for b in seed.GetBonds())
        grow(seed, counts, bond_units - used - sum(counts.values()))
        complete = True
    except SearchLimit:
        complete = False
    return results, complete


def structure_card(mol):
    smiles = Chem.MolToSmiles(mol)
    return dict(smiles=smiles, name=COMMON_NAMES.get(smiles), image=drawing(mol))


def enumerate_isomers(molecule, level="alevel"):
    mol = Chem.RemoveHs(molecule)
    Chem.RemoveStereochemistry(mol)
    atoms = list(mol.GetAtoms())
    if len(Chem.GetMolFrags(mol)) != 1 or not any(a.GetSymbol() == "C" for a in atoms):
        raise ValueError("Choose one connected organic molecule containing carbon.")
    if any(a.GetSymbol() not in VALENCE or a.GetIsotope() or a.GetFormalCharge() or
           a.GetNumRadicalElectrons() or a.GetTotalValence() != VALENCE[a.GetSymbol()] for a in atoms):
        raise ValueError("This search supports neutral, closed-shell molecules with C, H, N, O, divalent S and halogens at their usual valences. Choose an unlabelled molecule.")
    for atom in atoms:
        atom.SetAtomMapNum(0)
    results, complete = alternatives(mol, level=level)
    groups = {}
    for category, structures in results.items():
        group = []
        for i, smiles in enumerate(sorted(structures)):
            card = dict(smiles=smiles, name=COMMON_NAMES.get(smiles))
            if level == "advanced":
                card["warnings"] = strain_warnings(Chem.MolFromSmiles(smiles))
            if i < 6:
                card["image"] = drawing(Chem.MolFromSmiles(smiles))
            group.append(card)
        groups[category] = group
    parent = structure_card(mol)
    # Larger galleries resolve the remaining cards on demand via molecule_names.
    cards = [parent] + [card for group in groups.values() for card in group]
    if len(cards) > 128:
        cards = [parent] + [card for group in groups.values() for card in group[:6]]
    missing = [card for card in cards if not card["name"]]
    names = verified_names([card["smiles"] for card in missing])
    for card in missing:
        card["name"] = names.get(card["smiles"])
    ring = Chem.MolFromSmarts("c1ccccc1")
    single = any(sum(mol.GetAtomWithIdx(i).GetDegree()-2 for i in match) == 1
                 for match in mol.GetSubstructMatches(ring))
    return dict(formula=CalcMolFormula(mol), parent=parent, complete=complete, groups=groups,
                level=level, aromatic=bool(aromatic_framework(mol)), monosubstituted=single)
