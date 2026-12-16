import base64
import json
from urllib.error import HTTPError, URLError
from urllib.parse import quote, urlencode
from urllib.request import Request, urlopen

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D
from chemistry import aromatic_strokes, has_benzene_ring, model
from local_naming import verified_names

ELEMENTS = {"C", "N", "O", "S", "P", "F", "Cl", "Br", "I"}
GROUPS = {"Methyl": "C", "Ethyl": "CC", "Hydroxyl": "O", "Amino": "N",
          "Carboxyl": "C(=O)O", "Formyl": "C=O", "Cyano": "C#N",
          "Methoxy": "OC", "Phenyl": "c1ccccc1", "Thiol": "S"}
BONDS = {1: Chem.BondType.SINGLE, 2: Chem.BondType.DOUBLE, 3: Chem.BondType.TRIPLE}
COMMON_NAMES = {"Brc1ccccc1":"bromobenzene","CC(O)c1ccccc1":"1-phenylethanol",
                "[Br][Mg][c]1ccccc1":"phenylmagnesium bromide","CC([O][Mg][Br])c1ccccc1":"bromido(1-phenylethanolato)magnesium",
                "CCOCC":"ethoxyethane", "O":"water", "[Mg]":"magnesium", "C": "methane", "CC": "ethane", "CCC": "propane", "CCCC": "butane",
                "CO": "methanol", "CCO": "ethanol", "CCBr": "bromoethane",
                "CBr": "bromomethane", "CCCl": "chloroethane", "CC(=O)O": "acetic acid",
                "c1ccccc1": "benzene", "CC(C)=O": "propan-2-one", "C=C(C)O": "prop-1-en-2-ol",
                "CC[C@H](C)O": "(2S)-butan-2-ol", "CC[C@@H](C)O": "(2R)-butan-2-ol",
                "C[C@H](Cl)[C@@H](C)Cl": "(2R,3S)-2,3-dichlorobutane",
                "C[C@H](Cl)[C@H](C)Cl": "(2S,3S)-2,3-dichlorobutane",
                "C[C@@H](Cl)[C@@H](C)Cl": "(2R,3R)-2,3-dichlorobutane",
                "C/C=C/C": "(E)-but-2-ene", "C/C=C\\C": "(Z)-but-2-ene",
                "CC=O": "ethanal", "CC=C": "propene", "C=C": "ethene", "C#C": "ethyne",
                "CCCO": "propan-1-ol", "CC(C)O": "propan-2-ol", "CC(C)Br": "2-bromopropane"}


COMMON_NAMES.update({
    "CC(C)C":"2-methylpropane", "CCCCO":"butan-1-ol", "CCC(C)O":"butan-2-ol",
    "CC(C)CO":"2-methylpropan-1-ol", "CC(C)(C)O":"2-methylpropan-2-ol",
    "CCC(CCl)OC":"1-chloro-2-methoxybutane",
    "CCOC":"methoxyethane", "CCCOC":"1-methoxypropane", "COC(C)C":"2-methoxypropane",
    "CCC=O":"propanal", "C=CCO":"prop-2-en-1-ol", "CC=CO":"prop-1-en-1-ol",
    "C=COC":"methoxyethene", "CC1CO1":"2-methyloxirane", "C1COC1":"oxetane",
    "OC1CC1":"cyclopropanol",
})


def name_for(smiles, *, batch=None):
    molecule = Chem.MolFromSmiles(smiles)
    if molecule is None or not molecule.GetNumAtoms():
        return None
    smiles = Chem.MolToSmiles(molecule)
    if smiles in COMMON_NAMES:
        return COMMON_NAMES[smiles]
    local = verified_names([smiles]) if batch is None else batch
    if smiles in local:
        return local[smiles]
    # Standardized database records for organomagnesium compounds may be disconnected salts.
    # Name the exact drawn RMgX graph directly for common monovalent carbon ligands.
    for halogen,suffix in (("Cl","chloride"),("Br","bromide"),("I","iodide")):
        ligand=Chem.MolFromSmarts("[#6:1][Mg]"+halogen)
        if molecule.HasSubstructMatch(ligand):
            for fragment,prefix in (("C","methyl"),("CC","ethyl"),("CCC","propyl"),("CCCC","butyl"),
                                    ("CC(C)","isopropyl"),("c1ccccc1","phenyl"),("c1ccccc1C","benzyl")):
                if Chem.CanonSmiles(fragment+"[Mg]"+halogen)==smiles:
                    return prefix+"magnesium "+suffix
    encoded = quote(smiles, safe="")
    services = [
        (Request("https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/smiles/property/IUPACName,SMILES/JSON",
                 data=urlencode({"smiles":smiles}).encode()), True),
        ("https://cactus.nci.nih.gov/chemical/structure/" + encoded + "/iupac_name", False),
    ]
    for url, pubchem in services:
        try:
            with urlopen(url, timeout=5) as response:
                if pubchem:
                    row = json.load(response)["PropertyTable"]["Properties"][0]
                    returned = row.get("SMILES") or row.get("IsomericSMILES")
                    if not returned or Chem.CanonSmiles(returned) != smiles:
                        continue
                    name = row["IUPACName"]
                else:
                    name = response.read(1024).decode().strip()
                    if not name or "<" in name:
                        continue
                    # A synonym for the parent compound can omit a stereocentre or isotope.
                    check = "https://opsin.ch.cam.ac.uk/opsin/" + quote(name, safe="") + ".json"
                    with urlopen(check, timeout=5) as parsed:
                        if Chem.CanonSmiles(json.load(parsed)["smiles"]) != smiles:
                            continue
                if name and "<" not in name:
                    return name
        except (HTTPError, URLError, TimeoutError, KeyError, IndexError, ValueError):
            continue
    return None


def atom_index(value, mol):
    if type(value) is not int or not 0 <= value < mol.GetNumAtoms():
        raise ValueError("Select an atom in the current structure.")
    return value


def scaffold_smiles(action):
    shape = action["scaffold"]
    if shape == "benzene":
        return "c1ccccc1"
    elif shape in ("chain", "ring"):
        n = action.get("count")
        minimum = 3 if shape == "ring" else 1
        if type(n) is not int or not minimum <= n <= 80:
            raise ValueError(f"Choose a whole number from {minimum} to 80 carbons.")
        smiles = "C1" + "C"*(n-1) + "1" if shape == "ring" else "C"*n
        return smiles
    else:
        raise ValueError("Choose a chain, ring or benzene.")


def library_structure(value):
    if not isinstance(value,str) or not 0<len(value)<=512:
        raise ValueError("Choose a structure of up to 512 SMILES characters.")
    parser=Chem.SmilesParserParams()
    parser.parseName=False
    mol=Chem.MolFromSmiles(value,parser)
    if mol is None or not 0<mol.GetNumAtoms()<=80 or any(a.GetAtomicNum()==0 for a in mol.GetAtoms()):
        raise ValueError("The builder needs a specific structure with up to 80 atoms.")
    return mol


def edit(actions):
    if not isinstance(actions, list) or len(actions) > 80:
        raise ValueError("This editor supports up to 80 edits.")
    mol = Chem.MolFromSmiles("C")
    selected = 0
    for action in actions:
        if "structure" in action and "anchor" not in action:
            mol=library_structure(action["structure"])
            selected=0
            continue
        if "scaffold" in action and "anchor" not in action:
            mol = Chem.MolFromSmiles(scaffold_smiles(action))
            selected = 0
            continue
        anchor = atom_index(action["anchor"], mol)
        order = action["order"]
        if type(order) is not int or order not in BONDS:
            raise ValueError("Choose a single, double or triple bond.")
        if "other" in action:
            selected = atom_index(action["other"], mol)
            if anchor == selected or mol.GetBondBetweenAtoms(anchor, selected):
                raise ValueError("Choose two distinct atoms that are not already bonded.")
            graph = Chem.RWMol(mol)
        else:
            if "structure" in action:
                incoming=library_structure(action["structure"])
                if len(Chem.GetMolFrags(incoming))!=1:
                    raise ValueError("This record has multiple components. Start with it or choose one connected fragment to attach.")
                if action.get("element"):
                    if incoming.GetNumAtoms()!=1:
                        raise ValueError("Choose one atom.")
                    raw=Chem.RWMol()
                    raw.AddAtom(Chem.Atom(incoming.GetAtomWithIdx(0).GetAtomicNum()))
                    incoming=raw.GetMol()
                    Chem.SanitizeMol(incoming)
                site=action.get("site")
                if site is None:
                    site=next((a.GetIdx() for a in incoming.GetAtoms() if a.GetTotalNumHs()>=order),0)
                site=atom_index(site,incoming)
                atom=incoming.GetAtomWithIdx(site)
                # A new bond replaces hydrogen, including bracket-explicit H.
                atom.SetNumExplicitHs(max(0,atom.GetNumExplicitHs()-order))
            elif "scaffold" in action:
                fragment = scaffold_smiles(action)
                if action["scaffold"] == "benzene" and order != 1:
                    raise ValueError("Attach benzene through a single bond to preserve its aromatic ring.")
            else:
                item = action["item"]
                fragment = item if item in ELEMENTS else GROUPS.get(item)
                if not fragment:
                    raise ValueError("Choose an available element or group.")
            if "structure" not in action:
                incoming,site=Chem.MolFromSmiles(fragment),0
            selected = mol.GetNumAtoms()+site
            graph = Chem.RWMol(Chem.CombineMols(mol, incoming))
        if graph.GetNumAtoms() > 80:
            raise ValueError("The predictor supports up to 80 heavy atoms.")
        graph.AddBond(anchor, selected, BONDS[order])
        try:
            Chem.SanitizeMol(graph)
        except Chem.AtomValenceException as exc:
            bad = next((p for p in Chem.DetectChemistryProblems(graph)
                        if p.GetType() == "AtomValenceException"), None)
            if bad:
                i = bad.GetAtomIdx()
                symbol = graph.GetAtomWithIdx(i).GetSymbol()
                raise ValueError(f"Atom {i+1} ({symbol}) would exceed its allowed valence. "
                                 "Choose another attachment site or a lower bond order.") from exc
            raise ValueError("This bond exceeds the allowed valence.") from exc
        except ValueError as exc:
            raise ValueError("This attachment is incompatible with the ring or bond arrangement.") from exc
        mol = graph.GetMol()
    return mol, selected


def build(data):
    mol, selected = edit(data["actions"])
    smiles = Chem.MolToSmiles(mol)
    if data.get("lookup"):
        return {"name": name_for(smiles)}
    drawer = rdMolDraw2D.MolDraw2DSVG(540, 270)
    drawer.DrawMolecule(mol)
    atoms = []
    for atom in mol.GetAtoms():
        i = atom.GetIdx()
        point = drawer.GetDrawCoords(i)
        atoms.append(dict(symbol=atom.GetSymbol(), x=point.x, y=point.y))
    drawer.FinishDrawing()
    svg = base64.b64encode(drawer.GetDrawingText().encode()).decode()
    geometry = None
    try:
        if len(Chem.GetMolFrags(mol))>1:
            raise ValueError("Separate components have no fixed relative positions.")
        symbols, points, _ = model(mol)
        explicit = Chem.AddHs(mol)
        geometry = dict(symbols=symbols, positions=points.round(4).tolist(), aromaticStrokes=aromatic_strokes(mol),
                        hybridization=[str(atom.GetHybridization()) for atom in explicit.GetAtoms()],
                        conjugatedBonds=[b.GetIdx() for b in explicit.GetBonds() if b.GetIsConjugated()],
                        bonds=[[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()]
                               for b in explicit.GetBonds()])
    except (RuntimeError, ValueError):
        # Keep valid graphs editable even if conformer generation fails.
        pass
    return dict(smiles=smiles, formula=rdMolDescriptors.CalcMolFormula(mol), molarMass=Descriptors.MolWt(mol),
                selected=selected, atoms=atoms, geometry=geometry, hasBenzene=has_benzene_ring(mol),
                image="data:image/svg+xml;base64," + svg)


if __name__ == "__main__":
    import sys
    try:
        print(json.dumps(build(json.load(sys.stdin))))
    except (ValueError, KeyError, TypeError, AttributeError) as exc:
        print(json.dumps({"error": str(exc)}))
