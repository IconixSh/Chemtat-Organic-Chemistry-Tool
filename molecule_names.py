"""Resolve display names independently of reaction and stereochemistry calculations."""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from rdkit import Chem
from local_naming import verified_names
from molecule_builder import COMMON_NAMES, name_for


def resolve_names(structures):
    canonical = {}
    for s in structures:
        mol = Chem.MolFromSmiles(s)
        if mol and mol.GetNumAtoms():
            canonical[s] = Chem.MolToSmiles(mol)
    unique = set(canonical.values())
    batch = verified_names(unique - COMMON_NAMES.keys())
    with ThreadPoolExecutor(max_workers=4) as pool:
        names = dict(zip(unique, pool.map(lambda s: name_for(s, batch=batch), unique)))
    return {s: names.get(canonical.get(s)) for s in structures}

if __name__ == "__main__":
    structures = list(dict.fromkeys(json.load(sys.stdin)["structures"]))
    print(json.dumps(resolve_names(structures)))
