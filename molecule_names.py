"""Resolve display names independently of reaction and stereochemistry calculations."""
import json
import sys
from concurrent.futures import ThreadPoolExecutor
from molecule_builder import name_for

if __name__ == "__main__":
    structures = list(dict.fromkeys(json.load(sys.stdin)["structures"]))
    with ThreadPoolExecutor(max_workers=4) as pool:
        print(json.dumps(dict(zip(structures, pool.map(name_for, structures)))))
