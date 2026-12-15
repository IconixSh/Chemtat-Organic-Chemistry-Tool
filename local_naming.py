"""Generate systematic names locally and accept only exact OPSIN round trips."""
from importlib.util import find_spec
from pathlib import Path
import subprocess

from rdkit import Chem


def parse_names(names):
    """One Java process per batch. OPSIN emits an empty line on parse failure."""
    spec = find_spec("py2opsin")
    if not names or not spec or not spec.origin:
        return {}
    jar = next(Path(spec.origin).parent.glob("opsin-cli-*-jar-with-dependencies.jar"), None)
    if not jar or any(not n or len(n) > 512 or "\n" in n or "\r" in n for n in names):
        return {}
    try:
        result = subprocess.run(
            ["java", "-Xmx256m", "-Dfile.encoding=UTF-8", "-jar", str(jar), "-osmi"],
            input="\n".join(names) + "\n", stdout=subprocess.PIPE, stderr=subprocess.DEVNULL,
            encoding="utf-8", timeout=10, check=True,
            creationflags=getattr(subprocess, "CREATE_NO_WINDOW", 0))
    except (OSError, subprocess.SubprocessError, UnicodeError):
        return {}
    rows = result.stdout.splitlines()
    if len(rows) != len(names):
        return {}
    return {n: row for n, row in zip(names, rows) if row}


def verified_names(structures):
    """Keys are input SMILES. Never infer a name from formula or connectivity alone."""
    if not structures:
        return {}
    try:
        from nispo import mol_to_iupac
    except ImportError:
        return {}
    candidates = {}
    for s in dict.fromkeys(structures):
        mol = Chem.MolFromSmiles(s)
        if not mol or not 0 < mol.GetNumAtoms() <= 80:
            continue
        for atom in mol.GetAtoms():
            atom.SetAtomMapNum(0)
        graph = Chem.MolToSmiles(mol)
        try:
            name = mol_to_iupac(mol)
        except Exception:
            # Unsupported structures must not discard other names in the batch.
            continue
        if isinstance(name, str) and name and len(name) <= 512 and len(name.splitlines()) == 1:
            candidates[s] = (graph, name.strip())
    parsed = parse_names(list(dict.fromkeys(n for _, n in candidates.values())))
    verified = {}
    for s, (graph, name) in candidates.items():
        if name in parsed:
            rebuilt = Chem.MolFromSmiles(parsed[name])
            if rebuilt and Chem.MolToSmiles(rebuilt) == graph:
                verified[s] = name
    return verified
