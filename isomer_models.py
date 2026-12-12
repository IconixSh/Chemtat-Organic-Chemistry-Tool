"""Spatial comparisons for the stereochemistry workspace."""
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from rdkit.Chem.MolStandardize import rdMolStandardize


def embed(smiles):
    mol = Chem.AddHs(Chem.MolFromSmiles(smiles))
    params = AllChem.ETKDGv3()
    params.randomSeed = 710
    if mol.GetNumAtoms() > 200 or AllChem.EmbedMolecule(mol, params) < 0:
        raise ValueError("3D coordinates are unavailable for this structure.")
    if AllChem.MMFFHasAllMoleculeParams(mol):
        AllChem.MMFFOptimizeMolecule(mol)
    return mol


def model(mol, positions):
    return dict(symbols=[a.GetSymbol() for a in mol.GetAtoms()],
                bonds=[[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()] for b in mol.GetBonds()],
                positions=positions.round(4).tolist())


def spatial(a, b, conformer=False):
    mol = embed(a["smiles"])
    xyz = mol.GetConformer().GetPositions()
    xyz -= xyz.mean(axis=0)
    left = model(mol, xyz)
    if conformer:
        conf = mol.GetConformer()
        frames = []
        for angle in range(180, 59, -5):
            rdMolTransforms.SetDihedralDeg(conf, 0, 1, 2, 3, angle)
            coords = conf.GetPositions()
            frames.append((coords - coords.mean(axis=0)).round(4).tolist())
        left["positions"] = frames[0]
        return dict(left=left, right={**left,"positions":frames[-1]}, torsion=frames)
    if b is None or b["smiles"] == a["mirror"] != a["smiles"]:
        other = mol
        target = xyz * [-1, 1, 1]
    elif b["smiles"] == a["smiles"]:
        other, target = mol, xyz.copy()
    else:
        other = embed(b["smiles"])
        target = other.GetConformer().GetPositions()
        target -= target.mean(axis=0)
    aligned = target.copy()
    if not b or a["graph"] == b["graph"]:
        # Match equivalent heavy atoms, allowing rotations but never reflections.
        # Include hydrogen directions in the fit for single-centre mirror pairs.
        mappings = other.GetSubstructMatches(mol, uniquify=False, maxMatches=128)
        best = float("inf")
        for mapping in mappings:
            mapped = target[list(mapping)]
            u, _, vt = np.linalg.svd(mapped.T @ xyz)
            rot = u @ np.diag([1, 1, np.linalg.det(u @ vt)]) @ vt
            error = np.linalg.norm(mapped @ rot - xyz)
            if error < best:
                best, aligned = error, target @ rot
    return dict(left=left, right=model(other, aligned), initial=model(other,target)["positions"])


def tautomers(mol):
    enum = rdMolStandardize.TautomerEnumerator()
    enum.SetMaxTautomers(24)
    forms = enum.Enumerate(mol)
    return list(forms)
