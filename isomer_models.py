"""Spatial comparisons for the stereochemistry workspace."""
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms, rdFMCS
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


def reference_frame(coords, anchor, axis, reference, tilt=0):
    """Place a shared bond horizontally using a proper rotation, preserving chirality."""
    x = coords[axis]-coords[anchor]
    x /= np.linalg.norm(x)
    z = np.cross(x, coords[reference]-coords[anchor])
    if np.linalg.norm(z) < 1e-6:
        return coords
    z /= np.linalg.norm(z)
    y = np.cross(z, x)
    c, s = np.cos(tilt), np.sin(tilt)
    return (coords-(coords[anchor]+coords[axis])/2) @ np.column_stack((x,c*y+s*z,c*z-s*y))


def comparison_pose(mol, other, xyz, target, same_graph):
    a, b = Chem.RemoveHs(mol), Chem.RemoveHs(other)
    if not same_graph:
        common = rdFMCS.FindMCS([a,b],timeout=1,bondCompare=rdFMCS.BondCompare.CompareOrderExact)
        if not common.numAtoms or common.canceled:
            return xyz,target,{},{}
        query = Chem.MolFromSmarts(common.smartsString)
        left,right = a.GetSubstructMatch(query),b.GetSubstructMatch(query)
        pairs = list(zip(left,right))
        if not pairs:
            return xyz,target,{},{}
        x,y = xyz-xyz[list(left)].mean(axis=0), target-target[list(right)].mean(axis=0)
        u,_,vt = np.linalg.svd(y[list(right)].T @ x[list(left)])
        rot = u @ np.diag([1,1,np.linalg.det(u @ vt)]) @ vt
        def outside(m,indices):
            return {i:"" for i in range(m.GetNumAtoms()) if i not in indices}
        return x,y@rot,outside(a,left),outside(b,right)
    if Chem.MolToSmiles(a)==Chem.MolToSmiles(b):
        return xyz,xyz.copy(),{},{}
    ca,cb = (dict(Chem.FindMolChiralCenters(Chem.Mol(m),useLegacyImplementation=False)) for m in (a,b))
    alkene = {Chem.BondStereo.STEREOE:"E",Chem.BondStereo.STEREOZ:"Z"}
    best = None
    for mapping in b.GetSubstructMatches(a,uniquify=False,maxMatches=128):
        centres = [i for i in ca if mapping[i] in cb and ca[i]!=cb[mapping[i]]]
        double = []
        for bond in a.GetBonds():
            if bond.GetStereo() not in alkene:
                continue
            i,j = bond.GetBeginAtomIdx(),bond.GetEndAtomIdx()
            match = b.GetBondBetweenAtoms(mapping[i],mapping[j])
            if match.GetStereo() in alkene and match.GetStereo()!=bond.GetStereo():
                double.append((i,j,alkene[bond.GetStereo()],alkene[match.GetStereo()]))
        if not centres and not double:
            continue
        if double:
            i,j,*_ = double[0]
            k = next(n.GetIdx() for n in a.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx()!=j)
            tilt = 0
        else:
            k = centres[0]
            # Keep the carbon backbone in a common plane and show depth from an angle.
            neighbours = sorted(a.GetAtomWithIdx(k).GetNeighbors(),
                                key=lambda n:(n.GetAtomicNum()!=6,-n.GetDegree(),n.GetIdx()))
            i,j = (n.GetIdx() for n in neighbours[:2])
            tilt = 1.44
        x = reference_frame(xyz,i,j,k,tilt)
        y = reference_frame(target,mapping[i],mapping[j],mapping[k],tilt)
        score = (len(centres)+len(double),np.linalg.norm(x[:len(mapping)]-y[list(mapping)]))
        if best is None or score<best[0]:
            left = {i:ca[i] for i in centres}
            right = {mapping[i]:cb[mapping[i]] for i in centres}
            for i,j,l,r in double:
                left.update({i:l,j:l})
                right.update({mapping[i]:r,mapping[j]:r})
            best = score,x,y,left,right
    return best[1:] if best else (xyz,target,{}, {})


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
            frames.append(reference_frame(coords,1,2,0,.35).round(4).tolist())
        left["positions"] = frames[0]
        left["sites"] = {3:""}
        return dict(left=left, right={**left,"positions":frames[-1]}, torsion=frames)
    if (b is None or b["smiles"] == a["mirror"]) and a["mirror"] != a["smiles"]:
        other = Chem.Mol(mol)
        for atom in other.GetAtoms():
            atom.InvertChirality()
        Chem.AssignStereochemistry(other,cleanIt=True,force=True)
        target = xyz * [-1, 1, 1]
    elif b is None or b["smiles"] == a["smiles"]:
        other, target = mol, xyz.copy()
    else:
        other = embed(b["smiles"])
        target = other.GetConformer().GetPositions()
        target -= target.mean(axis=0)
    x,y,sites_a,sites_b = comparison_pose(mol,other,xyz,target,not b or a["graph"]==b["graph"])
    return dict(left=dict(model(mol,x),sites=sites_a),right=dict(model(other,y),sites=sites_b),
                initial=model(mol,x*[-1,1,1])["positions"] if not b or b["smiles"]==a["mirror"] else model(other,target)["positions"])


def tautomers(mol):
    enum = rdMolStandardize.TautomerEnumerator()
    enum.SetMaxTautomers(24)
    forms = enum.Enumerate(mol)
    return list(forms)
