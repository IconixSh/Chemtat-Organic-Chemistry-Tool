"""Schematic beta elimination, keeping atom indices stable during proton transfer."""
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from trajectory import fraction, unit


class EliminationTrajectory:
    def __init__(self, substrate, base, product, leaving, mechanism, embed, donor_index=None):
        self.e1 = mechanism == "E1"
        self.alpha = product.GetIntProp("alpha")
        self.beta = product.GetIntProp("beta")
        self.leaving = leaving
        atoms, xyz, self.bonds = embed(substrate)
        explicit = Chem.AddHs(substrate)
        conf = Chem.Conformer(len(atoms))
        for i, point in enumerate(xyz):
            conf.SetAtomPosition(i, point)
        explicit.AddConformer(conf, assignId=True)
        conf = explicit.GetConformer()
        hydrogens = [a.GetIdx() for a in explicit.GetAtomWithIdx(self.beta).GetNeighbors()
                     if a.GetAtomicNum() == 1]
        def torsion(h):
            return abs(rdMolTransforms.GetDihedralDeg(conf, leaving, self.alpha, self.beta, h))
        self.h = max(hydrogens, key=torsion)
        if not self.e1:
            if explicit.GetBondBetweenAtoms(self.alpha, self.beta).IsInRing():
                # A ring flip can expose an axial leaving group without changing
                # stereochemistry. Search conformers before declaring it unavailable.
                for seed in range(183,195):
                    if torsion(self.h) >= 150:
                        break
                    params = AllChem.ETKDGv3()
                    params.randomSeed = seed
                    candidate = Chem.Mol(explicit)
                    if AllChem.EmbedMolecule(candidate, params) < 0:
                        continue
                    explicit = candidate
                    conf = explicit.GetConformer()
                    self.h = max(hydrogens, key=torsion)
                if torsion(self.h) < 150:
                    raise ValueError("An anti-periplanar beta hydrogen was not found in the sampled ring conformer.")
            else:
                rdMolTransforms.SetDihedralDeg(conf, leaving, self.alpha, self.beta, self.h, 180)
        self.start = conf.GetPositions()
        self.outward = unit(self.start[leaving]-self.start[self.alpha])
        self.transfer = unit(self.start[self.h]-self.start[self.beta])
        retained = [a.GetIdx() for a in explicit.GetAtomWithIdx(self.alpha).GetNeighbors()
                    if a.GetIdx() != leaving]
        a,b,c = self.start[retained]
        normal = unit(np.cross(b-a,c-a))
        self.planar = normal * ((a-self.start[self.alpha]) @ normal)

        # Relax the alkene from the reacting conformer so unchanged atoms retain
        # their correspondence, including every spectator hydrogen.
        alkene = Chem.RWMol(explicit)
        alkene.GetBondBetweenAtoms(self.alpha, self.beta).SetBondType(Chem.BondType.DOUBLE)
        for idx in (self.alpha,self.beta):
            alkene.GetAtomWithIdx(idx).SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
        # Acid-catalysed dehydration starts from an activated alcohol. Move the
        # entire departing water molecule together, including both hydrogens.
        self.departing = [leaving] + [n.GetIdx() for n in explicit.GetAtomWithIdx(leaving).GetNeighbors()
                                      if n.GetAtomicNum() == 1]
        removed = {*self.departing,self.h}
        for idx in sorted(removed, reverse=True):
            alkene.RemoveAtom(idx)
        Chem.SanitizeMol(alkene)
        fixed = list(i for i in range(len(atoms)) if i not in removed)
        if AllChem.UFFHasAllMoleculeParams(alkene):
            AllChem.UFFOptimizeMolecule(alkene,maxIters=150)
        self.end = self.start.copy()
        self.end[fixed] = alkene.GetConformer().GetPositions()

        incoming, base_xyz, links = embed(base)
        self.offset = len(atoms)
        base_atom = base.GetAtomWithIdx(donor_index) if donor_index is not None else next((a for a in base.GetAtoms() if a.GetFormalCharge()<0),None)
        if base_atom is None:
            base_atom = next(a for a in base.GetAtoms() if a.GetSymbol() in ("N","O"))
        local = base_atom.GetIdx()
        self.base = self.offset + local
        # Turn proton-accepting atom toward the beta H.
        self.base_xyz = base_xyz-base_xyz[local]
        away = self.base_xyz.mean(axis=0)
        if away @ self.transfer < 0:
            axis = unit(np.cross(self.transfer,np.eye(3)[np.argmin(abs(self.transfer))]))
            self.base_xyz = 2*np.outer(self.base_xyz@axis,axis)-self.base_xyz
        self.atoms = atoms+incoming
        self.charges = [a.GetFormalCharge() for a in explicit.GetAtoms()] + [
            a.GetFormalCharge() for a in Chem.AddHs(base).GetAtoms()]
        self.links = [(i+self.offset,j+self.offset) for i,j in links]
        self.radii = np.array([Chem.GetPeriodicTable().GetRvdw(a) for a in self.atoms])
        self.camera_atoms = {"reaction center": self.alpha, "target": self.h, "β-hydrogen": self.h,
                             "beta carbon": self.beta, "leaving group": leaving, "base": self.base}

    def frame(self,t):
        loss = fraction(t,.08,.36) if self.e1 else fraction(t,.23,.82)
        transfer = fraction(t,.49,.89) if self.e1 else loss
        xyz = self.start + (self.end-self.start)*transfer
        if self.e1:
            xyz[self.alpha] += self.planar*loss*(1-transfer)
        xyz[self.departing] += 3*self.outward*loss
        proton = self.start[self.h]
        xyz[self.h] = proton + 1.45*self.transfer*transfer
        base_dist = Chem.GetPeriodicTable().GetRcovalent(self.atoms[self.base]) + .31
        base_origin = proton+self.transfer*(2.9*(1-transfer)+(1.45+base_dist)*transfer)
        coords = np.vstack((xyz,self.base_xyz+base_origin))
        bonds = self.links.copy()
        partial = []
        def change(a,b,order):
            if order>=.999:
                bonds.append((a,b))
            elif order>.001:
                partial.append((a,b,order))
        for a,b in self.bonds:
            if {a,b} == {self.alpha,self.leaving}:
                change(a,b,1-loss)
            elif {a,b} == {self.beta,self.h}:
                change(a,b,1-transfer)
            else:
                bonds.append((a,b))
        change(self.base,self.h,transfer)
        charges = self.charges.copy()
        if loss>=.999:
            charges[self.leaving]-=1
        if self.e1 and loss>=.999 and transfer<.999:
            charges[self.alpha]+=1
        if transfer>=.999:
            charges[self.base]+=1
        labels = [a+"+"*q+"-"*(-q) for a,q in zip(self.atoms,charges)]
        if t>=.90:
            note="Alkene product. The base has accepted the beta hydrogen and the carbon-carbon double bond is complete."
        elif self.e1 and loss<.999:
            note="E1 | Ionization. The leaving group departs with the bonding pair."
        elif self.e1 and transfer==0:
            note="E1 | A carbocation forms before the base removes a beta hydrogen."
        elif self.e1:
            note="E1 | Deprotonation. The beta C-H electrons form the alkene pi bond."
        else:
            note="E2 | The base removes a beta hydrogen anti to the leaving group. Proton transfer, departure and pi-bond formation occur in one step."
        pi = [(self.alpha,self.beta,transfer)] if transfer>.001 else []
        return labels,coords,bonds,partial,[],note,pi
