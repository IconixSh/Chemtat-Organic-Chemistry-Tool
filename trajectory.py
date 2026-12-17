"""Schematic reaction coordinates in the atom order of the starting materials."""
import numpy as np
from rdkit import Chem


def fraction(t, start, end):
    u = min(1., max(0., (t-start)/(end-start)))
    return u*u*(3-2*u)


def unit(v):
    return v / max(np.linalg.norm(v), 1e-9)


def branch(bonds, root, blocked):
    visited = {blocked}
    stack = [root]
    result = []
    while stack:
        i = stack.pop()
        if i in visited:
            continue
        visited.add(i)
        result.append(i)
        stack.extend(b if a == i else a for a, b in bonds if i in (a, b))
    return result


class Trajectory:
    def __init__(self, substrate, nuc, product, leaving, path, embed):
        atoms, points, bonds = embed(substrate)
        incoming, coords, links = embed(nuc)
        self.atoms = atoms + incoming
        self.points, self.bonds = points, bonds
        self.leaving = leaving
        self.center = next(n.GetIdx() for n in substrate.GetAtomWithIdx(leaving).GetNeighbors()
                           if n.GetSymbol() == "C")
        self.departing = branch(bonds, leaving, self.center)
        formed = product.GetBondWithIdx(product.GetNumBonds()-1)
        target = formed.GetBeginAtomIdx()
        self.target = target + int(target >= leaving)
        donor = formed.GetEndAtomIdx() - (product.GetNumAtoms()-nuc.GetNumAtoms())
        self.offset = len(atoms)
        self.donor = self.offset + donor
        self.incoming = coords - coords[donor]
        self.links = [(i+self.offset,j+self.offset) for i,j in links]
        self.sn1 = path.startswith("SN1")
        self.shift = self.target != self.center
        self.group = None
        if self.shift:
            self.group = (product.GetIntProp("migratingAtom") if product.HasProp("migratingAtom")
                          else next(i for i in self.neighbors(self.target) if atoms[i] == "H"))
            self.moving = branch(bonds, self.group, self.target)
        self.axis = unit(points[leaving]-points[self.center])
        self.initial_charge = {a.GetIdx()+offset:a.GetFormalCharge()
                               for m,offset in ((substrate,0),(nuc,self.offset)) for a in m.GetAtoms()}
        self.free_neighbors = [i for i in self.neighbors(self.center) if i != leaving]
        self.crowding = sum(atoms[i]=="C" for i in self.free_neighbors)
        self.radii = np.array([Chem.GetPeriodicTable().GetRvdw(a) for a in self.atoms])
        self.contact_length = (Chem.GetPeriodicTable().GetRcovalent("C") +
                               Chem.GetPeriodicTable().GetRcovalent(self.atoms[self.donor]))
        if not self.sn1:
            self.clear_backside(substrate)
        adjacent = [j if i==donor else i for i,j in links if donor in (i,j)]
        self.oriented = len(adjacent)==1 and incoming[donor] in ("O","S","C")
        if self.oriented:
            self.orient_donor(nuc, donor, adjacent[0])

    def clear_backside(self, substrate):
        """Select a staggered conformer when a flexible chain folds into the attack path."""
        for root in self.free_neighbors:
            if self.atoms[root]!="C":
                continue
            bond=substrate.GetBondBetweenAtoms(self.center,root)
            if bond.IsInRing() or bond.GetBondType()!=Chem.BondType.SINGLE:
                continue
            moving=branch(self.bonds,root,self.center)
            moving.remove(root)
            if not any(self.atoms[i]!="H" for i in moving):
                continue
            fixed=[i for i in range(self.offset) if i not in moving and i not in (root,self.center)]
            origin=self.points[root]
            axis=unit(origin-self.points[self.center])
            rel=self.points[moving]-origin
            parallel=np.outer(rel @ axis,axis)
            path=[]
            for t in (0.,.5,.75,1.):
                pts,direction,addition,*_=self.geometry(t)
                path.append(pts[self.target]+direction*(5*(1-addition)+self.contact_length*addition))
            obstacles=np.vstack((self.points[fixed],path))
            limits=self.radii[moving,None]+np.r_[self.radii[fixed],np.full(len(path),self.radii[self.donor])]
            def penalty(points):
                distance=np.linalg.norm(points[:,None]-obstacles,axis=2)
                return np.square(np.maximum(0,.85*limits-distance)).sum()
            original=self.points[moving]
            if penalty(original)<.01:
                continue
            alternatives=[original]+[origin+parallel-.5*(rel-parallel)+sign*np.sqrt(.75)*np.cross(axis,rel)
                                     for sign in (-1,1)]
            self.points[moving]=min(alternatives,key=penalty)

    def orient_donor(self, nuc, donor, neighbor):
        """Choose one rigid orientation for the whole approach, preserving the attack axis."""
        geometry = [self.geometry(t) for t in (0., .5, .75, 1.)]
        approach = geometry[-1][1]
        bond = unit(self.incoming[neighbor])
        # Carboxylate: keep the new C-O bond in the acyl plane. Try both
        # planar rotamers. For other donors sample rotation about the old bond.
        atom = nuc.GetAtomWithIdx(donor)
        carbonyl = None
        if neighbor < nuc.GetNumAtoms():  # The model also contains explicit hydrogens.
            adjacent = nuc.GetAtomWithIdx(neighbor)
            carbonyl = next((b.GetOtherAtomIdx(neighbor) for b in adjacent.GetBonds()
                             if b.GetBondTypeAsDouble()==2 and b.GetOtherAtomIdx(neighbor)!=donor
                             and b.GetOtherAtom(adjacent).GetSymbol()=="O"),None)
        angle = 117 if carbonyl is not None else 109.5
        if atom.GetHybridization()==Chem.HybridizationType.SP:
            angle = 180
        ref = self.incoming[carbonyl] if carbonyl is not None else np.eye(3)[np.argmin(abs(bond))]
        def basis(axis, guide):
            z = unit(np.cross(axis,guide))
            return np.array([axis,np.cross(z,axis),z])
        local = self.incoming @ basis(bond,ref).T
        _,u,v = basis(approach,np.eye(3)[np.argmin(abs(approach))])
        theta = np.deg2rad(180-angle)
        poses = []
        rolls = 2 if carbonyl is not None else 8
        for phi in np.arange(18)*np.pi/9:
            radial = np.cos(phi)*u+np.sin(phi)*v
            axis = np.cos(theta)*approach+np.sin(theta)*radial
            side = np.cos(theta)*radial-np.sin(theta)*approach
            for roll in np.arange(rolls)*2*np.pi/rolls:
                guide = np.cos(roll)*side+np.sin(roll)*np.cross(axis,side)
                poses.append(local @ basis(axis,guide))
        poses = np.array(poses)
        score = np.zeros(len(poses))
        # Score only contacts between the fragments. The new bond and its
        # immediate 1-3 contacts are constrained by the chosen bond angle.
        radii = self.radii[self.offset:,None]+self.radii[None,:self.offset]
        radii[donor,:] = 0
        radii[neighbor,self.target] = 0
        for pts,direction,addition,*_ in geometry:
            center = pts[self.target]+direction*(5*(1-addition)+self.contact_length*addition)
            for i,p in enumerate(pts):
                distances = np.linalg.norm(poses+(center-p),axis=2)
                score += np.square(np.maximum(0,radii[:,i]-distances)).sum(axis=1)
        self.incoming = poses[score.argmin()]

    def neighbors(self, atom):
        return [b if a==atom else a for a,b in self.bonds if atom in (a,b)]

    def approach_trials(self, coords, center, retained):
        if len(retained) != 3:
            return []
        origin = coords[center]
        # Prefer a heavy substituent when illustrating an occupied direction.
        blocker = max(retained, key=lambda i: self.atoms[i] != "H")
        def trial(label, reason, direction, stop_distance, obstacle=None):
            axis = unit(direction)
            return dict(label=label, reason=reason, blocker=obstacle,
                        start=(origin + (stop_distance + 1.8)*axis).tolist(),
                        stop=(origin + stop_distance*axis).tolist())

        occupied = coords[blocker] - origin
        crowded = trial("Through a substituent",
                        f"The donor runs into {self.atoms[blocker]} {blocker+1}. Repulsion between occupied electron clouds makes this path unfavorable.",
                        occupied, np.linalg.norm(occupied) + .85, blocker)
        if self.sn1:
            # The opposite extension of a C–substituent bond points into the
            # gap between the other two substituents, in the carbocation plane.
            other = trial("In the carbon plane",
                          "The empty p orbital has a node in this plane, so the donor overlaps poorly with it.",
                          -occupied, 1.25)
        else:
            front = coords[self.leaving] - origin
            other = trial("From the leaving-group side",
                          "The leaving group blocks this path. The donor misses the carbon-side lobe of the C–leaving group σ* orbital.",
                          front, np.linalg.norm(front) + .85, self.leaving)
        return [other, crowded]

    def teaching_points(self):
        if not self.sn1:
            _, coords, *_ = self.frame(.5)
            c = coords[self.center]
            return [{"frame": 50, "center": self.center, "label": "\u2021",
                     "arrows": [[(c - distance*self.axis).tolist() for distance in (2.7,.5)]],
                     "approaches": self.approach_trials(coords, self.center, self.free_neighbors),
                     "title": "SN2 transition state",
                     "text": "The incoming nucleophile and departing group each have a partial bond to carbon (dashed amber). This fleeting energy maximum occurs during one concerted step as the carbon inverts."}]
        points = []
        stages = [(30, self.center, self.free_neighbors)]
        if self.shift:
            stages.append((61, self.target, [i for i in self.neighbors(self.target) if i != self.group]))
        for frame, center, retained in stages:
            _, coords, *_ = self.frame(frame/100)
            arrows = []
            if len(retained) == 3:
                a,b,c = coords[retained]
                normal = unit(np.cross(b-a,c-a))
                for sign in (-1, 1):
                    arrows.append([(coords[center]+sign*length*normal).tolist() for length in (2.5,.48)])
            text = ("The leaving group has taken the bonding pair, leaving a positively charged carbon."
                    if frame == 30 else "The shift has moved the positive charge to this carbon.")
            if arrows:
                text += " The two arrows show possible approaches to the empty p orbital from opposite faces of the planar carbocation. Their likelihoods can differ."
            if self.shift and frame == 30:
                text += " This pathway rearranges before capture."
            points.append(dict(frame=frame, center=center, label="C+", arrows=arrows,
                               approaches=self.approach_trials(coords, center, retained),
                               title="Carbocation formed" if frame == 30 else "Rearranged carbocation", text=text))
        return points

    def geometry(self, t):
        pts = self.points.copy()
        c, lg, target = self.center, self.leaving, self.target
        loss = fraction(t, .05, .30) if self.sn1 else fraction(t,.12,.88)
        move = fraction(t,.33,.60) if self.shift else 0
        addition = fraction(t,.64 if self.shift else .45, .95) if self.sn1 else loss
        pts[self.departing] += 3.4*self.axis*loss
        # Move the centre through the plane of its retained substituents.
        if len(self.free_neighbors)==3:
            a,b,d = pts[self.free_neighbors]
            normal = unit(np.cross(b-a,d-a))
            to_plane = normal * ((a-pts[c]) @ normal)
            pts[c] += to_plane * loss * (1 if self.sn1 else 2)
        approach = -self.axis
        if self.shift:
            destination = pts[c] + self.axis*np.linalg.norm(self.points[self.group]-self.points[target])
            pts[self.moving] += move*(destination-self.points[self.group])
            retained = [i for i in self.neighbors(target) if i != self.group]
            if len(retained)==3:
                a,b,d = pts[retained]
                normal = unit(np.cross(b-a,d-a))
                if normal @ (self.points[self.group]-pts[target]) < 0:
                    normal *= -1
                pts[target] += move * normal * ((a-pts[target]) @ normal)
                approach = normal
        if self.sn1 and not self.shift and len(self.free_neighbors)==3:
            approach = normal if normal @ self.axis < 0 else -normal
        if self.sn1:
            pts[target] += .35*addition*approach
        return pts,approach,addition,loss,move

    def frame(self, t):
        pts,approach,addition,loss,move = self.geometry(t)
        c, lg, target = self.center, self.leaving, self.target
        incoming = self.incoming.copy()
        if not self.oriented and incoming.mean(axis=0) @ approach < 0:
            axis = unit(np.cross(approach, np.eye(3)[np.argmin(abs(approach))]))
            incoming = 2*np.outer(incoming @ axis, axis)-incoming
        incoming += pts[target] + approach*(5*(1-addition)+self.contact_length*addition)
        bonds = list(self.links)
        partial = []
        def changing(i,j,order):
            if order >= .999:
                bonds.append((i,j))
            elif order > .001:
                partial.append((i,j,order))
        for i,j in self.bonds:
            if {i,j} == {lg,c}:
                changing(i,j,1-loss)
            elif self.shift and {i,j} == {self.group,target}:
                changing(i,j,1-move)
            else:
                bonds.append((i,j))
        if self.shift:
            changing(c,self.group,move)
        changing(target,self.donor,addition)
        charge = self.initial_charge.copy()
        if loss > .99:
            charge[lg] -= 1
        if self.sn1 and loss > .99 and addition < .99:
            charge[target if move>.5 else c] = 1
        if addition > .99:
            charge[self.donor] += 1
        charges = (charge.get(i,0) for i in range(len(self.atoms)))
        labels = [s+"+"*q+"-"*(-q) for s,q in zip(self.atoms,charges)]
        near = []
        if .01 < addition < .99:
            for i in range(self.offset):
                if i == target or i in self.departing:
                    continue
                if np.linalg.norm(pts[i]-incoming[self.donor-self.offset]) < .85*(self.radii[i]+self.radii[self.donor]):
                    near.append((i,self.donor))
        if t >= .95:
            note = "Product formed. The new carbon-nucleophile bond is complete."
        elif not self.sn1:
            note = ("SN2 | One concerted step. Backside approach aligns the donating electron pair with the C-LG antibonding orbital. "
                    "Bond formation and departure overlap as the carbon inverts.")
        elif loss < .999:
            note = "SN1 | Ionization. The leaving group takes the bonding pair. A planar carbocation forms before attack."
        elif self.shift and move < .999:
            kind = "hydride" if self.atoms[self.group]=="H" else "alkyl group"
            note = f"SN1 | A neighboring {kind} moves with its bonding pair. The positive charge moves to the more stabilized carbon."
        else:
            note = "SN1 | Capture. The nucleophile approaches one face of the planar carbocation. Either face can accept its electron pair."
        return labels, np.vstack((pts,incoming)), bonds, partial, near, note


class ProtonTransfer:
    """Append proton exchange with a second equivalent without changing atom IDs."""
    def __init__(self, track, last_pause, name, acid):
        self.track, self.pause = track, last_pause / 100
        self.name, self.acid = name, acid
        self.shift = len(track.incoming)
        d = track.donor
        self.acceptor = d + self.shift
        self.links = [(i+self.shift,j+self.shift) for i,j in track.links]
        adjacent = [j if i == d else i for i,j in track.links if d in (i,j)]
        # Orient both copies with the existing bonds away from the new bond.
        _, end, *_ = track.frame(1)
        approach = unit(end[d]-end[track.target])
        direction = unit(sum(unit(track.incoming[i-track.offset]) for i in adjacent))

        def orient(axis, coords=track.incoming):
            bisector = unit(direction+axis)
            if np.linalg.norm(bisector) < .99:
                bisector = unit(np.cross(axis, np.eye(3)[np.argmin(abs(axis))]))
            return 2*np.outer(coords @ bisector,bisector)-coords

        track.incoming = orient(approach)
        _, end, *_ = track.frame(1)
        hydrogens = [i for i in adjacent if track.atoms[i]=="H"]
        def clearance(i):
            point = end[d]+2.7*unit(end[i]-end[d])
            return min(np.linalg.norm(point-end[j])-track.radii[j]
                       for j in range(len(end)) if j not in (d,i))
        self.h = max(hydrogens,key=clearance)
        self.axis = unit(end[self.h]-end[d])
        self.length = np.linalg.norm(end[self.h]-end[d])
        self.copy = orient(self.axis)

    def frame(self,t):
        # Keep the attack-angle stops at their original times.
        attack = t if t <= self.pause else min(1., self.pause+(t-self.pause)*(1-self.pause)/(.72-self.pause))
        labels, xyz, bonds, partial, near, note = self.track.frame(attack)
        d, h, a = self.track.donor, self.h, self.acceptor
        labels.extend(self.track.atoms[self.track.offset:])
        bonds.extend(self.links)
        distance = 2*self.length+.7+1.6*(1-fraction(t,.66,.79)+fraction(t,.93,1))
        base = xyz[d]+distance*self.axis
        progress = fraction(t,.79,.93)
        xyz[h] += progress*(base-self.axis*self.length-xyz[h])
        if progress > 0:
            bonds = [(i,j) for i,j in bonds if {i,j}!={d,h}]
            if progress < 1:
                partial.extend([(d,h,1-progress),(a,h,progress)])
            else:
                bonds.append((a,h))
        if progress >= .5:
            labels[d] = self.track.atoms[d]
            labels[a] += "+"
        if attack >= .95:
            note = (f"The intermediate is positively charged. A second molecule of {self.name} acts as a base and accepts the highlighted proton."
                    if progress < 1 else
                    f"The product is neutral at the attack site. The proton is now on {self.acid}, the conjugate acid of {self.name}.")
        return labels, np.vstack((xyz,self.copy+base)), bonds, partial, near, note
