"""Schematic solvent coordination and atom-conserving aqueous Grignard workup."""
from copy import deepcopy
import numpy as np


def unit(vector):
    return vector / max(np.linalg.norm(vector), 1e-9)


def add_ether(model, geometry, forming):
    mg = model["symbols"].index("Mg")
    elements, xyz, _, bonds = geometry("CCOCC")
    oxygen = elements.index("O")
    relative = xyz - xyz[oxygen]
    # Point the ethyl groups away from Mg and use free space around the metal.
    outward = unit(relative.mean(axis=0))
    candidates = np.array([[x,y,z] for x in (-1,0,1) for y in (-1,0,1)
                           for z in (-1,0,1) if (x,y,z)!=(0,0,0)], dtype=float)
    start, end = (np.array(model[k][mg]) for k in ("start","end"))
    for ligand in range(2):
        occupied = np.array([p for p in model["end"] if p is not None])
        def clearance(axis):
            distances=np.linalg.norm(occupied-(end+2.1*axis),axis=1)
            return min(distances[np.linalg.norm(occupied-end,axis=1)>.01])
        axis=max(map(unit,candidates),key=clearance)
        normal=unit(outward-axis)
        rotated=relative-2*np.outer(relative@normal,normal)
        offset=len(model["symbols"])
        model["symbols"].extend(elements)
        model["start"].extend((rotated+start+(4.2 if forming else 2.1)*axis).round(3).tolist())
        model["end"].extend((rotated+end+2.1*axis).round(3).tolist())
        for phase in ("before","after"):
            model[phase].extend([a+offset,b+offset,n] for a,b,n in bonds)
        atoms=list(range(offset,offset+len(elements)))
        model["reagentAtoms"].extend(atoms)
        model.setdefault("participants",[]).append(dict(label="Diethyl ether",structure="CCOCC",atoms=atoms,
            terms=["Dry diethyl ether","dry ether","ether","(C₂H₅)₂O"]))
        model.setdefault("coordination",[]).append(dict(donor=offset+oxygen,metal=mg,forming=forming))
    model["action"]=("Magnesium inserts into the carbon–halogen bond. " if forming else
                     "The organomagnesium carbon forms a C–C bond to the carbonyl carbon. The carbonyl π bond opens and its oxygen binds magnesium, giving the alkoxide. ")
    model["action"]+="Dashed contacts show ether oxygen lone pairs coordinating magnesium. The two ligands illustrate one solvation arrangement."


def carbonyl_approach(model):
    """Move the intact carbonyl into an open coordination site before alkyl transfer."""
    mg=model["symbols"].index("Mg")
    o=next(i for a,b,n in model["before"] if n==2 for i in (a,b) if model["symbols"][i]=="O")
    incoming=next(p["atoms"] for p in model["participants"] if o in p["atoms"])
    xyz=np.array(model["start"])
    fixed=np.delete(xyz,incoming,axis=0)
    def pose(direction):
        return xyz[incoming]-xyz[o]+xyz[mg]+2.2*unit(np.array(direction))
    candidates=[pose((x,y,z)) for x in (-1,0,1) for y in (-1,0,1) for z in (-1,0,1) if (x,y,z)!=(0,0,0)]
    xyz[incoming]=max(candidates,key=lambda p:np.linalg.norm(p[:,None]-fixed,axis=2).min())
    approach=deepcopy(model)
    addition=deepcopy(model)
    approach.update(end=xyz.tolist(),after=approach["before"],chargesAfter=approach["chargesBefore"],
                    productStructure=None,productAtoms=[],productLabel="Coordinated carbonyl",
                    action="Carbonyl oxygen donates a lone pair to magnesium. This polarises C=O and brings the reacting groups together.")
    approach["coordination"].append(dict(donor=o,metal=mg,forming=True))
    addition["start"]=approach["end"]
    return [dict(label=label,reagent=reagent,action=scene["action"],model=scene)
            for label,reagent,scene in (("Carbonyl coordination","Magnesium centre",approach),
                                        ("Carbon–carbon bond formation","Grignard reagent",addition))]


def water_transfer(model):
    mg=model["symbols"].index("Mg")
    neighbors=[b if a==mg else a for a,b,_ in model["before"] if mg in (a,b)]
    halogen=next(i for i in neighbors if model["symbols"][i] in ("Cl","Br","I"))
    acceptor=next(i for i in neighbors if i!=halogen)
    proton=next((b if a==acceptor else a) for a,b,_ in model["after"] if acceptor in (a,b)
                and model["symbols"][b if a==acceptor else a]=="H" and model["start"][b if a==acceptor else a] is None)
    origin=np.array(model["end"][acceptor])
    axis=unit(np.array(model["end"][proton])-origin)
    side=unit(np.cross(axis,np.eye(3)[np.argmin(abs(axis))]))
    water=origin+3.2*axis
    oxygen=len(model["symbols"])
    other=oxygen+1
    model["symbols"].extend(["O","H"])
    model["start"][proton]=(water-.96*axis).tolist()
    oh=.96*(.25*axis+.968*side)
    model["start"].extend([water.tolist(),(water+oh).tolist()])
    final=water+.6*axis
    model["end"].extend([final.tolist(),(final+oh).tolist()])
    metal=final+2*axis
    model["end"][mg]=metal.tolist()
    model["end"][halogen]=(metal+np.array(model["start"][halogen])-model["start"][mg]).tolist()
    model["before"].extend([[oxygen,proton,1],[oxygen,other,1]])
    model["after"].extend([[oxygen,other,1],[oxygen,mg,1],[mg,halogen,1]])
    model["reagentAtoms"].extend([oxygen,proton,other])
    model.setdefault("participants",[]).append(dict(label="Water · proton donor",structure="O",atoms=[oxygen,proton,other]))
    model["annotations"]=[dict(atom=proton,label="Transferred hydrogen",kind="reagent")]
    model["action"]="Follow the same hydrogen from water to the product. Its O–H bond to water breaks as the new bond forms. The remaining hydroxide is shown with magnesium halide; salt speciation in solution can vary."
