"""Consecutive molecular graphs for the worksheet's additional mechanism examples."""
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem

alcohol_protonation=("Activate the alcohol","Acid protonates the hydroxyl oxygen, converting OH into a water leaving group.",
                     "[OH:1]>>[OH2+:1]",None)
def deprotonation(smarts):
    return ("Deprotonation","Solvent removes the oxonium proton, giving the neutral product.",smarts,None)
STAGES={
    "named-18":[
        ("Benzyne formation","Under high heat and pressure, hydroxide removes a hydrogen next to the halogen. The halide leaves and a strained extra bond forms in the ring.",
         "[Br,Cl][c:1]:[cH:2]>>[cH0:1]#[cH0:2]",None),
        ("Hydroxide addition","Hydroxide attacks either end of benzyne. Both ends are equivalent here. Proton transfers through water give phenoxide in the basic solution. The model combines addition and proton exchange.",
         "[c:1]#[c:2].[OH-:3]>>[c:1](-[O-;H0:3]):[cH:2]","[OH-]"),
        ("Acidification","Phenoxide accepts a proton from hydronium to give phenol and water.",
         "[O-:1]>>[OH;+0:1]",None)],
    "named-11a":[alcohol_protonation,("Elimination","The base removes a β-hydrogen as the C–O bond breaks and the π bond forms. Water departs in the same step.",
                    "[C;X4;H2,H3:1][CH2:2][OH2+]>>[C:1]=[CH2:2]",None)],
    "named-11b":[alcohol_protonation,("Attack by ethanol","A second ethanol attacks the primary carbon and displaces water, producing protonated diethyl ether.",
                    "[CH2:1][OH2+].[OH:2][CH2:3]>>[CH2:1][OH+:2][CH2:3]","CCO"),deprotonation("[OH+:1]>>[O;H0;+0:1]")],
    "named-55":[("Ionization","Bromide departs with the bonding electron pair, leaving a tertiary carbocation.",
                 "[C:1]Br>>[C+:1]",None),
                ("Capture by water","Water donates a lone pair to the carbocation, giving an oxonium ion.",
                 "[C+:1].[OH2:2]>>[C;+0:1][OH2+:2]","O"),deprotonation("[OH2+:1]>>[OH;+0:1]")],
    "named-71":[("Ether protonation","HI protonates the ether oxygen. The C–O bonds are now susceptible to cleavage.",
                 "[O;X2:1]>>[OH+:1]",None),
                ("Methyl displacement","Iodide attacks the methyl carbon. The methyl–oxygen bond breaks, giving methyl iodide and phenol.",
                 "[CH3:1][OH+:2][c:3].[I-:4]>>([OH;+0:2][c:3].[CH3:1][I;+0:4])","[I-]")],
}


def aryl_proton_transfer(model,phase):
    """Map the solvent proton exchanges omitted by the organic product graph."""
    symbols,start,end=model["symbols"],model["start"],model["end"]
    before,after=model["before"],model["after"]
    departing=next((i for i,s in enumerate(symbols) if s=="H" and end[i] is None),None)
    incoming=next((i for i,s in enumerate(symbols) if s=="H" and start[i] is None),None)
    # Approach along the C-H or O-H direction. The water in the addition
    # phase donates one H and accepts a different H from the new OH group.
    h=departing if phase==0 else incoming
    points,bonds=(start,before) if phase==0 else (end,after)
    anchor=next(a if b==h else b for a,b,_ in bonds if h in (a,b))
    direction=np.array(points[h])-points[anchor]
    direction/=np.linalg.norm(direction)
    side=np.cross(direction,np.eye(3)[np.argmin(abs(direction))])
    side/=np.linalg.norm(side)
    origin=np.array(points[h])+direction*1.85
    oxygen=len(symbols)
    if phase!=1:
        model["chargesBefore"][oxygen]=1 if phase==2 else -1
    atoms=[oxygen]
    symbols.append("O")
    start.append(origin.tolist())
    end.append(origin.tolist())
    # The two remaining hydronium hydrogens point away from the donor axis.
    normal=np.cross(direction,side)
    offsets=[.92*side] if phase!=2 else [.49*side+sign*.78*normal for sign in (1,-1)]
    for offset in offsets:
        i=len(symbols)
        atoms.append(i)
        symbols.append("H")
        position=(origin+.28*direction+offset).tolist()
        start.append(position)
        end.append(position)
        before.append([oxygen,i,1])
        after.append([oxygen,i,1])
    if incoming is not None:
        start[incoming]=(origin-.96*direction).tolist()
        before.append([oxygen,incoming,1])
        atoms.append(incoming)
    if departing is not None:
        end[departing]=(origin-.96*direction).tolist()
        after.append([oxygen,departing,1])
    model["reagentAtoms"].extend(atoms)
    label,structure=[("Hydroxide","[OH-]"),("Water","O"),("Hydronium","[OH3+]")][phase]
    model["participants"].append(dict(label=label,structure=structure,atoms=atoms))
    if phase==1:
        model["participants"][1]["label"]="Hydroxide"


def worksheet_stages(key,start,target,schematic,align,mark_leaving):
    current=start
    stages=[]
    for label,action,smarts,donor in STAGES[key]:
        inputs=(current,Chem.MolFromSmiles(donor)) if donor else (current,)
        product=AllChem.ReactionFromSmarts(smarts).RunReactants(inputs)[0][0]
        Chem.SanitizeMol(product)
        order=[]
        model=schematic(inputs,product,order)
        mark_leaving(model,key)
        if key=="named-18":
            aryl_proton_transfer(model,len(stages))
        if stages:align(stages[-1]["model"],previous_order,model)
        stages.append(dict(label=label,action=action,model=model))
        if key=="named-18":
            stages[-1]["reagent"]=["NaOH · high temperature and pressure","Hydroxide in water","Acid workup · H₃O⁺"][len(stages)-1]
        previous_order=order
        current=product
    if target not in Chem.MolToSmiles(current).split("."):
        raise ValueError("Mechanism endpoint differs from the planned product.")
    return stages
