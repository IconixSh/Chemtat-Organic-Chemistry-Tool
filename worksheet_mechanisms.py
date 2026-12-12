"""Consecutive molecular graphs for the worksheet's additional mechanism examples."""
from rdkit import Chem
from rdkit.Chem import AllChem

alcohol_protonation=("Activate the alcohol","Acid protonates the hydroxyl oxygen, converting OH into a water leaving group.",
                     "[OH:1]>>[OH2+:1]",None)
def deprotonation(smarts):
    return ("Deprotonation","Solvent removes the oxonium proton, giving the neutral product.",smarts,None)
STAGES={
    "named-11a":[alcohol_protonation,("Elimination","The base removes a β-hydrogen as the C–O bond breaks and the π bond forms. Water departs in the same step.",
                    "[CH3:1][CH2:2][OH2+]>>[CH2:1]=[CH2:2]",None)],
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
        if stages:align(stages[-1]["model"],previous_order,model)
        stages.append(dict(label=label,action=action,model=model))
        previous_order=order
        current=product
    if target not in Chem.MolToSmiles(current).split("."):
        raise ValueError("Worksheet mechanism endpoint differs from the planned product.")
    return stages
