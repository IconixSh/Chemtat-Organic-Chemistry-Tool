import json
import sys
from rdkit import Chem
from rdkit.Chem.EnumerateStereoisomers import EnumerateStereoisomers, StereoEnumerationOptions
from route_planner import resolve
from web_predict import drawing
from isomer_models import spatial, tautomers
from constitutional_isomers import enumerate_isomers
from rdkit.Chem.rdMolDescriptors import CalcMolFormula


def describe(value):
    mol=resolve(value)
    if mol.GetStereoGroups():
        raise ValueError("Choose one absolute configuration instead of a mixture or relative stereo group.")
    info=Chem.FindPotentialStereo(mol)
    if any(str(s.type) not in ("Atom_Tetrahedral","Bond_Double") for s in info):
        raise ValueError("This comparison supports tetrahedral centres and alkene E/Z geometry.")
    unspecified=any(str(s.specified)!="Specified" for s in info)
    mirror=Chem.Mol(mol)
    for atom in mirror.GetAtoms():
        if atom.GetChiralTag() in (Chem.ChiralType.CHI_TETRAHEDRAL_CCW,Chem.ChiralType.CHI_TETRAHEDRAL_CW):
            atom.InvertChirality()
    canonical=Chem.MolToSmiles(mol)
    reflected=Chem.MolToSmiles(mirror)
    graph=Chem.Mol(mol)
    Chem.RemoveStereochemistry(graph)
    choices=[]
    if unspecified:
        opts=StereoEnumerationOptions(onlyUnassigned=True,maxIsomers=8,unique=True)
        choices=[Chem.MolToSmiles(m) for m in EnumerateStereoisomers(mol,options=opts)]
    centers=Chem.FindMolChiralCenters(mol,includeUnassigned=True,useLegacyImplementation=False)
    return dict(smiles=canonical,graph=Chem.MolToSmiles(graph),image=drawing(mol),choices=choices,
                mirror=None if unspecified else reflected, mirrorImage=None if unspecified else drawing(mirror),
                centers=[f"{mol.GetAtomWithIdx(i).GetSymbol()} {i+1}: {tag}" for i,tag in centers])


def compare(data):
    if data.get("mode")=="draw-isomers":
        structures=data.get("structures")
        if not isinstance(structures,list) or not 1<=len(structures)<=6:
            raise ValueError("Choose up to six isomer structures to draw.")
        images={}
        for smiles in structures:
            if not isinstance(smiles,str) or not 1<=len(smiles)<=1024:
                raise ValueError("Invalid isomer structure.")
            mol=Chem.MolFromSmiles(smiles)
            if mol is None or mol.GetNumHeavyAtoms()>80:
                raise ValueError("Invalid isomer structure.")
            images[smiles]=drawing(mol)
        return dict(images=images)
    if data.get("mode")=="constitutional":
        return enumerate_isomers(resolve(data["a"]), data.get("level","alevel"))
    if data.get("mode")=="tautomers":
        mol=resolve(data["a"])
        return dict(formula=CalcMolFormula(mol),forms=[dict(smiles=Chem.MolToSmiles(m),image=drawing(m)) for m in tautomers(mol)])
    a=describe(data["a"])
    b=describe(data["b"]) if data.get("b","").strip() else None
    if b and a["graph"]!=b["graph"]:
        reason="Different molecular graphs. Enantiomers must have identical connectivity and isotope composition."
    elif a["choices"] or (b and b["choices"]):
        reason="Configuration is unspecified. Select a stereoisomer below to test a definite pair."
    elif not b:
        reason=("A distinct mirror image exists. Inverting every tetrahedral centre preserves connectivity and alkene geometry."
                if a["smiles"]!=a["mirror"] else "The mirror image is superimposable. This structure has no distinct tetrahedral enantiomer.")
    elif a["smiles"]==b["smiles"]:
        reason="Identical stereoisomers. The two structures are superimposable."
        if a["centers"] and a["mirror"]==a["smiles"]:
            reason+=" Internal symmetry also makes this molecule superimposable on its mirror image."
    elif a["mirror"]==b["smiles"]:
        reason="Enantiomers. Reflecting A gives B. Moving or rotating one molecule leaves at least one substituent pointing in a different direction."
    else:
        reason="Diastereomers. The structures have the same connectivity and different configurations, but reflecting A does not give B."
        if {a["smiles"],b["smiles"]}=={"C/C=C/C","C/C=C\\C"}:
            reason+=" In cis-but-2-ene the methyl groups lie on the same side of the double bond. In trans-but-2-ene they lie on opposite sides. Superposition cannot change that geometry."
    result=dict(a=a,b=b,reason=reason)
    if not a["choices"] and not (b and b["choices"]):
        conformer=data.get("mode")=="conformer" and a["smiles"]=="CCCC" and b and b["smiles"]=="CCCC"
        if conformer:
            result["reason"]="Anti and gauche butane are conformers of the same stereoisomer. Rotation about the central C–C bond interconverts them."
        try:
            result["models"]=spatial(a,b,conformer)
        except (RuntimeError,ValueError) as exc:
            result["modelError"]=str(exc)
    return result


if __name__=="__main__":
    try:print(json.dumps(compare(json.load(sys.stdin))))
    except (KeyError,TypeError,ValueError) as exc:print(json.dumps({"error":str(exc)}))
