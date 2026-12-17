"""Bounded forward search of isomeric molecular graphs using named reagents."""
from collections import deque
from functools import lru_cache
import json
import re
from pathlib import Path
import sys

import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdDepictor
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
from molecule_builder import COMMON_NAMES
from chemistry import alkene_preferences, elimination_products, has_benzene_ring, library_donor
from web_predict import drawing, resolve_structure
from patent_reactions import exact as patent_example
from grignard_animation import add_ether, carbonyl_approach, water_transfer
from standalone_reactions import STANDALONE
from named_mechanisms import named_stages, transfer_path
from synthesis_mechanisms import mechanism
from substrate_scope import extensions, eligible
from worksheet_mechanisms import STAGES, worksheet_stages
from route_motion import attach_motion
from route_animation import added_reagent, describe_changes, leaving_groups
from textbook_animations import ACYL, ammonia_stages, carbonyl_stages, net_products

CATALOG = json.loads(Path(__file__).with_name("route_rules.json").read_text(encoding="utf-8"))
COMPONENTS=json.loads(Path(__file__).with_name("reagent_components.json").read_text(encoding="utf8"))
NAMED = json.loads(Path(__file__).with_name("named_reactions.json").read_text(encoding="utf-8"))
WORKSHEET_EXAMPLES={}
for entry in NAMED:
    if len(entry.get("ids",[]))==1:
        example=(entry["ids"][0],Chem.CanonSmiles(entry["start"]),Chem.CanonSmiles(entry["target"]))
        WORKSHEET_EXAMPLES.setdefault(example,[]).append(dict(name=entry["name"],explanation=entry["explanation"]))
    if "smarts" in entry:
        rule=dict(title=entry["name"], smarts=entry["smarts"], why=entry["explanation"],
                  substrate=Chem.CanonSmiles(entry["start"]))
        if "partner" in entry: rule["partner"]=entry["partner"]
        CATALOG.append(dict(id=entry["ids"][0],reagent=entry["reagent"],reagentFormula=entry["reagentFormula"],rules=[rule]))
# Introductory-course preference; every other modeled reagent remains searchable.
TEXTBOOK_GROUPS=set("""
acyl-water acyl-ammonia acyl-alcohol acyl-amine alkyl-ammonia alcohol-chlorination
amide-hydrolysis amide-reduction hydroxynitrile benzene-chlorination benzene-ethylation
phenol-nitration alkene-diol named-11a
activated-mno2 dichromate-alcohol dichromate-reflux oxidative-ozonolysis hydroxide iodide ethoxide ethanolic-base ethanolic-naoh acetate-alkylation carboxylate-alkylation
acid-hydration hydroboration-oxidation hbr hcl radical-hbr hydrogen nickel-hydrogenation
borohydride nitro-reduction acid-reduction aldehyde-oxidation acylation acid-chloride
esterification hydrolysis methyl-ester secondary-dehydration cyclohexanol-dehydration
grignard-formation formaldehyde-addition carbonyl-addition phenyl-addition phenyl-grignard ethyl-grignard
grignard-carboxylation phenyl-nitrile-addition nitrile-extension nitrile-hydrolysis
alcohol-bromination aldol-addition aldol-dehydration alkene-dibromination double-elimination
diazotization diazo-oh diazo-cl diazo-h diazo-cn arene-nitration benzene-bromination
arene-acylation sidechain-oxidation homocoupling amino-acid hofmann hvz haloform
""".split())

def priority(group_id):
    if group_id=="dmp": return 2
    return 0 if group_id in TEXTBOOK_GROUPS or group_id.startswith("library-donor-") else 1

RULES = [(group, rule, AllChem.ReactionFromSmarts(rule["smarts"]))
         for group in sorted(CATALOG,key=lambda g:priority(g["id"])) for rule in group["rules"]]
RULES.extend(extensions(CATALOG))

# Reuse the active ion's reaction and mechanism, retaining the submitted
# salt on the arrow and in saved methods without adding duplicate routes.
ION_VARIANTS={
    "KOH":("Aqueous potassium hydroxide","KOH (aq)",("hydroxide",)),
    "OH⁻":("Aqueous hydroxide","OH⁻ (aq)",("hydroxide",)),
    "KCN":("Potassium cyanide","KCN",("nitrile-extension","di-nitrile-extension")),
    "CN⁻":("Cyanide ion","CN⁻",("nitrile-extension","di-nitrile-extension")),
}
for ion,(label,formula_text,ids) in ION_VARIANTS.items():
    for group,rule,rxn in RULES:
        if group["id"] in ids:
            STANDALONE.append((dict(group,id=group["id"]+"-"+ion,reagent=label,
                                    reagentFormula=formula_text),rule,rxn))
REAGENT_STRUCTURES={}
REAGENT_NAMES={}
REAGENT_CONDITIONS={}
COMPONENT_ROLES={}
STRUCTURE_NAMES={}
COMPONENT_STRUCTURES={}
for name,smiles,aliases,roles,groups in json.loads(Path(__file__).with_name("library_entries.json").read_text(encoding="utf8")):
    for label in (name,*aliases):
        COMPONENT_ROLES[label.lower()]=roles
        if smiles: COMPONENT_STRUCTURES.setdefault(label.casefold(),smiles)
    if smiles and groups:
        canonical=Chem.CanonSmiles(smiles)
        STRUCTURE_NAMES.setdefault(canonical,[]).extend([name,*aliases])
        REAGENT_CONDITIONS.setdefault(canonical,set()).update(groups)
        for label in (name,*aliases):
            REAGENT_NAMES.setdefault(label.casefold(),set()).add(canonical)
    for group_id in groups:
        REAGENT_STRUCTURES.setdefault(group_id,(name,smiles))
PARTNER_COMPONENTS={Chem.CanonSmiles(COMPONENT_STRUCTURES[name.casefold()]):token
                    for token,(name,*_) in COMPONENTS.items() if name.casefold() in COMPONENT_STRUCTURES}
PARTNER_COMPONENTS.update({"[OH-]":"OH⁻","N":"NH₃","[Ni]":"Ni","[OH3+]":"H₃O⁺",
                           "Cl":"HCl","CC=O":"CH₃CHO","C=O":"HCHO"})
NAMES = {name: smi for smi, name in COMMON_NAMES.items()}
NAMES.update({"ethanoic acid":"CC(=O)O", "ethanal":"CC=O", "propanone":"CC(=O)C",
              "propan-2-one":"CC(=O)C", "propan-1-ol":"CCCO", "propan-2-ol":"CC(O)C",
              "propanal":"CCC=O", "propanoic acid":"CCC(=O)O", "propene":"CC=C",
              "ethene":"C=C", "ethyne":"C#C", "ethyl ethanoate":"CCOC(=O)C",
              "ethyl acetate":"CCOC(=O)C", "2-bromopropane":"CC(Br)C", "1-bromopropane":"CCCBr"})
NAMES.update({"bromobenzene":"Brc1ccccc1","chlorobenzene":"Clc1ccccc1","phenol":"Oc1ccccc1",
              "phenoxide":"[O-]c1ccccc1","benzyne":"c1ccccc#1","phenylboronic acid":"OB(O)c1ccccc1",
              "biphenyl":"c1ccc(-c2ccccc2)cc1"})
NAMES.update({"2-bromo-2,4-dimethylpentane":"CC(C)(Br)CC(C)C",
              "2,4-dimethylpent-2-ene":"CC(C)=CC(C)C",
              "2,4-dimethylpentan-3-ol":"CC(C)C(O)C(C)C"})
MAX_VISITED = 500
NAMES.update({"acetyl chloride":"CC(=O)Cl","ethanoyl chloride":"CC(=O)Cl","propanoyl chloride":"CCC(=O)Cl",
              "acetic anhydride":"CC(=O)OC(C)=O","ethanoic anhydride":"CC(=O)OC(C)=O",
              "ethylamine":"CCN","ethanamine":"CCN","methylamine":"CN","methanamine":"CN",
              "acetamide":"CC(N)=O","ethanamide":"CC(N)=O","n-methylethanamide":"CNC(C)=O",
              "aniline":"Nc1ccccc1","phenylamine":"Nc1ccccc1","n-phenylethanamide":"CC(=O)Nc1ccccc1",
              "2-hydroxypropanenitrile":"CC(O)C#N","2-hydroxy-2-methylpropanenitrile":"CC(C)(O)C#N",
              "ethane-1,2-diol":"OCCO","2-nitrophenol":"Oc1ccccc1[N+](=O)[O-]",
              "4-nitrophenol":"Oc1ccc([N+](=O)[O-])cc1"})
NAMES.update({"cyclohexanol":"OC1CCCCC1","cyclohexene":"C1=CCCCC1","adipic acid":"O=C(O)CCCCC(=O)O",
              "hexanedioic acid":"O=C(O)CCCCC(=O)O","hexane-1,6-dioic acid":"O=C(O)CCCCC(=O)O"})

DISPLAY = {Chem.CanonSmiles(smi):name for name,smi in NAMES.items()}
KNOWN_NAMES = {**DISPLAY, **COMMON_NAMES}


def known_route_names(result):
    """Reuse exact graph names without waiting for external naming services."""
    structures=set()
    for branch in ("steps","stages","outcomes","suggestedSteps"):
        for step in result.get(branch,[]):
            structures.update(step.get("inputSmiles",[]))
            structures.add(step.get("product"))
            for phase in step.get("stages") or [step]:
                model=phase.get("model") or phase.get("animation") or {}
                structures.add(model.get("productStructure"))
                structures.update(p.get("structure") for p in model.get("participants",[]))
    for route in result.get("alternatives",[]):
        structures.update(known_route_names({"steps":route}))
    return {s:KNOWN_NAMES[s] for s in structures if s in KNOWN_NAMES}

def planner_structure(value, *, local_only=False):
    if not isinstance(value,str) or not 1<=len(value.strip())<=160:
        raise ValueError("Enter a name or SMILES of up to 160 characters for each molecule.")
    value=value.strip()
    compact_name="".join(value.lower().split())
    return resolve_structure(NAMES.get(value.lower(),NAMES.get(compact_name,value)),local_only=local_only)


def resolve(value):
    mol=planner_structure(value)
    fragments=Chem.GetMolFrags(mol,asMols=True)
    if len(fragments)==2:
        organic=[f for f in fragments if f.HasSubstructMatch(Chem.MolFromSmarts("C(=O)[O-]"))]
        if len(organic)==1 and any(Chem.MolToSmiles(f) in ("[Na+]","[K+]") for f in fragments):
            return organic[0]
    if len(fragments)!=1:
        raise ValueError("Enter one connected molecule per field.")
    return mol


def layout(mol):
    copy=Chem.AddHs(Chem.Mol(mol))
    # Standard embedding expects a linear alkyne. Use a planar benzene
    # template for the schematic benzyne ring, keeping the atom indices.
    if copy.GetNumAtoms()==10 and Chem.MolToSmiles(Chem.RemoveHs(copy))=="c1ccccc#1":
        triple=next(b for b in copy.GetBonds() if b.GetBondType()==Chem.BondType.TRIPLE)
        triple.SetBondType(Chem.BondType.AROMATIC)
        triple.SetIsAromatic(True)
        Chem.SanitizeMol(copy)
        copy=Chem.AddHs(copy)
    params=AllChem.ETKDGv3()
    params.randomSeed=182
    if AllChem.EmbedMolecule(copy,params)<0:
        params.useRandomCoords=True
        if AllChem.EmbedMolecule(copy,params)<0:
            rdDepictor.Compute2DCoords(copy)
            return copy.GetConformer().GetPositions()[:mol.GetNumAtoms()].copy(),False
    if AllChem.MMFFHasAllMoleculeParams(copy):
        AllChem.MMFFOptimizeMolecule(copy)
    elif AllChem.UFFHasAllMoleculeParams(copy):
        AllChem.UFFOptimizeMolecule(copy)
    return copy.GetConformer().GetPositions()[:mol.GetNumAtoms()].copy(),True


def schematic(inputs, product, product_order=None):
    """Align the endpoint drawings by RDKit reaction atom correspondence."""
    start=[]; end=[]; symbols=[]; before=[]; after=[]; sources={}
    spatial=True
    inputs=[Chem.AddHs(m) for m in inputs]
    product=Chem.AddHs(product)
    for slot,mol in enumerate(inputs):
        xy,embedded=layout(mol)
        spatial &= embedded
        xy[:,0]+=max((p[0] for p in start),default=-2)+2-xy[:,0].min()
        offset=len(start)
        for i,atom in enumerate(mol.GetAtoms()):
            sources[slot,i]=offset+i
            start.append(xy[i]); end.append(None); symbols.append(atom.GetSymbol())
        before.extend([[offset+b.GetBeginAtomIdx(),offset+b.GetEndAtomIdx(),b.GetBondTypeAsDouble()]
                       for b in mol.GetBonds()])
    xy,embedded=layout(product)
    spatial &= embedded
    ids={}
    for atom in product.GetAtoms():
        if atom.HasProp("react_atom_idx"):
            ids[atom.GetIdx()]=sources[atom.GetIntProp("react_idx"),atom.GetIntProp("react_atom_idx")]
    # Rigidly align the retained scaffold to minimize distracting rotation.
    if ids:
        pairs=list(ids.items())
        original=np.array([start[j] for _,j in pairs]); target=xy[[i for i,_ in pairs]]
        u,_,vt=np.linalg.svd((target-target.mean(0)).T @ (original-original.mean(0)))
        if np.linalg.det(u@vt)<0: u[:,-1]*=-1
        xy=(xy-target.mean(0))@(u@vt)+original.mean(0)
    # Keep hydrogens on retained atoms paired with the nearest endpoint.
    for atom in product.GetAtoms():
        if not atom.HasProp("react_atom_idx"): continue
        slot=atom.GetIntProp("react_idx")
        original_atom=inputs[slot].GetAtomWithIdx(atom.GetIntProp("react_atom_idx"))
        available=[sources[slot,h.GetIdx()] for h in original_atom.GetNeighbors() if h.GetAtomicNum()==1]
        for h in atom.GetNeighbors():
            if h.GetAtomicNum()!=1 or not available: continue
            j=min(available,key=lambda k:np.linalg.norm(start[k]-xy[h.GetIdx()]))
            ids[h.GetIdx()]=j
            available.remove(j)
    for i,atom in enumerate(product.GetAtoms()):
        if i not in ids:
            ids[i]=len(start);start.append(None);end.append(None);symbols.append(atom.GetSymbol())
        end[ids[i]]=xy[i]
    for b in product.GetBonds():
        after.append([ids[b.GetBeginAtomIdx()],ids[b.GetEndAtomIdx()],b.GetBondTypeAsDouble()])
    if product_order is not None:
        product_order.extend(ids[i] for i in range(product.GetNumAtoms()))
    def points(values): return [None if p is None else p.round(3).tolist() for p in values]
    return dict(participants=[dict(structure=Chem.MolToSmiles(Chem.RemoveHs(m)),atoms=[sources[slot,i] for i in range(m.GetNumAtoms())]) for slot,m in enumerate(inputs)],
                chargesBefore={sources[slot,a.GetIdx()]:a.GetFormalCharge() for slot,m in enumerate(inputs)
                               for a in m.GetAtoms() if a.GetFormalCharge()},
                chargesAfter={ids[a.GetIdx()]:a.GetFormalCharge() for a in product.GetAtoms() if a.GetFormalCharge()},
                productAtoms=list(ids.values()),productStructure=Chem.MolToSmiles(Chem.RemoveHs(product)),
                spatial=bool(spatial),symbols=symbols,start=points(start),end=points(end),before=before,after=after,
                reagentAtoms=[idx for (slot,_),idx in sources.items() if slot>0])


def ozone_stages(substrate,goal):
    ozone=Chem.MolFromSmiles("[O-][O+]=O")
    addition=AllChem.ReactionFromSmarts("[CH;R:1]=@[CH;R:2].[O-:3][O+:4]=[O:5]>>[CH:1]1[CH:2][O;+0:3][O;+0:4][O:5]1")
    inputs=(substrate,ozone)
    intermediate=addition.RunReactants(inputs)[0][0]
    Chem.SanitizeMol(intermediate)
    peroxide=Chem.MolFromSmiles("OO")
    workup=AllChem.ReactionFromSmarts("[CH:1]1[CH:2][O:3]O[O:5]1.[OH:6][OH:7]>>([C;H0:1](=[O:5])[OH:6].[C;H0:2](=[O:3])[OH:7])")
    final_inputs=(intermediate,peroxide)
    product=workup.RunReactants(final_inputs)[0][0]
    Chem.SanitizeMol(product)
    if Chem.MolToSmiles(product)!=goal:
        raise ValueError("Ozonolysis animation and predicted product disagree.")
    order=[]
    first=schematic(inputs,intermediate,order)
    second=schematic(final_inputs,product)
    first["productLabel"]=second["participants"][0]["label"]="Primary ozonide"
    align_intermediate(first,order,second)
    return [
        dict(label="Ozone addition",reagent="Ozone (O₃)",model=first,
             action="The terminal oxygen atoms of ozone bond to the two alkene carbons, forming the transient primary ozonide."),
        dict(label="Ring cleavage and oxidative workup",reagent="Hydrogen peroxide (H₂O₂)",
             model=second,
             action="The ozonide rearranges and fragments. Aqueous peroxide oxidizes the aldehyde-level ends to acids. This stage summarizes the net changes; the oxygen mapping is illustrative.")
    ]


def align_intermediate(first,order,second):
    # Both scenes contain the same intermediate. Keep its orientation on the timeline.
    old=np.array(second["start"][:len(order)])
    new=np.array([first["end"][i] for i in order])
    u,_,vt=np.linalg.svd((old-old.mean(0)).T@(new-new.mean(0)))
    if np.linalg.det(u@vt)<0: u[:,-1]*=-1
    for phase in ("start","end"):
        second[phase]=[None if p is None else ((p-old.mean(0))@(u@vt)+new.mean(0)).round(3).tolist() for p in second[phase]]


def reflux_stages(substrate, goal):
    oxidise=AllChem.ReactionFromSmarts("[CH2:1][OH:2]>>[C:1]=[O:2]")
    aldehyde=oxidise.RunReactants((substrate,))[0][0]
    Chem.SanitizeMol(aldehyde)
    water=Chem.MolFromSmiles("O")
    hydrate=AllChem.ReactionFromSmarts("[CH:1]=[O:2].[OH2:3]>>[C:1]([O:2])[OH:3]")
    diol=hydrate.RunReactants((aldehyde,water))[0][0]
    Chem.SanitizeMol(diol)
    stages=chromate_stages(substrate,Chem.MolToSmiles(aldehyde))
    stages.append(dict(label="Aldehyde hydration",reagent="Water under acidic conditions",
                       action="Reflux keeps the aldehyde in solution. Water adds across C=O to form two OH groups on the same carbon. Proton transfers are simplified.",
                       model=schematic((aldehyde,water),diol)))
    return stages+chromate_stages(diol,goal)


def chromate_stages(substrate,goal,jones=False):
    acid=Chem.MolFromSmiles("O[Cr](=O)(=O)O")
    esterify=AllChem.ReactionFromSmarts("[C:1][OH:2].O[Cr:3](=[O:4])(=[O:5])[OH:6]>>[C:1][O:2][Cr:3](=[O:4])(=[O:5])[OH:6]")
    ester=esterify.RunReactants((substrate,acid))[0][0]
    Chem.SanitizeMol(ester)
    cleave=AllChem.ReactionFromSmarts("[C;H1,H2:1][O:2][Cr](=O)(=O)O>>[C:1]=[O:2]")
    product=cleave.RunReactants((ester,))[0][0]
    Chem.SanitizeMol(product)
    if Chem.MolToSmiles(product)!=goal:
        return []
    order=[]
    first=schematic((substrate,acid),ester,order)
    leaving_groups(first,"chromate-ester")
    acid_atoms=first["participants"][1]["atoms"]
    chromium=next(i for i in acid_atoms if first["symbols"][i]=="Cr")
    alcohol_oxygen=next(i for a,b,_ in first["after"] for i,other in ((a,b),(b,a))
                        if other==chromium and i not in acid_atoms and first["symbols"][i]=="O")
    water=next(note for note in first["annotations"] if note["label"]=="Water after protonation · leaving group")
    first["textTargets"].extend([
        dict(terms=["Chromic acid in aqueous acid","Chromic acid","H₂CrO₄","Potassium dichromate","K₂Cr₂O₇","dichromate"],
             atoms=acid_atoms,endpoint="start",
             caption="Chromic acid · the reacting Cr(VI) species from acidified potassium dichromate"),
        dict(terms=["chromium(VI)"],atoms=[chromium]),
        dict(terms=["alcohol oxygen"],atoms=[alcohol_oxygen]),
        dict(terms=["water","water loss"],atoms=water["atoms"],endpoint="end",caption=water["label"]),
        dict(terms=["chromate ester"],atoms=first["productAtoms"],endpoint="end")
    ])
    second=schematic((ester,),product)
    first["productLabel"]=second["participants"][0]["label"]="Chromate ester"
    leaving_groups(second,"chromate-cleavage")
    # Track the carbon-bound H into solvent water during carbonyl formation.
    h,carbon=next((i,j) for a,b,_ in second["before"] for i,j in ((a,b),(b,a))
                  if second["symbols"][i]=="H" and second["end"][i] is None and second["symbols"][j]=="C")
    hpos=np.array(second["start"][h])
    axis=hpos-second["start"][carbon]
    axis/=np.linalg.norm(axis)
    elements,xyz,_,bonds=reagent_geometry("O")
    # Point both O–H bonds away from the incoming proton.
    bisector=xyz[1:].mean(axis=0)-xyz[0]
    normal=bisector/np.linalg.norm(bisector)-axis
    local=xyz-xyz[0]
    if np.linalg.norm(normal)>.001:
        normal/=np.linalg.norm(normal)
        local-=2*np.outer(local@normal,normal)
    offset=len(second["symbols"])
    second["symbols"].extend(elements)
    for phase,distance in (("start",2.8),("end",1.8)):
        second[phase].extend((local+hpos+axis*distance).round(3).tolist())
    second["end"][h]=(hpos+axis*.83).round(3).tolist()
    for phase in ("before","after"):
        second[phase].extend([a+offset,b+offset,n] for a,b,n in bonds)
    second["after"].append([offset,h,1])
    second["reagentAtoms"].extend(range(offset,offset+len(elements)))
    water_atoms=list(range(offset,offset+len(elements)))
    second["participants"].append(dict(label="Water as base",structure="O",atoms=water_atoms))
    second["annotations"].append(dict(atom=offset,label="Water base",atoms=water_atoms,kind="reagent"))
    chromium=next(i for i,symbol in enumerate(second["symbols"]) if symbol=="Cr")
    second["textTargets"]=[
        dict(terms=["Potassium dichromate","K₂Cr₂O₇","chromium(VI)"],atoms=[chromium],
             caption="Chromium from the oxidant, incorporated in the chromate ester"),
        dict(terms=["hydrogen on the alcohol carbon"],atoms=[h])]
    align_intermediate(first,order,second)
    if jones:
        first["textTargets"][0].update(terms=["Chromic acid in aqueous acetone","Chromic acid","H₂CrO₄"],
                                       caption="Chromic acid in aqueous acetone")
        second["textTargets"][0].update(terms=["Chromic acid","H₂CrO₄","chromium(VI)"])
    return [dict(label="Chromate ester formation",reagent="Chromic acid in aqueous acetone" if jones else "Chromic acid in aqueous acid",model=first,
                 action="The alcohol oxygen bonds to chromium(VI). Proton exchange and water loss form the chromate ester."),
            dict(label="Carbonyl formation",reagent="Water as base",model=second,
                 action="Water accepts the hydrogen on the alcohol carbon. The C=O bond forms as the O–Cr bond breaks and the chromium-containing group leaves. Later chromium speciation is unresolved.")]


@lru_cache(maxsize=100)
def reagent_geometry(smiles):
    mol=Chem.AddHs(Chem.MolFromSmiles(smiles))
    xyz,embedded=layout(mol)
    return ([atom.GetSymbol() for atom in mol.GetAtoms()],xyz,embedded,
            [[b.GetBeginAtomIdx(),b.GetEndAtomIdx(),b.GetBondTypeAsDouble()] for b in mol.GetBonds()])


def context_molecule(model,name,smiles,catalyst=False):
    symbols,xyz,embedded,bonds=reagent_geometry(smiles)
    xyz=xyz.copy()
    xyz[:,0]+=min(p[0] for p in model["start"]+model["end"] if p)-3-xyz[:,0].max()
    offset=len(model["symbols"])
    model["symbols"].extend(symbols)
    for atom in Chem.MolFromSmiles(smiles).GetAtoms():
        if atom.GetFormalCharge():
            for phase in ("chargesBefore","chargesAfter"):
                model.setdefault(phase,{})[offset+atom.GetIdx()]=atom.GetFormalCharge()
    for phase in ("start","end"): model[phase].extend(xyz.round(3).tolist())
    for phase in ("before","after"): model[phase].extend([[a+offset,b+offset,n] for a,b,n in bonds])
    model.setdefault("participants",[]).append(dict(label=name,structure=smiles,atoms=list(range(offset,offset+len(symbols)))))
    if not catalyst:
        model["reagentAtoms"].extend(range(offset,offset+len(symbols)))
    model.update(contextReagent=name,spatial=model["spatial"] and embedded)


def show_reagent(model,group):
    """Display an untracked library participant alongside a net transformation."""
    if model["reagentAtoms"]:return
    if group["id"] in REAGENT_STRUCTURES:
        context_molecule(model,*REAGENT_STRUCTURES[group["id"]])
        return
    for part in condition_roles(group["reagent"],group.get("reagentFormula","")):
        token=part["formula"]
        smiles=ALTERNATIVE_STRUCTURES.get(token) or COMPONENT_STRUCTURES.get(part["name"].casefold())
        if smiles and "*" not in smiles:
            context_molecule(model,part["name"],smiles)
            return


def alcohol_oxidation_stages(substrate,goal,group):
    """Map the alcohol oxygen through an ester, showing the reacting oxidant core."""
    key=group["id"]
    iodine=key=="dmp"
    label="Alkoxyperiodinane" if iodine else "Chromate ester"
    if iodine:
        donor=REAGENT_STRUCTURES[key][1]
        pattern="[I:3]-[O;X2]-[C](=O)[CH3]>>[C:1][O:2][I:3]"
        action="The alcohol oxygen replaces an acetate ligand on iodine. Proton transfer gives an alkoxyperiodinane."
    elif key=="named-22":
        donor="[O-][Cr](=O)(=O)Cl"
        pattern="[O-][Cr:3]>>[C:1][O:2][Cr:3]"
        action="The alcohol oxygen binds chromium in PCC. The chlorochromate ester is shown after proton transfers. Pyridinium and small byproducts are omitted."
    elif key=="named-68":
        donor="[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-]"
        pattern="[O-][Cr:3]>>[C:1][O:2][Cr:3]"
        action="The alcohol oxygen binds a chromium center of PDC. This schematic ester shows the reacting dichromate unit without pyridinium ions or proton transfers."
    else:
        donor="O=[Cr](=O)=O"
        pattern="[Cr:3]=[O:4]>>[C:1][O:2][Cr:3][OH:4]"
        action=("The chromium trioxide–pyridine complex oxidizes the alcohol in dichloromethane. " if key=="named-20"
                else "Pyridine acts as a basic solvent and coordinates chromium trioxide. ")
        action+="The alcohol oxygen binds the chromium center. Only the reactive CrO₃ unit is shown."
    inputs=(substrate,Chem.MolFromSmiles(donor))
    activate=AllChem.ReactionFromSmarts("[C;X4;H1,H2,H3:1][OH:2]."+pattern)
    cleave=AllChem.ReactionFromSmarts("[C;X4;H1,H2,H3:1][O:2]"+("[I]" if iodine else "[Cr]")+">>[C:1]=[O:2]")
    for (ester,) in activate.RunReactants(inputs,maxProducts=48):
        Chem.SanitizeMol(ester)
        for (product,) in cleave.RunReactants((ester,)):
            Chem.SanitizeMol(product)
            if Chem.MolToSmiles(product)!=goal:continue
            order=[]
            first=schematic(inputs,ester,order)
            second=schematic((ester,),product)
            align_intermediate(first,order,second)
            first["productLabel"]=second["participants"][0]["label"]=label
            first["participants"][1]["terms"]=[group["reagent"],group["reagentFormula"]]
            leaving_groups(first,"oxidant-activation")
            leaving_groups(second,"iodine-cleavage" if iodine else "chromate-cleavage")
            element="I" if iodine else "Cr"
            second["reagentAtoms"]=[i for i,s in enumerate(second["symbols"]) if s==element]
            return [dict(label=label+" formation",model=first,reagent=group["reagent"],action=action),
                    dict(label="Carbonyl formation",model=second,reagent=group["reagent"],
                         action=f"A base removes the hydrogen on the alcohol carbon. The C=O bond forms as the O–{element} bond breaks. The departing fragment is schematic.")]
    return []


def possible(mol, partner, enabled, extra=None):
    heteroatoms=[a.GetAtomicNum() for a in mol.GetAtoms() if a.GetAtomicNum()!=6]
    smiles=Chem.MolToSmiles(mol)
    for group,rule,rxn in (extra or [])+RULES:
        if group["id"] not in enabled: continue
        if group.get("saturatedAlkanol") and (heteroatoms!=[8] or any(b.GetBondType()!=Chem.BondType.SINGLE for b in mol.GetBonds())): continue
        if rule.get("maxHeavyAtoms") and mol.GetNumHeavyAtoms()>rule["maxHeavyAtoms"]: continue
        if group.get("singleHandle") and len(heteroatoms)!=1: continue
        if rule.get("elements") and sorted(heteroatoms)!=sorted(rule["elements"]): continue
        if group.get("organomagnesium") and sorted(heteroatoms) not in ([12,17],[12,35]): continue
        if group.get("monoalkene") or group["id"]=="hydroboration-oxidation":
            if any(a.GetAtomicNum()!=6 or a.GetFormalCharge() or a.GetNumRadicalElectrons() for a in mol.GetAtoms()):
                continue
            if [b.GetBondType() for b in mol.GetBonds() if b.GetBondType()!=Chem.BondType.SINGLE]!=[Chem.BondType.DOUBLE]:
                continue
        if rule.get("substrate") and smiles!=rule["substrate"]: continue
        if "scope" in rule and not eligible(rule,smiles): continue
        if rule.get("symmetric"):
            double=next(b for b in mol.GetBonds() if b.GetBondType()==Chem.BondType.DOUBLE)
            ranks=Chem.CanonicalRankAtoms(mol,breakTies=False)
            if ranks[double.GetBeginAtomIdx()]!=ranks[double.GetEndAtomIdx()]: continue
        if group["id"].startswith("library-donor-"):
            combinations=[(mol,group["donor"])]
        elif rxn.GetNumReactantTemplates()==2:
            other=mol if rule.get("homocoupling") else partner
            if rule.get("partner"): other=Chem.MolFromSmiles(rule["partner"])
            if other is None: continue
            combinations=[(mol,other)] if rule.get("partner") or rule.get("homocoupling") else [(mol,other),(other,mol)]
        else:
            combinations=[(mol,)]
        for inputs in combinations:
            if not all(m.HasSubstructMatch(rxn.GetReactantTemplate(i)) for i,m in enumerate(inputs)): continue
            for products in rxn.RunReactants(inputs,maxProducts=96):
                product=products[0]
                if product.GetNumHeavyAtoms()>80: continue
                try:
                    Chem.SanitizeMol(product)
                    Chem.AssignStereochemistry(product,cleanIt=True,force=True)
                except ValueError:
                    continue
                yield Chem.MolToSmiles(product),group,rule,inputs,product


def formula(mol):
    raw=CalcMolFormula(mol)
    parts=re.fullmatch(r"(.+?)([+-])(\d*)",raw)
    body,charge=(parts[1],(parts[3]+parts[2]).translate(str.maketrans("0123456789+-","⁰¹²³⁴⁵⁶⁷⁸⁹⁺⁻"))) if parts else (raw,"")
    return body.translate(str.maketrans("0123456789","₀₁₂₃₄₅₆₇₈₉"))+charge


def label_participants(scene,roles=()):
    scene["participants"]=[p for p in scene.get("participants",[]) if
                           any(scene["start"][i] or scene["end"][i] for i in p["atoms"])]
    for participant in scene.get("participants",[]):
        structure=participant.get("structure")
        if not structure:
            continue
        mol=Chem.MolFromSmiles(structure)
        canonical=Chem.MolToSmiles(mol)
        terms=[*participant.get("terms",[]),formula(mol),*STRUCTURE_NAMES.get(canonical,[])]
        terms.extend(name for name,smiles in NAMES.items() if smiles==canonical)
        normalized={term.casefold() for term in terms}
        for role in roles:
            names=re.split(r"\s*[/()]\s*",role["name"])
            if any(n.casefold() in normalized for n in names if n):
                terms.extend([role["name"],role["formula"]])
            # Salts can be represented by their reactive ion alone. Identify it
            # by molecular graph and describe the omitted counterion explicitly.
            for salt in REAGENT_NAMES.get(role["name"].casefold(),()):
                if mol.GetNumHeavyAtoms() and Chem.GetFormalCharge(mol)<0 and "." in salt and canonical in salt.split("."):
                    scene.setdefault("textTargets",[]).append(dict(
                        terms=[role["name"],role["formula"]],atoms=participant["atoms"],
                        caption=role["name"]+" · reactive ion shown in this stage"))
        participant["terms"]=list(dict.fromkeys(terms))


def known_method(recipe, saved):
    """Compare the actual ordered products and reagents, not just the target."""
    if isinstance(saved,list):
        for prior in saved[:50]:
            if isinstance(prior,list) and len(prior)<=12 and any(
                    prior[i:i+len(recipe)]==recipe for i in range(len(prior)-len(recipe)+1)):
                return True
    partners={step["partner"] for step in recipe if step["partner"]}
    if len(partners)>1 or len(recipe)>6:
        return False
    partner=Chem.MolFromSmiles(next(iter(partners))) if partners else None
    signatures=ranked_routes(recipe[0]["start"],recipe[-1]["end"],partner,
                             {g["id"] for g in CATALOG},[],len(recipe),signatures_only=True)
    return tuple((step["end"],step["reagent"]) for step in recipe) in signatures


def check_method(data):
    """Grade the submitted operations before looking for a separate continuation."""
    groups = data.get("groups")
    partners = data.get("partners", [])
    if (not isinstance(groups, list) or not 1 <= len(groups) <= 12 or
            any(not isinstance(g, list) or len(g)>12 or
                any(not isinstance(c,str) or len(c)>160 for c in g) for g in groups)):
        raise ValueError("Enter one to twelve steps with up to twelve reagents each.")
    if (not isinstance(partners,list) or len(partners)>len(groups) or
            any(not isinstance(p,str) or len(p)>160 for p in partners)):
        raise ValueError("Check the reaction partners.")
    goal = Chem.MolToSmiles(resolve(data.get("target")))
    history = []
    result = grouped_forward(data, groups, history)
    if result.get("branchStep") is not None:
        result["verdict"] = "choose"
    elif not result["outcomes"]:
        result["verdict"] = "unsupported"
        result["message"] = result["message"].replace(" Other chemistry may be possible.", "") + " This does not rule out chemistry outside the model."
    else:
        matches = result["outcomes"][0]["product"] == goal
        result["verdict"] = "match" if matches else "different"
        if matches:
            # Persist only graph identities and actual modeled conditions, never
            # user-entered names, outcome indices, computed images or verdicts.
            recipe = [dict(start=s["reactant"],end=s["product"],group=s["conditionId"],
                                     partner=s.get("methodPartner"),reagent=s["reagent"])
                                for s in result["stages"]+result["outcomes"]]
            result["knownMethod"]=known_method(recipe,data.get("savedMethods"))
            if not result["knownMethod"]:
                result["recipe"]=recipe
        result["message"] = ("Correct. Your method reaches the target." if matches else
                             "Your method did not reach the target. Check the final product and any specified stereochemistry.")
    if result["verdict"] in ("different","unsupported") and not any(p==goal for p,_ in history):
        index=min(len(history),len(groups)-1)
        correction=missing_conditions(data,groups,index,goal)
        if correction:
            result["correction"]=correction
            result["message"]=correction["title"]+" "+correction["why"]
            return result
    if history and result["verdict"] in ("different","unsupported"):
        for i,(product,_) in enumerate(history):
            if product==goal:
                result.update(keepSteps=i+1,suggestedSteps=[])
                return result
        depth=data.get("depth",6)
        if type(depth) is not int or not 1<=depth<=6:
            raise ValueError("Choose a maximum of one to six steps.")
        # Prefer the longest usable prefix. Never suggest undoing an earlier step.
        original=(result["stages"] or result["outcomes"])[0]["reactant"]
        budget=MAX_VISITED
        for keep in range(min(len(history),depth-1),0,-1):
            prefix=[(original,None),*history[:keep]]
            if len(set(s for s,_ in prefix))!=len(prefix):
                continue
            start=prefix[-1][0]
            request=dict(data,mode="routes",depth=depth-keep)
            continuation=search_route(request,goal,start,prefix=prefix,budget=budget)
            if continuation["steps"]:
                result.update(keepSteps=keep,suggestedSteps=continuation["steps"])
                break
            budget-=continuation["visited"]
            if budget<=0:
                break
        if "keepSteps" not in result:
            result["hint"]="No continuation found within the selected step and reagent limits. Try a different intermediate or review the planned routes."
    return result


def plan(data):
    if data.get("mode")=="method-inputs":
        start=Chem.MolToSmiles(resolve(data.get("reactant")))
        goal=Chem.MolToSmiles(resolve(data.get("target")))
        if start==goal:
            raise ValueError("The starting material already matches the target.")
        return dict(start=start,goal=goal)
    if data.get("mode")=="check-method":
        return check_method(data)
    if data.get("mode")=="forward":
        if "groups" in data:
            return grouped_forward(data,data["groups"])
        return apply_conditions(data) if "conditions" in data else forward_products(data)
    if data.get("mode")=="worksheet-scheme":
        row=next((r for r in NAMED if r["name"]==data.get("topic")),None)
        if row is None: raise ValueError("Choose a named reaction.")
        if "start" not in row:
            reference={"83":"O=C(Cl)Cl","86":"Clc1ccc(C(c2ccc(Cl)cc2)C(Cl)(Cl)Cl)cc1"}.get(row["number"])
            if not reference:return dict(steps=[])
            compound=Chem.MolFromSmiles(reference)
            return dict(compound=formula(compound),image=drawing(compound))
        result=plan(dict(reactant=row["start"],target=row["target"],reagents=row["ids"],depth=len(row["ids"])))
        # A named example follows its specified reagents throughout playback.
        for step in result["steps"]:
            step.pop("alternatives",None)
        return dict(steps=result["steps"])
    target=resolve(data.get("target"))
    goal=Chem.MolToSmiles(target)
    start=Chem.MolToSmiles(resolve(data.get("reactant")))
    if data.get("mode")=="alternative":
        return search_route(data,goal,start)
    unrestricted=data.get("reagents") is None and not (data.get("libraryReagents") or data.get("libraryReagent"))
    record=patent_example(start,goal) if unrestricted and start!=goal else None
    if record and data.get("partner") and Chem.MolToSmiles(resolve(data["partner"])) not in record["inputs"]:
        record=None
    # A directly reported conversion competes with one modeled operation.
    search_data=dict(data,depth=1) if record and type(data.get("depth",6)) is int and 1<=data.get("depth",6)<=6 else data
    if data.get("mode")=="routes":
        result=search_route(data,goal,start)
        if record and (not result["steps"] or len(result["steps"])>1):
            reported=plan(dict(data,mode="single"))
            if reported["steps"]:
                return dict(reported, alternatives=([result["steps"]] if result["steps"] else [])+[r for i,r in enumerate(result.get("alternatives",[])) if i<2 or r[0].get("savedMethod")])
        return result
    result=search_route(search_data,goal,start,allow_dmp_fallback=record is None)
    if start==goal or result["steps"] or data.get("reagents") is not None or data.get("libraryReagents") or data.get("libraryReagent"):
        return result
    if not record: return result
    inputs=[Chem.MolFromSmiles(s) for s in record["inputs"]]
    step=dict(title="Conversion extracted from a patent",evidence="Patent record",reactant=start,product=goal,
              inputFormulas=[formula(m) for m in inputs],productFormula=formula(target),
              reagentFormula=" / ".join(formula(m) if m else s for s in record["agents"] if s
                                        for m in [Chem.MolFromSmiles(s)]) or "Reagent unspecified",
              name=data["target"],inputSmiles=record["inputs"],structures=[drawing(m) for m in inputs],
              image=drawing(target),publication=record["url"],reagent=", ".join(record["agents"]) or "Agents unspecified",
              rationale="The source lists these reactants and the target together. Check the source for conditions, selectivity and experimental context.")
    if sum(m.GetNumHeavyAtoms() for m in inputs)<=80:
        from rdkit.Chem import rdFMCS
        # Highlight only a shared scaffold of the specified starting material.
        # Patent rows in this dataset lack validated atom correspondences.
        slot=record["inputs"].index(start)
        shared=rdFMCS.FindMCS([inputs[slot],target],timeout=1,ringMatchesRingOnly=True,completeRingsOnly=True)
        if shared.numAtoms and not shared.canceled:
            query=Chem.MolFromSmarts(shared.smartsString)
            pairs=zip(inputs[slot].GetSubstructMatch(query),target.GetSubstructMatch(query))
            for i,j in pairs:
                atom=target.GetAtomWithIdx(j)
                atom.SetIntProp("react_atom_idx",i)
                atom.SetIntProp("react_idx",slot)
            step["animation"]=schematic(inputs,target)
            label_participants(step["animation"])
            step["animation"]["reagentAtoms"]=[]
            step["rationale"]+=" The animation aligns an inferred common scaffold. Other atoms are shown only in their recorded endpoints."
    return dict(steps=[step],visited=result["visited"])


def search_route(data,goal,start=None,allow_dmp_fallback=True,*,prefix=(),budget=MAX_VISITED):
    if start is None: start=Chem.MolToSmiles(resolve(data.get("reactant")))
    partner=resolve(data["partner"]) if data.get("partner") else None
    enabled=data.get("reagents",[g["id"] for g in CATALOG]); depth=data.get("depth",6)
    selected=data.get("libraryReagents",[]) or ([data["libraryReagent"]] if data.get("libraryReagent") else [])
    if not isinstance(enabled,list) or (not enabled and not selected) or any(not isinstance(x,str) or x not in {g["id"] for g in CATALOG} for x in enabled):
        raise ValueError("Select at least one reagent from the menu.")
    extra=[]
    for i,selected in enumerate(selected):
        donor,idx=library_donor(selected["smiles"])
        atom=donor.GetAtomWithIdx(idx)
        for other in donor.GetAtoms():
            if other.GetIdx()!=idx: other.SetBoolProp("_protected",True)
        charge=atom.GetFormalCharge()+1
        rxn=AllChem.ReactionFromSmarts(f"[C;X4;H2,H3:1][Cl,Br,I].[#{atom.GetAtomicNum()}:2]>>[C:1][*;+{charge}:2]")
        key=f"library-donor-{i}"
        extra.append(({"id":key,"reagent":selected["name"],"donor":donor,"reagentFormula":formula(donor)},
                      {"title":"Direct substitution at a primary or methyl halide","mechanism":"SN2","donor":selected["smiles"],
                       "why":"The selected donor forms a bond at the carbon bearing the leaving group."},rxn))
        enabled=[*enabled,key]
    if type(depth) is not int or not 1<=depth<=6: raise ValueError("Choose a maximum of one to six steps.")
    if start==goal: return dict(steps=[],message="The starting material already matches the target.",visited=1)
    allowed=set(enabled)
    if data.get("mode")=="alternative":
        # Regenerate just the chosen edge. Never substitute a different intermediate.
        for key,group,rule,inputs,product in possible(Chem.MolFromSmiles(start),partner,allowed,extra):
            if key!=goal or group["id"]!=data.get("groupId") or rule.get("reagent",group["reagent"])!=data.get("choice"):
                continue
            step=modeled_step(start,key,group,rule,inputs,product,DISPLAY.get(key,key))
            step["alternatives"]=alternative_reagents(step,partner,allowed,extra)
            step["selectionReason"]="You chose this reagent for the same starting material and product."
            return dict(steps=[step],visited=1)
        raise ValueError("That reagent cannot reproduce this step with the current reaction partners.")
    if data.get("mode")=="routes":
        saved = data.get("savedMethods", [])
        unrestricted = "reagents" not in data and not extra
        return ranked_routes(start,goal,partner,allowed,extra,depth,prefix,budget,saved,unrestricted)
    for tier in sorted({priority(i) for i in allowed}):
        if tier==2 and not allow_dmp_fallback: break
        pool={i for i in allowed if priority(i)<=tier}
        result=breadth_first_route(start,goal,data,partner,pool,extra,depth)
        if result["steps"]:
            for step in result["steps"]:
                step["alternatives"]=alternative_reagents(step,partner,allowed,extra)
                if len(allowed)==1:
                    step["selectionReason"]="This was the only enabled reagent condition."
                elif tier==0:
                    step["selectionReason"]="This step belongs to a shortest route found using the enabled introductory reagents and selected donors."
                else:
                    step["selectionReason"]="The planner found this route after widening the reagent choices within your step limit."
            return result
    return result


def alternative_reagents(step,partner,allowed,extra):
    alternatives={}
    for product,group,rule,inputs,_ in possible(Chem.MolFromSmiles(step["reactant"]),partner,allowed,extra):
        name=rule.get("reagent",group["reagent"])
        if product==step["product"] and name!=step["reagent"] and name not in alternatives:
            partner_reagent=group["id"] in ("carboxylate-alkylation","acyl-alcohol","acyl-amine") or group["id"].startswith("library-donor-")
            if partner_reagent:
                parts=[dict(name=name,formula=formula(inputs[1]),image=drawing(inputs[1]),role="Nucleophile")]
            else:
                parts=alternative_components(name,group)
            alternatives[name]=dict(groupId=group["id"],reagent=name,rationale=rule.get("why") or group.get("why") or rule["title"],
                                    components=parts)
    return list(alternatives.values())


# Structures of individual components missing from the searchable library.
# Keep generic conditions (heat, light, unspecified catalysts) as text.
ALTERNATIVE_STRUCTURES={
    "Zn":"[Zn]","ROOR":"*OO*",
    "CrO₃·2C₅H₅N":"O=[Cr](=O)(=O)(<-n1ccccc1)<-n1ccccc1",
    "CrO₃":"O=[Cr](=O)=O","C₅H₅N":"n1ccccc1","CH₂Cl₂":"ClCCl",
    "[C₅H₅NH][CrO₃Cl]":"[nH+]1ccccc1.[O-][Cr](=O)(=O)Cl",
    "(C₅H₅NH)₂Cr₂O₇":"[nH+]1ccccc1.[nH+]1ccccc1.[O-][Cr](=O)(=O)O[Cr](=O)(=O)[O-]",
    "CrO₂Cl₂":"Cl[Cr](=O)(=O)Cl","H₂CrO₄":"O[Cr](=O)(=O)O",
    "(C₂H₅)₂O":"CCOCC","CH₃CHO":"CC=O","H₂O":"O","H₃O⁺":"[OH3+]","H⁺":"[H+]",
    "THF":"C1CCOC1","Ni":"[Ni]","NO₂⁻":"[O-]N=O","FeBr₃":"Br[Fe](Br)Br",
    "OH⁻":"[OH-]","OH⁻ (aq)":"[OH-]","NaOH (aq)":"[Na+].[OH-]","AlCl₃":"Cl[Al](Cl)Cl",
    "CN⁻":"[C-]#N","HCN":"C#N","HCHO":"C=O","NH₃":"N","CO₃²⁻":"O=C([O-])[O-]",
    "(CH₃)₂CHCl":"CC(Cl)C","HgSO₄":"[Hg+2].[O-]S(=O)(=O)[O-]","CaO":"[Ca+2].[O-2]",
    "CH₃COO⁻":"CC(=O)[O-]","Cu²⁺":"[Cu+2]","C₄H₄O₆²⁻":"[O-]C(=O)C(O)C(O)C(=O)[O-]",
    "C₆H₅SO₂Cl":"O=S(=O)(Cl)c1ccccc1","C₆H₅OH":"Oc1ccccc1","SnCl₂":"Cl[Sn]Cl",
    "ZnCl₂":"Cl[Zn]Cl","[(CH₃)₂CHCH₂]₂AlH":"CC(C)C[AlH]CC(C)C",
    "C₈H₄KNO₂":"[K+].O=C1[N-]C(=O)c2ccccc21","[Ag(NH₃)₂]⁺":"N->[Ag+]<-N",
    "NH₂OH":"NO","C₆H₃(NO₂)₂NHNH₂":"NNc1ccc([N+](=O)[O-])cc1[N+](=O)[O-]",
    "HI":"I","NH₂NHCONH₂":"NNC(=O)N","SbF₃":"F[Sb](F)F","(CH₃)₂Cd":"C[Cd]C"
}
ALTERNATIVE_ROLES={
    "ROOR":"Radical initiator. Stars indicate variable groups.",
    "CrO₃·2C₅H₅N":"Chromium(VI) oxidant","CrO₃":"Oxidizing agent",
    "[C₅H₅NH][CrO₃Cl]":"Pyridinium chlorochromate (PCC), oxidizing agent",
    "(C₅H₅NH)₂Cr₂O₇":"Pyridinium dichromate (PDC), oxidizing agent",
    "CH₂Cl₂":"Solvent","C₅H₅N":"Basic solvent and ligand",
    "C₁₃H₁₃IO₈":"Oxidizing agent","Pd–C":"Hydrogenation catalyst on a carbon support",
}


@lru_cache(maxsize=256)
def component_drawing(smiles):
    mol=Chem.MolFromSmiles(smiles)
    return drawing(mol) if mol is not None else None


def alternative_components(name,group):
    parts=condition_roles(name,group["reagentFormula"])
    for part in parts:
        token=part["formula"]
        smiles=ALTERNATIVE_STRUCTURES.get(token) or COMPONENT_STRUCTURES.get(part["name"].casefold())
        if not smiles and len(parts)==1 and group["id"] in REAGENT_STRUCTURES:
            part["name"],smiles=REAGENT_STRUCTURES[group["id"]]
        if smiles: part["image"]=component_drawing(smiles)
        if token=="Cu" and "heated copper" in name.lower():
            part["role"]="Dehydrogenation catalyst"
        elif token in ALTERNATIVE_ROLES:
            part["role"]=ALTERNATIVE_ROLES[token]
        elif part["role"] in ("See the transformation described above.","reaction reagent"):
            part["role"]=""
    return parts


def condition_roles(condition,formula_text):
    roles={"H₂":"Supplies hydrogen across the unsaturated bond.",
           "H₂O₂":"Oxidant in the indicated workup.",
           "CH₃CHO":"Carbonyl electrophile; its carbonyl carbon accepts the new carbon–carbon bond." if "magnesium" in condition.lower() else "Carbonyl reaction partner.",
           "O₃":"Adds to the alkene before oxidative cleavage.",
           "H₂SO₄":("In water, dilute sulfuric acid supplies hydronium (H₃O⁺), which catalyses addition of water across the double bond."
                    if formula_text=="H₂O / H₂SO₄" else "Provides acidic conditions for the indicated transformation."),
           "H⁺":"Provides the acidic medium for proton transfer.",
           "Mg":"Inserts into the carbon–halogen bond to form the organomagnesium intermediate.",
           "H₂O":"Proton donor during aqueous workup." if "workup" in condition.lower() else "Aqueous reaction component.",
           "(C₂H₅)₂O":"Coordinating solvent" if "magnesium" in condition.lower() else "Solvent",
           "THF":"Coordinating solvent","Ni":"Catalyst surface activates hydrogen for addition to the substrate.","Pd–C":"Palladium on carbon activates hydrogen for surface hydrogenation.",
           "FeBr₃":"Lewis acid that polarizes bromine for aromatic substitution.","AlCl₃":"Lewis acid","H₃O⁺":"Acidic medium",
           "Δ":"Heating","hν":"Photochemical initiation","(CH₃)₂CO":"Solvent"}
    entries=[]
    for token in re.split(r"\s*(?:→|/|,)\s*",formula_text.replace("BH₃·THF","BH₃ / THF")):
        name=COMPONENTS.get(token,[token])[0]
        role=roles.get(token) or ", ".join(COMPONENT_ROLES.get(name.lower(),[]))
        entries.append(dict(name=name,formula=token,role=role or "See the transformation described above."))
    return entries


def prepare_scene(scene,roles):
    table=Chem.GetPeriodicTable()
    scene["elements"]={s:dict(name=table.GetElementName(table.GetAtomicNumber(s)),
                              valences=[v for v in table.GetValenceList(s) if v>=0])
                       for s in set(scene["symbols"])}
    describe_changes(scene)
    label_participants(scene,roles)


def synthesis_stages(step,inputs):
    """Only reuse fixed scenes for the exact molecules in the example."""
    condition=step["conditionId"]
    pair=step["reactant"],step["product"]
    if condition=="formaldehyde-addition":
        # Follow magnesium, ether ligands and the workup proton across both stages.
        current=step["reactant"]
        phases=[]
        for token,label in (("HCHO","Carbonyl addition"),("H₂O","Proton transfer")):
            outcomes=forward_products(dict(reactant=current,condition="component:"+token))["outcomes"]
            if len(outcomes)!=1:
                return None
            part=outcomes[0]
            model=part["animation"]
            phases.extend(part.get("stages") or [dict(label=label,reagent=part["reagent"],action=model["action"],model=model)])
            current=part["product"]
        return phases if current==step["product"] else None
    phases=None
    if step["worksheetTopics"] or (condition=="diazo-h" and pair==("N#[N+]c1ccccc1","c1ccccc1")):
        phases=named_stages(condition,layout)
    if phases and phases[-1]["model"]["productStructure"]==step["product"]:
        return phases
    if condition in ("methanal-stage","ethanal-stage","phenyl-stage","methyl-stage","ethyl-stage"):
        return carbonyl_approach(step["animation"])
    try:
        phases=mechanism(condition,inputs,step["product"],layout)
    except (ValueError,RuntimeError):
        # A layout or sanitisation failure for an intermediate must not
        # invalidate the planner's independently generated product.
        step["animation"]["action"]="Net bond changes only. The intermediate structures could not be verified."
        return None
    if condition=="grignard-formation" and phases:
        scene=phases[-1]["model"]
        add_ether(scene,reagent_geometry,True)
        scene["coproducts"].extend(scene["participants"][-2:])
        scene["path"]=transfer_path(np.array(scene["start"]),np.array(scene["end"]),scene["before"],scene["after"])
    return phases


def modeled_step(previous,key,group,rule,inputs,product,name):
    step=dict(conditionId=group["id"],title=rule["title"],reagent=rule.get("reagent",group["reagent"]),reactant=previous,product=key,
                      reagentFormula=formula(inputs[1]) if group["id"] in ("carboxylate-alkylation","acyl-alcohol","acyl-amine") else group["reagentFormula"],
                      inputFormulas=[formula(m) for m in inputs],productFormula=formula(product),
                      preference=["Introductory textbook choice","Specialized condition","Last-resort oxidant"][priority(group["id"])],
                      publication=rule.get("publication"),
                      rationale=rule.get("why",group.get("why")),reference=group.get("reference"),
                      name=name,
                      inputSmiles=[Chem.MolToSmiles(m) for m in inputs],
                      structures=[drawing(m) for m in inputs],image=drawing(product),
                      hasBenzene=any(has_benzene_ring(m) for m in (*inputs, product)),
                      animation=schematic(inputs,product),mechanism=rule.get("mechanism"),
                      donor=rule.get("donor"),solvent=rule.get("solvent"))
    if group["id"] in ACYL or group["id"]=="hydroxynitrile":
        step["stages"]=carbonyl_stages(group["id"],inputs,product,schematic,align_intermediate)
    elif group["id"]=="alkyl-ammonia":
        step["stages"]=ammonia_stages(inputs,product,schematic,align_intermediate)
    elif group["id"] in STAGES and not ("scope" in rule and group["id"] in ("named-11b","named-71")):
        step["stages"]=worksheet_stages(group["id"],inputs[0],key,schematic,align_intermediate,leaving_groups)
    elif group["id"]=="oxidative-ozonolysis":
        step["stages"]=ozone_stages(inputs[0],key)
    elif group["id"]=="dichromate-aldehyde":
        water=Chem.MolFromSmiles("O")
        hydrate=AllChem.ReactionFromSmarts("[CH:1]=[O:2].[OH2:3]>>[C:1]([O:2])[OH:3]")
        diol=hydrate.RunReactants((inputs[0],water))[0][0]
        Chem.SanitizeMol(diol)
        step["stages"]=[dict(label="Aldehyde hydration",reagent="Water",
                             action="Water adds across C=O, giving two hydroxyl groups on one carbon.",
                             model=schematic((inputs[0],water),diol))]+chromate_stages(diol,key)
    elif group["id"]=="dichromate-reflux" or (group["id"]=="named-27" and inputs[0].HasSubstructMatch(Chem.MolFromSmarts("[CH2][OH]"))):
        step["stages"]=reflux_stages(inputs[0],key)
    elif group["id"] in ("dichromate-alcohol","named-27"):
        step["stages"]=chromate_stages(inputs[0],key,group["id"]=="named-27")
    elif group["id"] in ("named-20","named-21","named-22","named-68","dmp"):
        step["stages"]=alcohol_oxidation_stages(inputs[0],key,group)
    else:
        scene=step["animation"]
        leaving_groups(scene,group["id"])
        net_products(scene,group["id"],reagent_geometry)
        if group["id"]=="water-stage":
            water_transfer(scene)
        elif group["id"]=="grignard-formation" or (group["id"].endswith("-stage") and "Mg" in scene["symbols"]):
            add_ether(scene,reagent_geometry,group["id"]=="grignard-formation")
        stages=added_reagent(scene,group["id"],reagent_geometry)
        if stages:
            step["stages"]=stages
        elif group["id"] in ("hydrogen","nickel-hydrogenation","named-67"):
            metal={"hydrogen":"Pd","nickel-hydrogenation":"Ni","named-67":"Cu"}[group["id"]]
            context_molecule(scene,metal+" surface site","["+metal+"]",catalyst=True)
            if metal=="Cu":
                lost=[i for i,s in enumerate(scene["symbols"]) if s=="H" and scene["end"][i] is None]
                if len(lost)==2:
                    site=np.array(scene["start"][-1])
                    for i,dx in zip(lost,(-.37,.37)):
                        scene["end"][i]=(site+[dx,1.9,0]).tolist()
                    scene["after"].append([*lost,1])
                scene["action"]="Heated copper promotes dehydrogenation. The alcohol loses one H from oxygen and one from carbon as C=O forms. The two hydrogens leave as H₂. One Cu atom represents the surface."
            else:
                scene["action"]=f"One {metal} atom represents the catalytic surface. "+scene.get("action",step["rationale"])
        else:
            show_reagent(scene,group)
            if scene.get("contextReagent") and not scene.get("action"):
                scene["action"]=step["rationale"]+" The animation shows the net bond changes. The reagent is shown separately because its individual transfers are not mapped."
    if group["id"]=="carboxylate-alkylation":
        step.update(mechanism="SN2",mechanismSubstrate=Chem.MolToSmiles(inputs[0]),
                         donor=Chem.MolToSmiles(inputs[1]),solvent="DMSO")
    if group["id"]=="phenyl-grignard":
        start=previous
        step["stages"]=[]
        for component in ("Mg","CH₃CHO","H₂O"):
            part,=forward_products(dict(reactant=start,condition="component:"+component))["outcomes"]
            step["stages"].append(dict(label=part["title"],reagent=part["reagent"],action=part["animation"]["action"],model=part["animation"]))
            start=part["product"]
    attach_motion(step,group["id"])
    step["worksheetTopics"]=WORKSHEET_EXAMPLES.get((group["id"],previous,key),[])
    phases=synthesis_stages(step,inputs)
    if phases:
        step["stages"]=phases
    step["reagentRoles"]=condition_roles(step["reagent"],step["reagentFormula"])
    for scene in [s["model"] for s in step.get("stages",[])] or [step["animation"]]:
        prepare_scene(scene,step["reagentRoles"])
    if group["id"] in {"ethanolic-base","ethanolic-naoh"}:
        alkenes=elimination_products(previous)
        ranks=alkene_preferences(inputs[0],alkenes)
        step["competingProducts"]=[dict(smiles=s,image=drawing(Chem.MolFromSmiles(s)),**rank)
                                         for s,rank in ranks.items()]
    return step


def simultaneous_sets():
    # Only single-operation records with fully identified components can describe a mixture.
    sets={}
    for group in CATALOG:
        formula=group.get("reagentFormula","")
        if not formula or "→" in formula:
            continue
        parts=set(re.split(r"\s*(?:/|,)\s*",formula))
        if parts and parts.issubset(COMPONENTS):
            sets[group["id"]]=parts
    return sets


def grouped_forward(data,groups,history=None,*,probe=False):
    if not isinstance(groups,list) or not groups or any(not isinstance(group,list) for group in groups):
        raise ValueError("Provide an ordered list of reagent groups.")
    stages=[]
    start=data["reactant"]
    retained=None
    if data.get("mode")=="check-method":
        source=resolve(start)
        retained=list(range(source.GetNumAtoms()))
        start=Chem.MolToSmiles(source)
    for index,conditions in enumerate(groups):
        partners=data.get("partners",[]) if data.get("mode")=="check-method" else []
        partner=partners[index] if index<len(partners) else (data.get("partner","") if index==0 else "")
        if not conditions and not partner:
            if history:
                return dict(stages=stages,outcomes=[],message=f"Step {index+1} has no reagent yet.")
            raise ValueError(f"Choose a reagent for step {index+1}.")
        try:
            result=apply_conditions(dict(reactant=start,partner=partner,conditions=conditions,
                                         application="together",retained=retained,_probe=probe))
        except ValueError as exc:
            raise ValueError(f"Step {index+1}: {exc}") from exc
        outcomes=result["outcomes"]
        picks=data.get("picks",{})
        if not isinstance(picks,dict):
            raise ValueError("Choose an outcome from the modeled products.")
        choice=picks.get(str(index))
        if choice is not None:
            if type(choice) is not int or not 0<=choice<len(outcomes):
                raise ValueError("The selected outcome is unavailable.")
            outcomes=[outcomes[choice]]
        if len(outcomes)!=1:
            message=(f"Step {index+1} has several modeled outcomes. Choose a product to continue."
                     if outcomes else f"Step {index+1}: {result['message']}")
            return dict(stages=stages,outcomes=outcomes,message=message,branchStep=index if outcomes else None)
        retained=outcomes[0].pop("_retained",None)
        if history is not None:
            history.append((outcomes[0]["product"],retained))
        stages.extend(outcomes)
        start=outcomes[0]["product"]
    return dict(stages=stages[:-1],outcomes=stages[-1:],message="Final product after the selected sequence." if len(groups)>1 else None)


def reagent_roles(selected):
    """Resolve a complete operation before testing substrate-specific SMARTS.

    Keep aliases local to the reaction family. In particular, water alone
    cannot supply acid, and ethanol changes the role of an alkali.
    """
    roles=set()
    partner=None
    if len(selected)==1:
        roles.update(COMPONENTS[next(iter(selected))][1:])
    else:
        roles.update(key for key,parts in simultaneous_sets().items() if parts==selected)

    alkali=selected & {"KOH","NaOH","OH⁻"}
    if len(alkali)==1:
        rest=selected-alkali
        if rest in (set(),{"H₂O"},{"H₂O","Δ"},{"H₂O","reflux"}):
            roles.update(("hydroxide","saponification","carboxylate"))
        if rest=={"H₂O"}:
            roles.update(("aldol-addition","aldol-acetone"))
        if rest in ({"C₂H₅OH"},{"C₂H₅OH","Δ"},{"C₂H₅OH","reflux"}):
            roles.add("ethanolic-base" if "KOH" in selected else "ethanolic-naoh")
        if rest=={"KMnO₄","H₂O"}:
            roles.add("alkene-diol")
        if rest=={"I₂"}:
            roles.add("haloform")

    acid=selected & {"H⁺","H₃O⁺","H₂SO₄","HCl"}
    if len(acid)==1:
        rest=selected-acid
        if "H₂O" in rest or "H₃O⁺" in acid:
            aqueous=rest-{"H₂O"}
            if aqueous in (set(),{"Δ"},{"reflux"}):
                roles.update(("acidify","nitrile-hydrolysis","aryl-nitrile-hydrolysis","cyanoacid-hydrolysis"))
                if "HCl" not in acid:
                    roles.add("acid-hydration")
                if aqueous:
                    roles.update(("amide-hydrolysis","acid-ester-hydrolysis"))
        if "HCl" not in acid and rest in ({"K₂Cr₂O₇"},{"K₂Cr₂O₇","reflux"}):
            roles.update(("dichromate-reflux" if "reflux" in rest else "dichromate-alcohol",
                          "dichromate-aldehyde"))
        if acid=={"H₂SO₄"} and not rest:
            roles.add("esterification")

    for formula,smiles in (("CH₃OH","CO"),("C₂H₅OH","CCO")):
        if selected=={formula}:
            roles.add("acyl-alcohol")
            partner=smiles
        elif selected in ({formula,"H⁺"},{formula,"H₂SO₄"}):
            roles={"esterification"}
            partner=smiles
    for ion,(_,_,ids) in ION_VARIANTS.items():
        if ion in selected:
            for key in roles.intersection(ids):
                roles.remove(key)
                roles.add(key+"-"+ion)
    return roles,partner


def condition_parts(conditions,sets):
    selected=set()
    for condition in conditions:
        if condition.startswith("component:") and condition[10:] in COMPONENTS:
            selected.add(condition[10:])
        elif condition in sets:
            selected.update(sets[condition])
        else:
            return None
    return selected


def missing_conditions(data,groups,index,goal):
    """Try additions only. Never silently replace a reagent or accept a proposed fix."""
    sets=simultaneous_sets()
    selected=condition_parts(groups[index],sets)
    if selected is None:
        return
    partners=data.get("partners",[])
    partner=partners[index] if index<len(partners) else (data.get("partner","") if not index else "")
    if partner:
        keys=REAGENT_NAMES.get(partner.strip().casefold(),{partner.strip()})
        if len(keys)==1:
            token=PARTNER_COMPONENTS.get(next(iter(keys)))
            if token:
                selected.add(token)
    if not selected:
        return

    # Include equivalent ways of entering the same aqueous conditions.
    mixtures=[*sets.values(),{"H₃O⁺","Δ"},{"H₂SO₄","H₂O","Δ"},{"HCl","H₂O","Δ"},
              {"H₂O","H⁺"},{"H₂SO₄","K₂Cr₂O₇"},{"H₂SO₄","K₂Cr₂O₇","reflux"},
              {"H₃O⁺","K₂Cr₂O₇","reflux"},{"C₂H₅OH","H⁺"},{"C₂H₅OH","H₂SO₄"},
              {"CH₃OH","H₂SO₄"},{"KOH","H₂O"},{"NaOH","H₂O"}]
    candidates={}
    for parts in mixtures:
        if selected < parts:
            missing=tuple(sorted(parts-selected))
            if len(missing)<=2 and len(groups[index])+len(missing)<=12:
                candidates[missing]=parts
    for missing in sorted(candidates,key=len):
        additions=["component:"+token for token in missing]
        trial=groups.copy()
        trial[index]=groups[index]+additions
        try:
            checked=grouped_forward(data,trial,probe=True)
        except ValueError:
            continue
        if len(checked["outcomes"])!=1 or checked["outcomes"][0]["product"]!=goal:
            continue
        step=(checked["stages"]+checked["outcomes"])[index]
        why=condition_reason(missing,candidates[missing],step)
        labels=[COMPONENTS[t][0]+(" ("+t+")" if t!="reflux" else "") for t in missing]
        return dict(index=index,additions=additions,title=f"Step {index+1} · Try adding "+" and ".join(labels)+".",why=why)


def condition_reason(missing,parts,step):
    reasons={
        "Ni":"Nickel splits hydrogen molecules on its surface so hydrogen can add across the double bond.",
        "Pd–C":"Palladium activates hydrogen on its surface so it can add across the multiple bond.",
        "H₂":"The metal is a catalyst. Hydrogen supplies the atoms that add across the multiple bond.",
        "FeBr₃":"Iron(III) bromide polarises Br₂ so the aromatic ring can attack the bromine.",
        "FeCl₃":"Iron(III) chloride polarises Cl₂ so the aromatic ring can attack the chlorine.",
        "AlCl₃":"Aluminium chloride helps create the electron-poor species that the aromatic ring attacks.",
        "Δ":"Heating gives more molecules enough energy to react at a useful rate.",
        "reflux":"Reflux condenses the volatile aldehyde and returns it to the flask so excess oxidant can convert it to the acid.",
        "hν":"Light splits the halogen molecules into radicals that start the chain reaction.",
        "C₂H₅OH":"In ethanol, hydroxide favours removal of a neighbouring hydrogen to form an alkene. In water, substitution can compete.",
        "K₂Cr₂O₇":"Dichromate is the oxidising agent. Acid alone cannot carry out this oxidation.",
    }
    if "K₂Cr₂O₇" in parts:
        reasons["H⁺"]=reasons["H₂SO₄"]="Dichromate needs an acidic solution to act as a strong oxidising agent."
    if step["conditionId"]=="acid-hydration":
        reasons["H₃O⁺"]=reasons["H₂SO₄"]=reasons["H⁺"]="Dilute acid supplies H⁺ to start addition across the double bond. Water then attacks to form the alcohol."
        reasons["H₂O"]="Water attacks the intermediate to form the alcohol. Sulfuric acid alone does not specify aqueous hydration."
    if step["conditionId"]=="esterification":
        reasons["H⁺"]=reasons["H₂SO₄"]="Acid protonates the carbonyl oxygen, making the carbonyl carbon easier for the alcohol to attack."
    if step["conditionId"] in {"nitrile-hydrolysis","aryl-nitrile-hydrolysis","cyanoacid-hydrolysis"}:
        reasons["H₃O⁺"]=reasons["H⁺"]=reasons["H₂SO₄"]="Acid protonates the nitrile nitrogen so water can attack the carbon more easily. Heat the mixture under reflux to complete hydrolysis to the acid."
    if step["conditionId"] in {"amide-hydrolysis","acid-ester-hydrolysis","nitrile-hydrolysis"}:
        reasons["H₂O"]="Water supplies the hydroxyl group that replaces the leaving group during hydrolysis."
    explanation=step.get("rationale") or step["title"]+"."
    lines=[reasons.get(t,explanation) for t in missing]
    if "Δ" in missing:
        lines.append(explanation)
    return " ".join(dict.fromkeys(lines))


def apply_conditions(data):
    conditions=data["conditions"]
    if not isinstance(conditions,list) or any(not isinstance(c,str) for c in conditions):
        raise ValueError("Select reagents from the search results.")
    if len(conditions)<=1:
        return forward_products(dict(data,condition=next(iter(conditions),"")))
    if data.get("application")=="sequence":
        return grouped_forward(data,[[condition] for condition in conditions])
    if data.get("application")!="together":
        raise ValueError("Choose together or in sequence.")
    sets=simultaneous_sets()
    selected=condition_parts(conditions,sets)
    if selected is None:
        return dict(outcomes=[],message="This selection has no modeled simultaneous condition. For separate operations, choose the sequence option.")
    return forward_products(data,selected)


def forward_products(data,selected=None):
    substrate=resolve(data.get("reactant"))
    start=Chem.MolToSmiles(substrate)
    supplied=data.get("partner","").strip()
    known=REAGENT_NAMES.get(supplied.casefold(),set())
    if len(known)>1:
        raise ValueError("This reagent name matches several structures. Choose a specific compound from the library.")
    partner=Chem.MolFromSmiles(next(iter(known))) if known else None
    if supplied and partner is None:
        parser=Chem.SmilesParserParams()
        parser.parseName=False
        parsed=Chem.MolFromSmiles(supplied,parser)
        partner=parsed if parsed and Chem.MolToSmiles(parsed) in REAGENT_CONDITIONS else resolve(supplied)
    partner_key=Chem.MolToSmiles(partner) if partner else None
    matched_conditions=REAGENT_CONDITIONS.get(partner_key,set())
    condition=data.get("condition")
    allowed={group["id"] for group in CATALOG}
    if isinstance(condition,str) and condition.startswith("component:"):
        token=condition.removeprefix("component:")
        if token not in COMPONENTS:
            raise ValueError("Choose an individual reagent from the search results.")
        selected={token}
    # A library molecule used as the second input must not silently bring
    # along every other ingredient in its associated catalog conditions.
    token=PARTNER_COMPONENTS.get(partner_key)
    if token:
        if selected:
            # Either field may supply the solvent or a second component.
            # Otherwise preserve true partners for two-reactant templates.
            if reagent_roles(selected | {token})[0]:
                selected=selected | {token}
                partner=partner_key=None
        elif not condition and token=="CH₃COCl":
            allowed={"acyl-alcohol","acyl-amine"}
        elif not condition:
            selected={token}
            partner=partner_key=None
    if selected:
        allowed,implicit=reagent_roles(selected)
        if implicit:
            if partner_key and partner_key!=implicit:
                return dict(outcomes=[],message="The supplied partner differs from the selected alcohol.")
            partner_key=implicit
            partner=Chem.MolFromSmiles(implicit)
            matched_conditions=set()
    elif condition:
        if not isinstance(condition,str) or condition not in allowed:
            raise ValueError("Choose a modeled reagent condition.")
        allowed={condition}
        if condition in ("dichromate-reflux","dichromate-alcohol"):
            allowed.add("dichromate-aldehyde")
        if condition=="hydroxide":
            allowed.update(reagent_roles({"NaOH"})[0])
    elif partner is None:
        raise ValueError("Choose a reagent or enter a second molecule.")
    # A secondary alcohol stops at a ketone even under reflux. Use the
    # existing single oxidation animation, never the primary aldehyde stage.
    if "dichromate-reflux" in allowed and substrate.HasSubstructMatch(Chem.MolFromSmarts("[CH;X4][OH]")):
        allowed.add("dichromate-alcohol")
    outcomes=[]
    seen=set()
    for key,group,rule,inputs,product in possible(substrate,partner,allowed,STANDALONE):
        if partner is not None and (selected or group["id"] not in matched_conditions) and (len(inputs)!=2 or
                Chem.MolToSmiles(inputs[1] if inputs[0] is substrate else inputs[0])!=partner_key):
            continue
        pair=key if selected else (key,rule.get("reagent",group["reagent"]))
        if key==start or pair in seen:
            continue
        retained=data.get("retained")
        if retained is not None:
            survivors=[i for i,j in substrate_map(product,inputs,substrate).items() if j in retained]
            if not survivors:
                continue
        seen.add(pair)
        if data.get("_probe"):
            # Trial routes only need chemistry, not drawings or 3D trajectories.
            step=dict(product=key,conditionId=group["id"],title=rule["title"],rationale=rule.get("why",group.get("why")))
        else:
            step=modeled_step(start,key,group,rule,inputs,product,DISPLAY.get(key,key))
        if retained is not None:
            step["_retained"]=survivors
            step["methodPartner"]=partner_key
        step["selectionReason"]="The inputs match this single-step transformation under the indicated conditions."
        outcomes.append(step)
        if len(outcomes)==12:
            return dict(outcomes=outcomes,message="Showing the first 12 modeled outcomes. Select a specific condition to narrow the results.")
    if selected and not outcomes:
        names=" + ".join(COMPONENTS[token][0] for token in sorted(selected))
        return dict(outcomes=[],message=f"No modeled transformation matches {names} with these inputs.")
    return dict(outcomes=outcomes,message=None if outcomes else "No modeled reaction matches these inputs. Other chemistry may be possible.")


def substrate_map(product, inputs, current):
    # Follow RDKit reaction indices through canonical SMILES reordering.
    mapping={}
    for i,j in enumerate(json.loads(product.GetProp("_smilesAtomOutputOrder"))):
        atom=product.GetAtomWithIdx(j)
        if atom.HasProp("react_idx") and inputs[atom.GetIntProp("react_idx")] is current:
            mapping[i]=atom.GetIntProp("react_atom_idx")
    return mapping


def replay_methods(saved, start, goal, partner, enabled, depth, retained, excluded, unrestricted):
    """Replay matching sections through current rules. Browser data is only a hint."""
    if not isinstance(saved, list):
        return
    requested = Chem.MolToSmiles(partner) if partner is not None else None
    allowed = enabled | ({g["id"] for g,_,_ in STANDALONE} if unrestricted else set())
    attempts = 0
    for recipe in saved[:50]:
        if not isinstance(recipe,list) or not 1<=len(recipe)<=12 or not all(isinstance(s,dict) for s in recipe):
            continue
        for i,first in enumerate(recipe):
            if first.get("start")!=start:
                continue
            section = recipe[i:i+depth]
            if not any(s.get("end")==goal for s in section):
                continue
            attempts += 1
            if attempts>6:
                return
            key, atoms, path = start, retained, []
            seen = set(excluded) | {start}
            for step in section:
                group_id, dest, other = step.get("group"),step.get("end"),step.get("partner")
                if (step.get("start")!=key or not isinstance(group_id,str) or group_id not in allowed
                        or not isinstance(dest,str) or dest in seen):
                    break
                partner_mol = None
                if other is not None:
                    if not isinstance(other,str) or len(other)>512 or (requested and requested!=other):
                        break
                    partner_mol = Chem.MolFromSmiles(other)
                    if not partner_mol or partner_mol.GetNumAtoms()>80 or len(Chem.GetMolFrags(partner_mol))!=1:
                        break
                current = Chem.MolFromSmiles(key)
                for product_key,group,rule,inputs,product in possible(current,partner_mol,{group_id},STANDALONE):
                    if product_key!=dest or rule.get("reagent",group["reagent"])!=step.get("reagent"):
                        continue
                    mapping=substrate_map(product,inputs,current)
                    survivors={a for a,b in mapping.items() if b in atoms}
                    if survivors:
                        path.append((key,dest,group,rule,inputs,product,mapping))
                        atoms=survivors
                        break
                else:
                    break
                if dest==goal:
                    yield tuple(path)
                    break
                seen.add(dest)
                key=dest


def ranked_routes(start, goal, partner, enabled, extra, depth, prefix=(), budget=MAX_VISITED,
                  saved=(), unrestricted=False, *, signatures_only=False):
    """Bounded best-first search. Cache chemistry per graph, not per path."""
    from heapq import heappop, heappush
    from itertools import count
    serial=count()
    edges, visits, solutions = {}, {}, []
    queue=[]
    # Rank by length, then last-resort oxidants, then specialist conditions.
    initial=frozenset(prefix[-1][1] if prefix else range(Chem.MolFromSmiles(start).GetNumAtoms()))
    excluded={s for s,_ in prefix}
    heappush(queue, ((0,0,0),next(serial),start,(),initial))
    def signature(path):
        return tuple((e[1],e[3].get("reagent",e[2]["reagent"])) for e in path)
    learned={}
    for path in replay_methods(saved,start,goal,partner,enabled,depth,initial,excluded,unrestricted):
        learned.setdefault(signature(path),path)
        if len(learned)>=3:
            break
    limited=False
    while queue and len(solutions)<4:
        rank,_,key,path,retained=heappop(queue)
        if key==goal:
            if prefix and not learned:
                steps=[modeled_step(src,dst,group,rule,inputs,product,DISPLAY.get(dst,dst))
                       for src,dst,group,rule,inputs,product,_ in path]
                return dict(steps=steps,visited=len(edges))
            solutions.append(path)
            if prefix:
                break
            continue
        if rank[0]>=depth:
            continue
        if visits.get(key,0)>=6:
            limited=True
            continue
        visits[key]=visits.get(key,0)+1
        if key not in edges:
            if len(edges)>=budget:
                limited=True
                continue
            current=Chem.MolFromSmiles(key)
            outgoing=edges[key]={}
            for dest,group,rule,inputs,product in possible(current,partner,enabled,extra):
                if dest==key or dest==start or dest in excluded:
                    continue
                mapping=substrate_map(product,inputs,current)
                if not mapping:
                    continue
                choices=outgoing.setdefault(dest,{})
                reagent=rule.get("reagent",group["reagent"])
                choices.setdefault(reagent,(key,dest,group,rule,inputs,product,mapping))
        for dest,choices in edges[key].items():
            if (rank[0]+1==depth and dest!=goal) or any(edge[0]==dest for edge in path):
                continue
            # Same intermediate with different reagents is a choice within a step.
            for edge in choices.values():
                survivors=frozenset(i for i,j in edge[-1].items() if j in retained)
                if survivors:
                    tier=priority(edge[2]["id"])
                    cost=(rank[0]+1,rank[1]+(tier==2),rank[2]+(tier==1))
                    heappush(queue,(cost,next(serial),dest,path+(edge,),survivors))
                    break
    if not solutions and not learned:
        if signatures_only:
            return set()
        return dict(steps=[],visited=len(edges),message="No matching route found within the search limit. Try a different step limit or reagent selection.")
    # Also offer complete reagent sequences, including different conditions at
    # multiple steps. Prefer distinct intermediates over single swaps on ties.
    candidates=[]
    for path in solutions:
        candidates.append((path,False))
        variants=[list(edges[e[0]][e[1]].values()) for e in path]
        for i in range(1,min(4,max(map(len,variants)))):
            variant=tuple(v[i] if i<len(v) else e for e,v in zip(path,variants))
            if all(a[-1]==b[-1] for a,b in zip(path,variant)):
                candidates.append((variant,True))
    def order_route(item):
        path,variant=item
        tiers=[priority(e[2]["id"]) for e in path]
        return len(path),tiers.count(2),tiers.count(1),variant
    rendered={}
    routes=[]
    # Keep space for different intermediates. Single swaps remain in Step details.
    distinct=[item for item in candidates if not item[1]]
    swaps=[item for item in candidates if item[1]]
    chosen=distinct+sorted(swaps,key=order_route)[:4-len(distinct)]
    existing={signature(path) for path,_ in chosen}
    if signatures_only:
        return existing
    chosen.extend((path,False) for key,path in learned.items() if key not in existing)
    for path,_ in sorted(chosen,key=order_route):
        steps=[]
        for edge in path:
            previous,key,group,rule,inputs,product,_=edge
            if id(edge) not in rendered:
                step=modeled_step(previous,key,group,rule,inputs,product,DISPLAY.get(key,key))
                step["alternatives"]=alternative_reagents(step,partner,enabled,extra)
                step["selectionReason"]="Routes are ranked by step count, then by preference for common textbook reagents."
                rendered[id(edge)]=step
            steps.append(rendered[id(edge)])
        if signature(path) in learned:
            steps[0]=dict(steps[0],savedMethod=True)
        routes.append(steps)
        if prefix:
            break
    return dict(steps=routes[0], alternatives=routes[1:], visited=len(edges), limited=limited)


def breadth_first_route(start,goal,data,partner,enabled,extra,depth):
    queue=deque([(start,0)]);parent={start:None}
    retained={start:set(range(Chem.MolFromSmiles(start).GetNumAtoms()))}
    while queue:
        smi,d=queue.popleft()
        if d>=depth: continue
        current=Chem.MolFromSmiles(smi)
        for key,group,rule,inputs,product in possible(current,partner,enabled,extra):
            if key in parent: continue
            survivors={i for i,j in substrate_map(product,inputs,current).items() if j in retained[smi]}
            if not survivors: continue
            retained[key]=survivors
            parent[key]=(smi,group,rule,inputs,product)
            if key==goal:
                steps=[]
                while key!=start:
                    previous,group,rule,inputs,product=parent[key]
                    name=data["target"] if key==goal else DISPLAY.get(key,key)
                    steps.append(modeled_step(previous,key,group,rule,inputs,product,name))
                    key=previous
                return dict(steps=steps[::-1],visited=len(parent))
            if len(parent)>=MAX_VISITED:
                return dict(steps=[],visited=len(parent),message="Search reached the 500-structure limit. Narrow the reagent selection or supply a closer intermediate.")
            queue.append((key,d+1))
    return dict(steps=[],visited=len(parent),message=f"No matching route found within {depth} steps using the selected reagents and transformations.")


if __name__=="__main__":
    try:
        request=json.load(sys.stdin)
        if request.get("mode")=="preview":
            result={"image":drawing(planner_structure(request["reactant"],local_only=True))}
        else:
            result=plan(request)
            result["knownNames"]=known_route_names(result)
        print(json.dumps(result,separators=(",",":")))
    except (ValueError,KeyError,TypeError) as exc: print(json.dumps({"error":str(exc)}))
