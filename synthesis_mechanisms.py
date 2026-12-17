"""Build atom-balanced teaching stages on the actual substrate and partner graphs.

Each SMARTS match removes just the reaction centre. Numbered stars in the
stage SMILES restore the corresponding mapped atom and its surrounding graph.
Other atoms correspond by element in template order, independently of how
RDKit traverses branches and rings when it writes the expanded structure.
"""
from collections import defaultdict
from itertools import product
import json

from rdkit import Chem
from named_mechanisms import make_scene, carry_orientation, named_stages


def expand(spec, sites):
    graph=Chem.RWMol(Chem.MolFromSmiles(spec,sanitize=False))
    anchors={a.GetIsotope():a.GetIdx() for a in graph.GetAtoms() if not a.GetAtomicNum()}
    for mol,match,bindings in sites:
        if not anchors.keys() & bindings.keys():
            continue
        idx={}
        for tag,old in bindings.items():
            new=anchors[tag]
            atom=Chem.Atom(mol.GetAtomWithIdx(old))
            atom.SetFormalCharge(graph.GetAtomWithIdx(new).GetFormalCharge())
            atom.SetChiralTag(Chem.ChiralType.CHI_UNSPECIFIED)
            atom.SetNumExplicitHs(0)
            atom.SetIsAromatic(False)
            atom.SetNoImplicit(False)
            # A :1 flag on a placeholder denotes a single unpaired electron.
            atom.SetNumRadicalElectrons(graph.GetAtomWithIdx(new).GetAtomMapNum())
            graph.ReplaceAtom(new,atom)
            idx[old]=new
        for atom in mol.GetAtoms():
            if atom.GetIdx() not in match:
                idx[atom.GetIdx()]=graph.AddAtom(atom)
        for b in mol.GetBonds():
            a,c=b.GetBeginAtomIdx(),b.GetEndAtomIdx()
            if a in match and c in match:
                continue
            if a not in idx or c not in idx:
                raise ValueError("Unmapped substituent")
            graph.AddBond(idx[a],idx[c],b.GetBondType())
    Chem.SanitizeMol(graph)
    text=Chem.MolToSmiles(graph,canonical=False)
    traversal=json.loads(graph.GetProp("_smilesAtomOutputOrder"))
    indices=defaultdict(list)
    for i in traversal:
        indices[graph.GetAtomWithIdx(i).GetSymbol()].append(i)
    return text,{k:[sorted(v).index(i) for i in v] for k,v in indices.items()}


def build(queries,inputs,goal,frames,layout):
    if len(queries)>len(inputs):
        return None
    options=[]
    for mol,query in zip(inputs,queries):
        pattern=Chem.MolFromSmarts(query)
        tags={a.GetAtomMapNum():a.GetIdx() for a in pattern.GetAtoms() if a.GetAtomMapNum()}
        options.append([(mol,set(match),{t:match[i] for t,i in tags.items()})
                        for match in mol.GetSubstructMatches(pattern,uniquify=False,maxMatches=64)])
    for sites in product(*options):
        # A rule may have several reactive sites. Render only the selected product.
        def endpoint(spec):
            return expand(spec,sites)
        final=endpoint(frames[-1][4])[0].split(".")[0]
        if Chem.CanonSmiles(final)!=goal:
            continue
        # Check that stereo, substitution and connectivity survived grafting.
        # Some mechanisms activate a reagent before the substrate enters.
        initial=next(a for _,_,_,a,*_ in frames if "*" in a)
        starts={Chem.CanonSmiles(s) for s in endpoint(initial)[0].split(".")}
        if Chem.MolToSmiles(inputs[0]) not in starts:
            continue
        stages=[]
        for label,reagent,action,before,after,*extras in frames:
            left,lorder=endpoint(before)
            right,rorder=endpoint(after)
            opts=extras[0] if extras else {}
            order={s:[lorder[s].index(opts[s][i] if i<len(opts.get(s,())) else i) for i in ids]
                   for s,ids in rorder.items() if s!="H"}
            electrons=opts.get("electrons",0)
            scene=make_scene(left,right,order,layout,electrons)
            if electrons:
                scene["electronChange"]=electrons
            if stages:
                carry_orientation(stages[-1]["model"],scene)
            stages.append(dict(label=label,reagent=reagent,action=action,model=scene))
        return stages

def hydration():
    return [
        ("Water addition","Water","Water adds across one π bond of the nitrile. Proton transfers are grouped here.",
         "[1*]#N.O","[1*](O)=N"),
        ("Tautomerisation","Water relay","Proton exchange with water shifts C=N to C=O, giving the amide.",
         "[1*](O)=N.O","[1*](=O)N.O")]


def amide_hydrolysis():
    return [
        ("Activate the amide","H₃O⁺","Protonating oxygen makes the carbonyl carbon more electrophilic.",
         "[1*](=O)N.[OH3+]","[1*](=[OH+])N.O"),
        ("Water attack","H₂O","Water attacks carbon. The C=O π bond opens.",
         "[1*](=[OH+])N.O","[1*](O)([OH2+])N"),
        ("Proton exchange","Solvent relay","Proton transfer to nitrogen lets ammonia leave.",
         "[1*](O)([OH2+])N","[1*](O)(O)[NH3+]"),
        ("Carbonyl re-formation","Acidic solution","The carbonyl reforms. Ammonia leaves and accepts a proton to form ammonium.",
         "[1*](O)(O)[NH3+]","[1*](=O)O.[NH4+]")]


def esterification():
    return [
        ("Carbonyl activation","H₃O⁺","Protonation makes the carbonyl carbon more electrophilic.",
         "[1*](=O)O.[OH3+]","[1*](=[OH+])O.O"),
        ("Alcohol addition","Alcohol","The alcohol oxygen attacks carbon, opening the C=O π bond.",
         "[1*](=[OH+])O.O[2*]","[1*](O)(O)[OH+][2*]"),
        ("Proton exchange","Solvent relay","A proton moves to the acid hydroxyl group, making water a leaving group.",
         "[1*](O)(O)[OH+][2*]","[1*](O)([OH2+])O[2*]"),
        ("Water loss","Protonated intermediate","The carbonyl reforms and water leaves.",
         "[1*](O)([OH2+])O[2*]","[1*](=[OH+])O[2*].O",{"O":[0,2,1]}),
        ("Regenerate acid","Water","Water removes the extra proton to release the ester.",
         "[1*](=[OH+])O[2*].O","[1*](=O)O[2*].[OH3+]")]


def diazo_water():
    return [
        ("Nitrogen loss and capture","Water","Nitrogen leaves and water traps the reactive site. These events are grouped.",
         "[1*][N+]#N.O","[1*][OH2+].N#N"),
        ("Proton transfer","Water","Water accepts a proton from oxygen.","[1*][OH2+].O","[1*]O.[OH3+]")]


# Map literal *example* prefixes to reaction-centre placeholders. Never
# replace strings in user molecules. RDKit grafts their graphs in expand().
CARBONYL="[C;X3;!$(C(=O)[!#6]):1]=O"
PREFIXES={
    "named-84":("[CH:1](Cl)Cl",{"CC":"[1*]"}),
    "named-85":("[C:1](=O)Cl",{"CC":"[1*]"}),
    "named-25":("[C:1](=O)Cl",{"CC":"[1*]"}),
    "named-29":(CARBONYL,{"CC(C)":"[1*]","CCC":"[1*]"}),
    "named-31":("[CH:1]=O",{"CC":"[1*]"}),
    "named-45":("[CH:1]=O",{"CC":"[1*]"}),
    "named-42":("[C:1]#N",{"CCC":"[1*]"}),
    "named-49":("[C:1]#N",{"CCC":"[1*]"}),
    "named-43":("[CH2:1]Br",{"CC":"[1*]"}),
    "named-46":("[#6:1][NH2]",{"CC":"[1*]"}),
    "named-40":("[#6:1][NH2]",{"CC":"[1*]"}),
    "named-66":("[C:1][OH]",{"CC(C)(C)":"[1*]","C[C+](C)C":"[1*+]"}),
    "named-67":("[C:1][OH]",{"CC":"[1*]"}),
    "named-76":("[C:1](Br)[C:2]Br",{"BrCCBr":"Br[1*][2*]Br","C=C":"[1*]=[2*]"}),
    "nitrite-substitution":("[CH2:1]Br",{"CCC":"[1*]"}),
    "named-23":("[CH:1]#[C:2]",{"C#CC":"[1*]#[2*]","C=C(O)C":"[1*]=[2*]O",
                                    "CC(=[OH+])C":"[1*][2*]=[OH+]","CC(=O)C":"[1*][2*]=O"}),
    **{key:(CARBONYL,{"CC(C)":"[1*]"}) for key in ("named-58","named-59","named-73")}
}


def adapted_frames(key):
    query,prefixes=PREFIXES[key]
    def adapt(spec):
        for prefix,replacement in prefixes.items():
            if spec.startswith(prefix):
                return replacement+spec[len(prefix):]
        return spec
    frames=[]
    named_stages(key,None,collect=frames)
    return query,[(title,reagent,action.replace("ethanal","the aldehyde").replace("acetate","carboxylate"),
                   adapt(a),adapt(b),order) for title,reagent,action,a,b,order in frames]


def mechanism(key,inputs,goal,layout):
    def show(query,frames):
        return build([query] if isinstance(query,str) else query,inputs,goal,frames,layout)
    if key in PREFIXES:
        return show(*adapted_frames(key))
    if key=="cumene-process":
        return show("[c:1][CH]([CH3])[CH3]",[
            ("Autoxidation","O₂","Radical propagation is grouped into hydroperoxide formation.",
             "[1*]C(C)C.O=O","[1*]C(C)(C)OO"),
            ("Protonation","Acid","Protonation converts the terminal oxygen into a water leaving group.",
             "[1*]C(C)(C)OO.[OH3+]","[1*]C(C)(C)O[OH2+].O"),
            ("Aryl migration","Protonated peroxide","The ring migrates to oxygen as water leaves.",
             "[1*]C(C)(C)O[OH2+]","[1*][O+]=C(C)C.O"),
            ("Hydrolysis","Water","Hydrolysis gives the substituted phenol and acetone.",
             "[1*][O+]=C(C)C.O.O","[1*]O.C(C)(C)=O.[OH3+]")])
    if key in ("named-52","aniline-bromination"):
        director="OH" if key=="named-52" else "NH2"
        for occupied in (1,2,3):
            query="[c;$(c-["+director+"]):1]1"
            ring="[1*]1"
            stages=[]
            for pos in range(1,6):
                query+=("[c;$(c-[C;X4]):" if pos==occupied else "[cH:")+str(pos+1)+"]"
                ring+=("=" if pos%2 else "")+"["+str(pos+1)+"*]"
            ring+="1"
            for site in (3,1,5):
                if site==occupied:
                    continue
                token="["+str(site+1)+"*]"
                substituted=ring.replace(token,token+"(Br)")
                stages.append(("Para substitution" if site==3 else "Ortho substitution","Bromine water",
                               "The activating group directs bromination to a free ring position. Attack and proton loss are grouped. The order is illustrative.",
                               ring+".BrBr",substituted+".Br"))
                ring=substituted
            result=show(query+"1",stages)
            if result:
                return result
    key={"named-35":"alkene-diol","diazotization":"substituted-diazonium","diazo-h":"tolyl-deamination",
         "named-53":"benzene-bromination","named-50":"arene-nitration",
         "aryl-fluoride":"substituted-diazonium-fluoride","named-1":"diazo-cl"}.get(key,key)
    if key=="named-71":
        return show("[c:1]O[CH3]",[
            ("Ether protonation","HI","The ether oxygen accepts a proton from HI.",
             "[1*]OC.I","[1*][OH+]C.[I-]"),
            ("Methyl displacement","Iodide","Iodide attacks methyl carbon, releasing the phenol and methyl iodide.",
             "[1*][OH+]C.[I-]","[1*]O.CI")])
    if key=="named-11b":
        return show(["[CH2:1]O","[CH2:2]O"],[
            ("Protonation","Acid","One hydroxyl is converted into a water leaving group.",
             "[1*]O.[OH3+]","[1*][OH2+].O"),
            ("Alcohol attack","Another alcohol molecule","The second alcohol displaces water at the primary carbon.",
             "[1*][OH2+].[2*]O","[1*][OH+][2*].O",{"O":[1,0]}),
            ("Proton transfer","Water","Water removes the extra proton and releases the ether.",
             "[1*][OH+][2*].O","[1*]O[2*].[OH3+]")])
    if key=="named-39":
        return show(["[C:1]C(=O)[O-]","[C:2]C(=O)[O-]"],[
            ("Anodic oxidation","Anode","Each carboxylate loses an electron at the anode.",
             "[1*]C(=O)[O-].[2*]C(=O)[O-]","[1*]C(=O)[O].[2*]C(=O)[O]",{"electrons":-2}),
            ("Decarboxylation","Carboxyl radicals","Each radical loses carbon dioxide.",
             "[1*]C(=O)[O].[2*]C(=O)[O]","[1*:1].[2*:1].O=C=O.O=C=O",{"C":[0,2,1,3]}),
            ("Coupling","Alkyl radicals","The carbon radicals form a new bond.","[1*:1].[2*:1]","[1*][2*]")])
    if key=="named-37":
        return show(["[CH:1]=O","[CH:2]=O"],[
            ("Hydroxide attack","OH⁻","Hydroxide adds to a non-enolisable aldehyde.",
             "[1*]=O.[OH-]","[1*]([O-])O"),
            ("Hydride transfer","Second aldehyde","The first aldehyde transfers hydride to the second.",
             "[1*]([O-])O.[2*]=O","[1*](=O)O.[2*][O-]"),
            ("Proton exchange","Alkoxide","The alkoxide takes a proton from the acid, leaving carboxylate.",
             "[2*][O-].[1*](=O)O","[2*]O.[1*](=O)[O-]")])
    if key=="aldol-addition":
        return show(["[C:1][CH:2]=O","[CH:3]=O"],[
            ("Enolate formation","Hydroxide","Base removes an α proton. The carbon-centred resonance contributor is shown.",
             "[1*][2*]=O.[OH-]","[1*-][2*]=O.O"),
            ("Aldol addition","Second aldehyde","The enolate attacks another aldehyde molecule.",
             "[1*-][2*]=O.[3*]=O","[1*]([2*]=O)[3*][O-]"),
            ("Proton transfer","Water","Water gives the alkoxide a proton and regenerates hydroxide.",
             "[1*]([2*]=O)[3*][O-].O","[1*]([2*]=O)[3*]O.[OH-]")])
    if key=="acetophenone-aldol":
        return show("[CH:1]=O",[
            ("Enolate formation","OH⁻","Hydroxide removes an α proton from ethanal.",
             "CC=O.[OH-]","[CH2-]C=O.O"),
            ("Addition","Ethanal enolate","Enolate carbon attacks the aromatic aldehyde.",
             "[1*]=O.[CH2-]C=O","[1*]([O-])CC=O"),
            ("Proton transfer","Water","Water protonates the alkoxide.",
             "[1*]([O-])CC=O.O","[1*](O)CC=O.[OH-]"),
            ("Enolate formation","OH⁻","Base removes another α proton.",
             "[1*](O)CC=O.[OH-]","[1*](O)[CH-]C=O.O"),
            ("Elimination","Heat","Hydroxide leaves to give the conjugated aldehyde.",
             "[1*](O)[CH-]C=O","[1*]=CC=O.[OH-]",{"O":[1,0]})])
    if key=="named-47":
        return show("[c:1][N+]#N",[
            ("Activate phenol","OH⁻","Phenoxide is more reactive towards electrophiles.",
             "Oc1ccccc1.[OH-]","[O-]c1ccccc1.O"),
            ("Azo coupling","Phenoxide","The para carbon attacks the terminal nitrogen. Proton transfer restores aromaticity.",
             "[1*][N+]#N.[O-]c1ccccc1","[1*]N=Nc1ccc(O)cc1",{"C":[0,4,5,6,1,2,3]})])
    if key=="named-26":
        return show("[CH3:1]",[
            ("Benzylic oxidation","Chromyl chloride","Chromium accepts electrons. The complex is simplified to show the redox balance.",
             "[1*].O=[Cr](=O)(Cl)Cl.O=[Cr](=O)(Cl)Cl",
             "[1*].[O-][Cr]([O-])(Cl)Cl.[O-][Cr]([O-])(Cl)Cl",{"electrons":4}),
            ("Hydrolysis","Water","Workup releases an aldehyde. This half-reaction groups proton and electron transfers.",
             "[1*].O","[1*]=O.[H+].[H+].[H+].[H+]",{"electrons":-4})])
    if key in ("alkane-bromination","benzylic-bromination","named-57"):
        frames=[("Initiation","Br₂","Homolysis produces two bromine radicals.","BrBr","[Br].[Br]"),
                ("Hydrogen abstraction","Br•","A bromine radical takes hydrogen, leaving a carbon radical.",
                 "[1*].[Br]","[1*:1].Br")]
        if key!="alkane-bromination":
            frames.append(("Replenish bromine","NBS","NBS reacts with HBr, maintaining a low concentration of bromine.",
                           "O=C1CCC(=O)N1Br.Br","O=C1CCC(=O)N1.BrBr"))
        frames.append(("Bromine transfer","Br₂","The carbon radical takes bromine and propagates the chain.",
                       "[1*:1].BrBr","[1*]Br.[Br]"))
        return show({"benzylic-bromination":"[CH3;$(C-c):1]","named-57":"[C;X4;!H0;$(CC=C):1]",
                     "alkane-bromination":"[C;X4;!H0:1]"}[key],frames)
    if key=="named-38":
        return show("[C:1]C(=O)[O-]",[
            ("Decarboxylation","Soda lime","The carbon fragment gains hydrogen as carbonate forms. This is net atom accounting for the solid-state reaction.",
             "[1*]C(=O)[O-].[OH-]","[1*].O=C([O-])[O-]")])
    if key=="named-69":
        return show("[c:1]1([OH])[c:2][c:3][c:4]([OH])[c:5][c:6]1",[
            ("First oxidation","Oxidant","Loss of a proton and electron gives a semiquinone representation.",
             "O[1*]1=[2*][3*]=[4*](O)[5*]=[6*]1.O","[O][1*]1=[2*][3*]=[4*](O)[5*]=[6*]1.[OH3+]",{"electrons":-1}),
            ("Second oxidation","Oxidant","The second oxidation forms the two carbonyl groups.",
             "[O][1*]1=[2*][3*]=[4*](O)[5*]=[6*]1.O","O=[1*]1[2*]=[3*][4*](=O)[5*]=[6*]1.[OH3+]",{"electrons":-1})])
    if key in ("kolbe-schmitt","reimer-tiemann"):
        ring="[1*]1=[2*][3*]=[4*][5*]=[6*]1"
        frames=[("Phenoxide formation","OH⁻","Base removes the phenolic proton. Phenoxide activates ortho and para carbons.",
                 "O"+ring+".[OH-]","[O-]"+ring+".O")]
        if key=="kolbe-schmitt":
            frames.extend([
                ("Ortho carboxylation","CO₂","Carbon dioxide supplies the carboxyl carbon. Proton transfers are grouped.",
                 "[O-]"+ring+".O=C=O","O"+ring+"C(=O)[O-]"),
                ("Acid workup","Hydronium","Protonation releases the hydroxy acid.",
                 "O"+ring+"C(=O)[O-].[OH3+]","O"+ring+"C(=O)O.O")])
        else:
            frames.extend([
                ("Carbene formation","Chloroform and base","Proton removal and chloride departure form dichlorocarbene.",
                 "ClC(Cl)Cl.[OH-]","Cl[C]Cl.[Cl-].O"),
                ("Ortho attack","Dichlorocarbene","The activated ring attacks carbene. Proton transfer restores aromaticity.",
                 "[O-]"+ring+".Cl[C]Cl","[O-]"+ring+"C(Cl)Cl"),
                ("Hydrolysis","Aqueous base","Two substitutions and loss of water give the aldehyde.",
                 "[O-]"+ring+"C(Cl)Cl.[OH-].[OH-]","[O-]"+ring+"C=O.[Cl-].[Cl-].O"),
                ("Protonation","Acid workup","Protonation restores the phenol.",
                 "[O-]"+ring+"C=O.[OH3+]","O"+ring+"C=O.O")])
        return show("[c:1]1([OH])[c:2][c:3][c:4][c:5][cH:6]1",frames)
    if key=="arene-formylation":
        return show("[cH:1]1[c:2][c:3][c:4][c:5][c:6]1",[
            ("Electrophile formation","CO / HCl","A formyl cation represents the electrophile. Lewis acid coordination is implicit.",
             "[C-]#[O+].Cl","C#[O+].[Cl-]"),
            ("Ring attack","Formyl electrophile","A ring π bond attacks formyl carbon.",
             "[1*]1=[2*][3*]=[4*][5*]=[6*]1.C#[O+]","[1*]1(C=O)[2*+][3*]=[4*][5*]=[6*]1",{"C":[0,6,1,2,3,4,5]}),
            ("Aromaticity restored","Base","A proton leaves the substituted carbon.",
             "[1*]1(C=O)[2*+][3*]=[4*][5*]=[6*]1.[Cl-]","[1*]1(C=O)=[2*][3*]=[4*][5*]=[6*]1.Cl")])
    if key=="benzoylation":
        return show("[C:1](=O)Cl",[
            ("Acyl activation","AlCl₃","Lewis acid promotes chloride loss. The counterion is simplified.",
             "[1*](=O)Cl","[1*]#[O+].[Cl-]"),
            ("Benzene attack","Benzene","The aromatic ring attacks the acylium ion.",
             "[1*]#[O+].c1ccccc1","[1*](=O)C1[CH+]C=CC=C1"),
            ("Proton loss","Base","Proton loss restores aromaticity. Workup releases the ketone.",
             "[1*](=O)C1[CH+]C=CC=C1.[Cl-]","[1*](=O)c1ccccc1.Cl")])
    if key in ("nitrile-hydrolysis","nitrile-hydration","aryl-nitrile-hydrolysis","cyanoacid-hydrolysis"):
        return show("[C:1]#N",hydration()+([] if key=="nitrile-hydration" else amide_hydrolysis()))
    if key=="amide-hydrolysis":
        return show("[C:1](=O)[NH2]",amide_hydrolysis())
    if key in ("methyl-ester","esterification"):
        return show(["[C:1](=O)[OH]","[C:2][OH]"],esterification())
    if key=="acid-ester-hydrolysis":
        reverse=[(title,reagent,action,b,a,*order)
                 for (_,_,_,a,b,*order),(title,reagent,action) in zip(reversed(esterification()),[
                     ("Activate ester","H₃O⁺","Protonate the ester carbonyl."),
                     ("Water addition","Water","Water attacks the carbonyl carbon."),
                     ("Proton transfer","Solvent relay","The alkoxy group gains a proton."),
                     ("Alcohol release","Protonated intermediate","The carbonyl reforms as alcohol leaves."),
                     ("Acid regeneration","Water","Loss of a proton releases the carboxylic acid.")])]
        # Keep both anchors present while following the acid.
        reverse[-1]=(*reverse[-1][:3],reverse[-1][3]+".O[2*]",reverse[-1][4]+".O[2*]")
        return show("[C:1](=O)!@O[C:2]",reverse)
    if key in ("hydrolysis","saponification"):
        phases=[
            ("Hydroxide attack","OH⁻","Hydroxide attacks the ester carbonyl to give a tetrahedral intermediate.",
             "[1*](=O)O[2*].[OH-]","[1*]([O-])(O[2*])O"),
            ("Alkoxide departure","Tetrahedral intermediate","The carbonyl reforms, expelling an alkoxide.",
             "[1*]([O-])(O[2*])O","[1*](=O)O.[O-][2*]",{"O":[0,2,1]}),
            ("Proton transfer","Alkoxide","The alkoxide takes a proton from the acid to form an alcohol and carboxylate.",
             "[1*](=O)O.[O-][2*]","[1*](=O)[O-].O[2*]")]
        if key=="hydrolysis":
            phases.append(("Acid workup","H₃O⁺","Acidification protonates the carboxylate. The alcohol remains in solution.",
                           "[1*](=O)[O-].O[2*].[OH3+]","[1*](=O)O.O[2*].O"))
        result=show("[C:1](=O)!@O[C:2]",phases)
        if result or key=="saponification":
            return result
        phases[-1]=(*phases[-1][:4],"O[2*].[1*](=O)O.O",{"O":[2,0,1,3],"C":[1,0]})
        return show("[C:1](=O)!@O[C:2]",phases)
    if key in ("alcohol-chlorination","acid-chloride"):
        if key=="acid-chloride" and len(inputs[0].GetSubstructMatches(Chem.MolFromSmarts("C(=O)[OH]")))==2:
            return show("[C:1](=O)[OH].[C:2](=O)[OH]",[
                ("First acyl chloride","SOCl₂","One acid group expels sulfur dioxide and hydrogen chloride on activation.",
                 "[1*](=O)O.[2*](=O)O.O=S(Cl)Cl","[1*](=O)Cl.[2*](=O)O.O=S=O.Cl",{"O":[0,2,3,1,4]}),
                ("Second acyl chloride","SOCl₂","The same substitution occurs at the second acid group.",
                 "[1*](=O)Cl.[2*](=O)O.O=S(Cl)Cl","[1*](=O)Cl.[2*](=O)Cl.O=S=O.Cl")])
        center="[1*](=O)" if key=="acid-chloride" else "[1*]"
        return show("[C:1](=O)[OH]" if key=="acid-chloride" else "[C:1][OH]",[
            ("Chlorosulfite formation","SOCl₂","Oxygen attacks sulfur and chloride leaves. Proton transfer is combined with activation.",
             center+"O.O=S(Cl)Cl",center+"OS(=O)Cl.Cl"),
            ("Chloride transfer","Chlorosulfite","The activated group breaks down, releasing sulfur dioxide. Chloride replaces the oxygen substituent.",
             center+"OS(=O)Cl",center+"Cl.O=S=O")])
    if key=="alcohol-bromination":
        return show("[C:1][OH]",[
            ("Activate the alcohol","PBr₃","Oxygen attacks phosphorus and displaces bromide.",
             "[1*]O.P(Br)(Br)Br","[1*][OH+]P(Br)Br.[Br-]"),
            ("Bromide attack","Br⁻","Bromide attacks carbon as the C–O bond breaks. One substitution is shown.",
             "[1*][OH+]P(Br)Br.[Br-]","[1*]Br.OP(Br)Br",{"Br":[2,0,1]})])
    if key in ("alkene-dibromination","ethylene-dibromide"):
        return show("[C:1]=[C:2]",[
            ("Bromonium bridge","Br₂","The π bond polarises bromine. A bridging bromonium ion forms as bromide leaves.",
             "[1*]=[2*].BrBr","[1*]1[2*][Br+]1.[Br-]"),
            ("Ring opening","Br⁻","Bromide attacks from the opposite face and opens the bridge. The diagram tracks connectivity.",
             "[1*]1[2*][Br+]1.[Br-]","[1*](Br)[2*]Br")])
    if key=="alkene-diol":
        return show("[C:1]=[C:2]",[
            ("Cyclic manganate ester","MnO₄⁻","Two oxygen atoms add to the same face of the double bond, forming a cyclic ester.",
             "[1*]=[2*].O=[Mn](=O)(=O)[O-]","[1*]1[2*]O[Mn](=O)([O-])O1"),
            ("Hydrolysis","Water","Water cleaves the manganese–oxygen links to release the diol. Later manganese chemistry is omitted.",
             "[1*]1[2*]O[Mn](=O)([O-])O1.O.O","[1*](O)[2*]O.O[Mn](=O)([O-])O",{"O":[3,0,4,1,2,5]})])
    if key=="hydroboration-oxidation":
        return show("[C:1]=[C:2]",[
            ("Concerted hydroboration","BH₃ in THF","Boron adds to the less substituted carbon as hydrogen adds to its neighbour. One alkyl group is followed.",
             "[1*]=[2*].B","[1*][2*]B"),
            ("Activate peroxide","H₂O₂ / OH⁻","Hydroxide removes a proton from peroxide.","OO.[OH-]","[O-]O.O"),
            ("Peroxide attack","HOO⁻","Peroxide attacks electron-deficient boron.","[1*][2*]B.[O-]O","[1*][2*][BH2-]OO"),
            ("Alkyl migration","Peroxyborate","The alkyl group migrates to oxygen as the O–O bond breaks.","[1*][2*][BH2-]OO","[1*][2*]OB.[OH-]"),
            ("Release the alcohol","Water","Hydrolysis frees the alcohol. Further boron reactions are omitted.","[1*][2*]OB.O","[1*][2*]O.BO")])


    if key=="radical-hbr":
        return show("[CH2:1]=[C:2]",[
            ("Initiation","Peroxide / heat","The weak O–O bond splits evenly. A small peroxide represents the initiator.",
             "COOC","C[O].[O]C"),
            ("Bromine radical formation","HBr","An oxygen radical abstracts hydrogen from HBr.","C[O].Br","CO.[Br]"),
            ("Radical addition","Br•","Bromine adds to the terminal carbon, leaving a more substituted radical.",
             "[1*]=[2*].[Br]","[1*](Br)[2*:1]"),
            ("Chain propagation","HBr","The carbon radical takes hydrogen from HBr and regenerates Br•.",
             "[1*](Br)[2*:1].Br","[1*](Br)[2*].[Br]")])
    if key=="nitroalkane-reduction":
        return show("[C:1][N+](=O)[O-]",[
            ("Nitroso formation","H₂ / catalyst","Surface hydrogen removes one oxygen as water. Surface binding is omitted.",
             "[1*][N+](=O)[O-].[H][H]","[1*]N=O.O"),
            ("Hydroxylamine formation","H₂ / catalyst","The N=O group accepts hydrogen.",
             "[1*]N=O.[H][H]","[1*]NO"),
            ("Amine formation","H₂ / catalyst","Hydrogenolysis of N–O releases the amine and water.",
             "[1*]NO.[H][H]","[1*]N.O")])
    if key=="nitro-reduction":
        return show("[#6:1][N+](=O)[O-]",[
            ("Nitroso formation","2 H⁺ + 2 e⁻","The metal supplies electrons. Protonation and reduction remove oxygen as water.",
             "[1*][N+](=O)[O-].[H+].[H+]","[1*]N=O.O",{"electrons":2}),
            ("Hydroxylamine formation","2 H⁺ + 2 e⁻","Further reduction converts N=O to N–OH.",
             "[1*]N=O.[H+].[H+]","[1*]NO",{"electrons":2}),
            ("Amine formation","2 H⁺ + 2 e⁻","Reduction breaks the N–O bond. The free amine after neutralisation is shown.",
             "[1*]NO.[H+].[H+]","[1*]N.O",{"electrons":2})])
    if key=="acid-reduction":
        if inputs[0].HasSubstructMatch(Chem.MolFromSmarts("C#N")):
            return show("[C:1]#N",[
                ("First hydride","LiAlH₄","A hydride attacks nitrile carbon. Aluminium coordination is implicit.",
                 "[1*]#N.[AlH4-]","[1*]=[N-].[AlH3]"),
                ("Second hydride","Aluminium hydride","A second hydride reduces C=N. The simplified aluminium amide retains nitrogen.",
                 "[1*]=[N-].[AlH3]","[1*][N-][AlH2]"),
                ("Hydrolysis","Aqueous workup","Proton transfers release the primary amine. Further hydrolysis of aluminium species is omitted.",
                 "[1*][N-][AlH2].O.O","[1*]N.[OH-].O[AlH2]")])
        return show("[C:1](=O)O",[
            ("Acid–base reaction","LiAlH₄","Hydride removes the acidic proton as hydrogen gas.",
             "[1*](=O)O.[AlH4-]","[1*](=O)[O-].[H][H].[AlH3]"),
            ("Aluminium coordination","Aluminium hydride","Carboxylate oxygen binds to aluminium.",
             "[1*](=O)[O-].[AlH3]","[1*](=O)O[AlH3-]"),
            ("First reduction","Aluminium hydride","Hydride transfer and collapse give an aldehyde equivalent. Aluminium species are simplified.",
             "[1*](=O)O[AlH3-]","[1*]=O.[O-][AlH2]"),
            ("Further reduction","LiAlH₄","Hydride attacks the aldehyde, forming an alkoxide.",
             "[1*]=O.[AlH4-]","[1*][O-].[AlH3]"),
            ("Release the alcohol","Water","Water protonates the alkoxide.","[1*][O-].O","[1*]O.[OH-]")])
    if key in ("amide-reduction","formamide-reduction"):
        return show("[C:1](=O)[N:2]",[
            ("Hydride delivery","LiAlH₄","Hydride attacks the carbonyl. Aluminium coordination and initial N–H exchanges are simplified.",
             "[1*](=O)[2*].[AlH4-]","[1*]([O-])[2*].[AlH3]"),
            ("Oxygen removal","Aluminium hydride","Oxygen binds aluminium. Nitrogen forms a double bond to carbon. Metal fragments are schematic.",
             "[1*]([O-])[2*].[AlH3]","[1*]=[2*+].[O-][AlH3-]"),
            ("Reduce the iminium ion","LiAlH₄","A second hydride adds to carbon. The free amine is shown after workup.",
             "[1*]=[2*+].[AlH4-]","[1*][2*].[AlH3]")])
    if key=="hofmann":
        return show("[#6:1]C(=O)[NH2]",[
            ("N-bromination","Hypobromite","The amide nitrogen takes bromine.","[1*]C(=O)N.[O-]Br","[1*]C(=O)NBr.[OH-]"),
            ("Deprotonation","OH⁻","Base removes the second N–H proton.","[1*]C(=O)NBr.[OH-]","[1*]C(=O)[N-]Br.O"),
            ("Rearrangement","N-bromoamide anion","The carbon group migrates to nitrogen as bromide leaves.",
             "[1*]C(=O)[N-]Br","[1*]N=C=O.[Br-]"),
            ("Hydration","Water","Water adds to the isocyanate, giving carbamic acid.","[1*]N=C=O.O","[1*]NC(=O)O"),
            ("Decarboxylation","Carbamic acid","Carbon dioxide is lost, giving an amine with one fewer carbon.",
             "[1*]NC(=O)O","[1*]N.O=C=O")])
    if key=="carbonyl-deoxygenation":
        return show("[C:1]=O",[
            ("Hydrazine addition","N₂H₄","Nitrogen attacks carbonyl carbon. Proton exchange gives a carbinolamine.",
             "[1*]=O.NN","[1*](O)NN"),
            ("Hydrazone formation","Heat","Water leaves and a C=N bond forms.","[1*](O)NN","[1*]=NN.O"),
            ("Deprotonation","OH⁻","Base removes a terminal N–H proton. The carbon-centred resonance contributor is shown.",
             "[1*]=NN.[OH-]","[1*-]N=N.O"),
            ("Carbon protonation","Water","Carbon gains a proton from water.","[1*-]N=N.O","[1*]N=N.[OH-]"),
            ("Nitrogen loss","OH⁻ / heat","Deprotonation allows nitrogen gas to leave.","[1*]N=N.[OH-]","[1*-].N#N.O"),
            ("Proton transfer","Water","Water protonates carbon to give the hydrocarbon.","[1*-].O","[1*].[OH-]")])
    if key in ("amino-acid","acylation"):
        if key=="amino-acid":
            return show("[C:1]Br",[
                ("Ammonia attack","NH₃","Ammonia displaces bromide.","[1*]Br.N","[1*][NH3+].[Br-]"),
                ("Proton transfer","Excess NH₃","A second ammonia accepts a proton. The neutral structural formula is shown.",
                 "[1*][NH3+].N","[1*]N.[NH4+]")])
        return show("[N,O;H1,H2:1]",[
            ("Acyl attack","Acetic anhydride","A lone pair attacks the anhydride carbonyl.",
             "[1*].C(C)(=O)OC(C)=O","[1*+]C(C)([O-])OC(C)=O"),
            ("Acetate loss","Tetrahedral intermediate","The carbonyl reforms and acetate departs.",
             "[1*+]C(C)([O-])OC(C)=O","[1*+]C(C)=O.[O-]C(C)=O"),
            ("Proton transfer","Acetate","Acetate accepts a proton, releasing the acetylated product.",
             "[1*+]C(C)=O.[O-]C(C)=O","[1*]C(C)=O.OC(C)=O")])


    if key in ("arene-nitration","phenol-nitration","benzene-bromination","benzene-chlorination",
               "brominate-para-nitrotoluene","aryl-bromination-directed","benzene-ethylation","named-14","arene-acylation"):
        # One resonance contributor of the arenium ion. Try each symmetry-distinct site.
        ring="[1*]1=[2*][3*]=[4*][5*]=[6*]1"
        frames=[]
        if "nitration" in key:
            electrophile="[N+](=O)=O"
            group="[N+](=O)[O-]"
            frames.append(("Nitronium formation","Nitric acid / acid","Protonation and water loss form the nitrating electrophile. Its concentration depends on the acid mixture.",
                           "[O-][N+](=O)O.[OH3+]","[N+](=O)=O.O.O"))
        elif key in ("benzene-ethylation","named-14","arene-acylation"):
            group={"benzene-ethylation":"CC","named-14":"C(C)C",
                   "arene-acylation":"C(=O)C"}[key]
            electrophile={"benzene-ethylation":"C(Cl)C",
                          "named-14":"C(C)(C)Cl","arene-acylation":"C(=O)(C)Cl"}[key]
        else:
            group="Cl" if key=="benzene-chlorination" else "Br"
            electrophile=group*2
        sigma="[1*]1("+group+")[2*+][3*]=[4*][5*]=[6*]1"
        halide="Cl" if "Cl" in electrophile else "Br"
        counter="" if frames else ".["+halide+"-]"
        # The halide counterion represents the halide bound to the Lewis acid.
        order={}
        if key in ("benzene-ethylation","named-14","arene-acylation"):
            n=group.count("C")+group.count("c")
            order={"C":[0]+list(range(6,6+n))+list(range(1,6))}
        frames.append(("Aromatic attack","NO₂⁺" if frames else "Lewis acid activation",
                       "The ring attacks the electrophile. Aromaticity is temporarily lost. One resonance form is shown."+
                       ("" if frames else " Catalyst coordination to the departing halide is implicit."),
                       ring+"."+electrophile,sigma+counter,order))
        frames.append(("Restore aromaticity","Base","Proton loss restores the aromatic π system.",
                       sigma+(".O" if not counter else counter),
                       "[1*]1("+group+")=[2*][3*]=[4*][5*]=[6*]1"+(".[OH3+]" if not counter else "."+halide)))
        return show("[cH:1]1[c:2][c:3][c:4][c:5][c:6]1",frames)
    if key in ("activated-aryl-amination","activated-aryl-phenol","snar-hydrolysis"):
        hal=next(a.GetSymbol() for a in inputs[0].GetAtoms() if a.GetSymbol() in ("Cl","Br","F"))
        amine=key=="activated-aryl-amination"
        nu="[NH3+]" if amine else "O"
        intermediate="[1*]1("+hal+")("+nu+")[2*-][3*]=[4*][5*]=[6*]1"
        frames=[
            ("Addition to the ring","NH₃" if amine else "OH⁻","The nucleophile attacks the carbon bearing the halogen. The nitro group helps spread the negative charge.",
             "[1*]1("+hal+")=[2*][3*]=[4*][5*]=[6*]1."+("N" if amine else "[OH-]"),intermediate),
            ("Restore aromaticity","Halide departure","The ring reforms its π bond as halide leaves.",
             intermediate,"[1*]1("+nu+")=[2*][3*]=[4*][5*]=[6*]1.["+hal+"-]")]
        if amine:
            frames.append(("Deprotonation","Ammonia","Another ammonia molecule removes a proton.",
                           frames[-1][4].split(".")[0]+".N","[1*]1(N)=[2*][3*]=[4*][5*]=[6*]1.[NH4+]"))
        return show("[c:1]1("+hal+")[c:2][c:3][c:4][c:5][c:6]1",frames)
    if key in ("toluidine-diazotization","substituted-diazonium","small-amine-deamination"):
        frames=[
            ("Nitrosation","Nitrous acid","The amine attacks the nitrosating species. Proton exchanges and water loss are grouped.",
             "[1*]N.ON=O","[1*]NN=O.O",{"O":[1,0]}),
            ("Proton exchange","Solvent relay","Proton transfer gives the diazohydroxide.",
             "[1*]NN=O.O","[1*]N=NO.O"),
            ("Diazonium formation","H₃O⁺","Protonation and water loss give a diazonium ion.",
             "[1*]N=NO.[OH3+]","[1*][N+]#N.O.O")]
        if key=="small-amine-deamination":
            frames.extend(diazo_water())
        return show("[#6:1][NH2]",frames)
    if key in ("diazo-oh","substituted-diazonium-oh"):
        return show("[c:1][N+]#N",diazo_water())
    if key in ("diazo-cn","diazo-cl","tolyl-deamination","tolyl-nitrodediazoniation"):
        transfer={
            "diazo-cn":("CuCN","[C-]#N","C#N"),
            "diazo-cl":("Copper / chloride","[Cl-]","Cl"),
            "tolyl-deamination":("Hydrogen donor","[PH2](=O)O",""),
            "tolyl-nitrodediazoniation":("Nitrite","[O-]N=O","[N+](=O)[O-]")}
        reagent,donor,fragment=transfer[key]
        return show("[c:1][N+]#N",[
            ("Nitrogen loss","Electron transfer","One electron promotes nitrogen loss. The aryl radical is shown without metal ligands.",
             "[1*][N+]#N","[1*:1].N#N",{"electrons":1}),
            ("Radical capture",reagent,"The aryl radical takes up the replacement group. This is net transfer with the redox partner omitted.",
             "[1*:1]."+donor,"[1*]"+fragment+("" if fragment else ".[PH](=O)O"),{"electrons":-1 if fragment else 0})])
    if key=="sidechain-oxidation" and not inputs[0].HasSubstructMatch(Chem.MolFromSmarts("c[CH3]")):
        for query,tail,n in (("[c:1][CH2][CH3]","CC",1),("[c:1][CH2][CH2][CH3]","CCC",2),
                             ("[c:1][CH]([CH3])[CH3]","C(C)C",2)):
            count=6*n+6
            stages=show(query,[
                ("Benzylic oxidation","Permanganate","The carbon next to the ring has an oxidisable hydrogen. The alcohol represents an oxidation level, not an isolated intermediate.",
                 "[1*]"+tail+".O","[1*]C(O)"+tail[1:]+".[H+].[H+]",{"electrons":-2}),
                ("Oxidative cleavage","Excess oxidant and acid workup","The benzylic carbon stays on the ring. Carbon dioxide represents complete oxidation of the remaining side chain. Water balances the net half-reaction.",
                 "[1*]C(O)"+tail[1:]+".O"*(2*n+1),"[1*]C(=O)O"+".O=C=O"*n+".[H+]"*(count-2),{"electrons":2-count})])
            if stages:
                return stages
    if key in ("sidechain-oxidation","bromotoluene-oxidation","activated-mno2"):
        # Redox levels, not a claim that the intermediates accumulate.
        alcohol=("Alcohol oxidation","Oxidant","Two hydrogen equivalents are removed to form a carbonyl. The oxidant takes the electrons.",
                 "[1*]O","[1*]=O.[H+].[H+]",{"electrons":-2})
        if key=="activated-mno2":
            return show("[C:1][OH]",[
                ("Surface binding","MnO₂","The alcohol binds the oxide surface. One Mn–O unit is used as a simplified surface model.",
                 "[1*]O.O=[Mn]=O","[1*]O[Mn](=O)O"),
                ("Carbonyl formation","MnO₂","Removal of hydrogen from carbon releases the carbonyl compound. The reduced surface is schematic.",
                 "[1*]O[Mn](=O)O","[1*]=O.O[Mn]O")])
        return show("[CH3:1]",[
            ("Benzylic oxidation","Permanganate","Follow the oxidation levels of the side chain. Water and protons balance this half-reaction.",
             "[1*].O","[1*]O.[H+].[H+]",{"electrons":-2}),alcohol,
            ("Hydration","Water","Water adds to the aldehyde to give a geminal diol.","[1*]=O.O","[1*](O)O"),
            ("Acid formation","Permanganate / acid workup","Oxidation of the hydrated aldehyde gives the acid after workup.",
             "[1*](O)O","[1*](=O)O.[H+].[H+]",{"electrons":-2})])
    if key=="aldehyde-oxidation":
        return show("[C:1]=O",[
            ("Chlorite addition","Chlorous acid","Buffered chlorite supplies chlorous acid, which adds across the aldehyde carbonyl.",
             "[1*]=O.OCl=O","[1*](O)OCl=O"),
            ("Fragmentation","Chlorite ester","Hydrogen transfer and O–Cl cleavage yield carboxylic acid and hypochlorous acid.",
             "[1*](O)OCl=O","[1*](O)=O.OCl")])
    if key=="aldol-ketone-dehydration":
        return show("[C:1](=O)[C:2][C:3][OH]",[
            ("Protonate the alcohol","Acid","The β hydroxyl group gains a proton, making water a leaving group.",
             "[1*](=O)[2*][3*]O.[OH3+]","[1*](=O)[2*][3*][OH2+].O"),
            ("Dehydration","Heat","Loss of water and removal of an α proton form the conjugated enone. Proton transfers are grouped.",
             "[1*](=O)[2*][3*][OH2+].O","[1*](=O)[2*]=[3*].O.[OH3+]")])
    if key=="aldol-dehydration":
        return show("[C:1](=O)[C:2][C:3][OH]",[
            ("Enolate formation","OH⁻","Base removes an α proton. The carbon-centred enolate contributor is shown.",
             "[1*](=O)[2*][3*]O.[OH-]","[1*](=O)[2*-][3*]O.O"),
            ("Elimination","Heat","The enolate forms a conjugated double bond as hydroxide leaves.",
             "[1*](=O)[2*-][3*]O","[1*](=O)[2*]=[3*].[OH-]")])
    if key=="double-elimination":
        return show("[CH2:1](Br)[C:2]Br",[
            ("First elimination","NH₂⁻","Base removes a β hydrogen as bromide leaves, giving a vinyl bromide.",
             "[1*](Br)[2*]Br.[NH2-]","[1*](Br)=[2*].[Br-].N"),
            ("Second elimination","NH₂⁻","A second elimination forms a triple bond.",
             "[1*](Br)=[2*].[NH2-]","[1*]#[2*].[Br-].N"),
            ("Terminal deprotonation","Excess NaNH₂","Excess base removes the acidic terminal hydrogen.",
             "[1*]#[2*].[NH2-]","[1*-]#[2*].N"),
            ("Workup","Water","Water restores the terminal hydrogen.","[1*-]#[2*].O","[1*]#[2*].[OH-]")])


    if key in ("hydrogen","nickel-hydrogenation"):
        metal="Ni" if key=="nickel-hydrogenation" else "Pd"
        triple=inputs[0].HasSubstructMatch(Chem.MolFromSmarts("C#C"))
        frames=[]
        for bond,reduced in ([("#","="),("=","")] if triple else [("=","")]):
            substrate="[1*]"+bond+"[2*]"
            frames.extend([
                ("Surface activation",metal+" / H₂","Hydrogen splits on the catalyst. One metal symbol represents a patch of surface, not a molecular dihydride.",
                 substrate+".[H][H].["+metal+"]",substrate+".["+metal+"H2]"),
                ("Hydrogen delivery","Surface hydrogen","The two carbons gain hydrogen on the catalyst. The two transfers are grouped.",
                 substrate+".["+metal+"H2]","[1*]"+reduced+"[2*].["+metal+"]")])
        return show("[C:1]"+("#" if triple else "=")+"[C:2]",frames)
    if key in ("homocoupling","secondary-homocoupling","aryl-coupling","named-6","named-7","fluoride-exchange","grignard-formation","suzuki"):
        for x in ("Br","Cl","I"):
            query="[#6:1]"+x
            if not inputs[0].HasSubstructMatch(Chem.MolFromSmarts(query)):
                continue
            if key=="fluoride-exchange":
                result=show(query,[
                    ("Halide substitution","AgF","Fluoride attacks carbon as halide leaves.",
                     "[1*]"+x+".[F-]","[1*]F.["+x+"-]"),
                    ("Precipitation","Ag⁺","Silver traps the halide as a precipitate. One formula unit represents the solid.",
                     "[1*]F.["+x+"-].[Ag+]","[1*]F.[Ag]"+x)])
            elif key=="grignard-formation":
                result=show(query,[
                    ("Electron transfer","Mg","Magnesium supplies an electron. One possible surface pathway is shown as a radical pair.",
                     "[1*]"+x+".[Mg]","[1*:1].[Mg]"+x),
                    ("Organomagnesium formation","Mg / dry ether","The carbon radical combines with the magnesium fragment. Ether oxygen lends electron density to magnesium.",
                     "[1*:1].[Mg]"+x,"[1*][Mg]"+x)])
            elif key=="suzuki":
                result=show([query,"[c:2]B([OH])[OH]"],[
                    ("Oxidative addition","Pd(0)","Palladium inserts into the aryl–halogen bond. Ancillary ligands are omitted.",
                     "[1*]"+x+".[Pd]","[1*][Pd]"+x),
                    ("Base activation","Aqueous base","Hydroxide from aqueous base replaces the halide on palladium.",
                     "[1*][Pd]"+x+".[OH-]","[1*][Pd]O.["+x+"-]"),
                    ("Transmetalation","Boronic acid","The second aryl group transfers from boron to palladium.",
                     "[1*][Pd]O.[2*]B(O)O","[1*][Pd][2*].OB(O)O"),
                    ("Reductive elimination","Diaryl palladium","The aryl groups join and release the palladium catalyst.",
                     "[1*][Pd][2*]","[1*]-[2*].[Pd]")])
            else:
                metal="Cu" if key=="aryl-coupling" else "Na"
                if metal=="Cu":
                    frames=[
                        ("Copper insertion","Cu","A simplified organocopper pathway is shown. Surface coordination is omitted.",
                         "[1*]Br.[2*]Br.[Cu].[Cu]","[1*][Cu].[2*]Br.[Cu]Br",{"Br":[1,0]}),
                        ("Aryl coupling","Organocopper","The aryl groups join and copper bromide is released.",
                         "[1*][Cu].[2*]Br","[1*]-[2*].[Cu]Br")]
                else:
                    frames=[
                        ("Electron transfer","Na","Sodium supplies electrons to two alkyl halides. A radical coupling pathway is illustrated.",
                         "[1*]"+x+".[2*]"+x+".[Na].[Na]","[1*:1].[2*:1].["+x+"-].["+x+"-].[Na+].[Na+]"),
                        ("Coupling","Alkyl radicals","Two carbon radicals form a new carbon–carbon bond.",
                         "[1*:1].[2*:1]","[1*][2*]")]
                result=show([query,"[#6:2]"+x],frames)
            if result:
                return result
    if key=="hvz":
        return show("[C:1]C(=O)O",[
            ("Acyl bromide formation","PBr₃","Bromine replaces the acid hydroxyl group.",
             "[1*]C(=O)O.P(Br)(Br)Br","[1*]C(=O)Br.OP(Br)Br"),
            ("Enolisation","Acid","Proton exchange gives the enol.","[1*]C(=O)Br","[1*]=C(O)Br"),
            ("Bromination","Br₂","Bromination at the α carbon restores the carbonyl.",
             "[1*]=C(O)Br.BrBr","[1*](Br)C(=O)Br.Br",{"Br":[1,0,2]}),
            ("Hydrolysis","Water","Water displaces the acyl bromide.","[1*](Br)C(=O)Br.O","[1*](Br)C(=O)O.Br")])
    if key=="n-formylation":
        return show("[NH2:1]",[
            ("Salt formation","Formic acid","The amine takes a proton from formic acid.",
             "[1*].O=CO","[1*+].O=C[O-]"),
            ("Condensation","Heat","On heating, the salt loses water to form the formamide. Proton transfers are grouped.",
             "[1*+].O=C[O-]","[1*]C=O.O")])
    if key=="formamide-dehydration":
        return show("[N:1]C=O",[
            ("Oxygen activation","POCl₃","Formamide oxygen binds phosphorus, displacing chloride.",
             "[1*]C=O.O=P(Cl)(Cl)Cl","[1*]C=[O+]P(=O)(Cl)Cl.[Cl-]"),
            ("Dehydration","Base","Base removes two protons as the activated oxygen leaves. Ammonia represents proton acceptors.",
             "[1*]C=[O+]P(=O)(Cl)Cl.N.N","[1*+]#[C-].[O-]P(=O)(Cl)Cl.[NH4+].[NH4+]")])
    if key=="amine-methylation":
        stages=[]
        for prefix in ("[1*]","[1*](C)"):
            stages.extend([
                ("Condensation","Formaldehyde / acid","The amine adds to formaldehyde. Proton transfer and dehydration form an iminium ion.",
                 prefix+".C=O.[OH3+]",prefix.replace("*]","*+]")+"=C.O.O"),
                ("Formate reduction","Formate","Formate delivers hydrogen to carbon and releases carbon dioxide.",
                 prefix.replace("*]","*+]")+"=C.O=C[O-]",prefix+"C.O=C=O")])
        return show("[NH2:1]",stages)
    if key=="primary-amide":
        return show("[C:1](=O)O",[
            ("Acyl activation","Carbonyldiimidazole","The acid forms an acyl imidazole. Carbon dioxide and imidazole are released.",
             "[1*](=O)O.O=C(n1ccnc1)n1ccnc1","[1*](=O)n1ccnc1.O=C=O.[nH]1ccnc1",{"C":[0,2,3,4,1,5,6,7]}),
            ("Ammonia attack","NH₃","Ammonia opens the activated carbonyl.",
             "[1*](=O)n1ccnc1.N","[1*]([O-])(n1ccnc1)[NH3+]"),
            ("Amide formation","Proton transfer","The carbonyl reforms. Imidazole leaves and accepts a proton.",
             "[1*]([O-])(n1ccnc1)[NH3+]","[1*](=O)N.[nH]1ccnc1",{"N":[2,0,1]})])
    if key=="phenyl-nitrile-addition":
        return show("[C:1]#N",[
            ("Phenyl addition","Phenylmagnesium bromide","Phenyl attacks nitrile carbon. The nitrogen binds magnesium.",
             "[1*]#N.c1ccccc1[Mg]Br","[1*](=N[Mg]Br)c1ccccc1",{"C":[0,6,1,2,3,4,5]}),
            ("Protonate nitrogen","Water","Workup gives an imine.",
             "[1*](=N[Mg]Br)c1ccccc1.O","[1*](=N)c1ccccc1.O[Mg]Br"),
            ("Imine hydrolysis","Aqueous acid","Water addition and nitrogen loss convert the imine to the ketone.",
             "[1*](=N)c1ccccc1.[OH3+]","[1*](=O)c1ccccc1.[NH4+]")])
    if key=="grignard-carboxylation":
        halogen="Br" if inputs[0].HasSubstructMatch(Chem.MolFromSmarts("[#6]Br")) else "Cl"
        return show("[#6:1]"+halogen,[
            ("Grignard formation","Mg","Magnesium inserts into the carbon–halogen bond.",
             "[1*]"+halogen+".[Mg]","[1*][Mg]"+halogen),
            ("Carbon dioxide capture","CO₂","The carbon bonded to magnesium attacks carbon dioxide. Magnesium binds the carboxylate.",
             "[1*][Mg]"+halogen+".O=C=O","[1*]C(=O)O[Mg]"+halogen),
            ("Acidification","H₃O⁺","Protonation releases the carboxylic acid.",
             "[1*]C(=O)O[Mg]"+halogen+".[OH3+]","[1*]C(=O)O.[Mg+]"+halogen+".O")])


    if key=="carbonyl-cyanohydrin":
        frames=[
            ("Cyanide attack","CN⁻","Cyanide adds to carbonyl carbon. The π electrons move to oxygen.",
             "[1*]=O.[C-]#N","[1*]([O-])C#N"),
            ("Cyanohydrin formation","HCN","The alkoxide takes a proton from HCN, regenerating cyanide.",
             "[1*]([O-])C#N.C#N","[1*](O)C#N.[C-]#N")]
        for label,reagent,action,a,b in hydration()+amide_hydrolysis():
            frames.append((label,reagent,action,a.replace("[1*]","[1*](O)C"),b.replace("[1*]","[1*](O)C")))
        return show("[C:1]=O",frames)
    if key in ("selective-acid-reduction","para-acid-reduction"):
        return show("[C:1](=O)O",[
            ("Borane activation","BH₃","The acid proton and a borane hydride form hydrogen, giving an acyloxyborane.",
             "[1*](=O)O.B","[1*](=O)OB.[H][H]"),
            ("Hydride transfers","Borane","Hydride transfers reduce the carbonyl carbon. Boron speciation is simplified.",
             "[1*](=O)OB.B","[1*]OB.O=B"),
            ("Workup","Water","Hydrolysis releases the primary alcohol.","[1*]OB.O","[1*]O.OB")])
    if key in ("methyl-ketone-cleavage","haloform"):
        stages=[]
        for n in range(3):
            base="[1*](=O)C"+"(I)"*n
            anion="[1*](=O)"+["[CH2-]","[CH-]","[C-]"][n]+"(I)"*n
            stages.extend([
                ("Enolate formation","OH⁻","Base removes an α hydrogen.",base+".[OH-]",anion+".O"),
                ("Iodination "+str(n+1),"I₂","The enolate takes iodine and releases iodide.",anion+".II",base+"I.[I-]")])
        stages.extend([
            ("Acyl cleavage","OH⁻","Addition and collapse release a triiodomethyl anion.",
             "[1*](=O)C(I)(I)I.[OH-]","[1*](=O)O.[C-](I)(I)I"),
            ("Iodoform formation","Proton transfer","The anion accepts a proton, leaving carboxylate.",
             "[1*](=O)O.[C-](I)(I)I","[1*](=O)[O-].C(I)(I)I"),
            ("Acid workup","H₃O⁺","Acidification gives the carboxylic acid.","[1*](=O)[O-].[OH3+]","[1*](=O)O.O")])
        if key=="haloform":
            stages.pop()
            stages[-1]=(*stages[-1][:4],"C(I)(I)I.[1*](=O)[O-]",{"C":[1,0]})
        return show("[C:1](=O)[CH3]",stages)
    if key.startswith("di-nitrile-extension"):
        return show("[C:1]Cl.[C:2]Cl",[
            ("First substitution","CN⁻","The carbon end of cyanide displaces chloride at one end.",
             "[1*]Cl.[2*]Cl.[C-]#N","[1*]C#N.[2*]Cl.[Cl-]",{"C":[0,2,1],"Cl":[1,0]}),
            ("Second substitution","CN⁻","Cyanide displaces the other chloride, adding a second carbon.",
             "[1*]C#N.[2*]Cl.[C-]#N","[1*]C#N.[2*]C#N.[Cl-]")])
    if key=="di-nitrile-reduction":
        return show("[C:1]#N.[C:2]#N",[
            ("Reduce one nitrile","Hydride equivalents","Two hydride transfers and workup are combined for the first end. Aluminium species are omitted.",
             "[1*]#N.[2*]#N.[H-].[H-].[H+].[H+]","[1*]N.[2*]#N"),
            ("Reduce the other nitrile","Hydride equivalents","The second nitrile undergoes the same net reduction. Both ends are reduced before workup.",
             "[1*]N.[2*]#N.[H-].[H-].[H+].[H+]","[1*]N.[2*]N")])
    if key=="diamide":
        return show("[C:1](=O)Cl.[C:2](=O)Cl",[
            ("First acyl substitution","NH₃","Ammonia replaces one acyl chloride. Another ammonia accepts a proton.",
             "[1*](=O)Cl.[2*](=O)Cl.N.N","[1*](=O)N.[2*](=O)Cl.[NH4+].[Cl-]",{"Cl":[1,0]}),
            ("Second acyl substitution","NH₃","The other acyl chloride forms an amide.",
             "[1*](=O)N.[2*](=O)Cl.N.N","[1*](=O)N.[2*](=O)N.[NH4+].[Cl-]")])
    if key=="substituted-diazonium-fluoride":
        return show("[c:1][N+]#N",[
            ("Salt formation","HBF₄","Tetrafluoroborate pairs with the diazonium ion. Water accepts a proton.",
             "[1*][N+]#N.F[B-](F)(F)F.[H+].O","[1*][N+]#N.F[B-](F)(F)F.[OH3+]"),
            ("Thermal decomposition","Heat","Nitrogen leaves and tetrafluoroborate supplies fluoride.",
             "[1*][N+]#N.F[B-](F)(F)F","[1*]F.N#N.B(F)(F)F")])
    if key=="aryl-nitrile":
        return show("[c:1]Br",[
            ("Oxidative addition","Copper cyanide","A simplified copper cycle illustrates C–Br activation. Copper speciation is omitted.",
             "[1*]Br.[Cu]C#N","[1*][Cu](Br)C#N"),
            ("Cyanide transfer","Copper intermediate","The aryl carbon bonds to cyanide carbon, releasing copper bromide.",
             "[1*][Cu](Br)C#N","[1*]C#N.[Cu]Br")])
    if key=="phenol-deoxygenation":
        return show("[c:1]O",[
            ("Zinc oxidation","Zn","Zinc provides two electrons. The half-reactions show net accounting, not a free ion mechanism.",
             "[1*]O.[Zn]","[1*]O.[Zn+2]",{"electrons":-2}),
            ("Oxygen removal","Hot zinc","Oxygen is captured as zinc oxide. Hydrogen replaces oxygen on the ring.",
             "[1*]O.[Zn+2]","[1*].[Zn]=O",{"electrons":2})])
    if key=="cyanoacetic":
        frames=[
            ("Acid–base exchange","Cyanide","The acid transfers a proton to cyanide.",
             "[1*]Br.[2*](=O)O.[C-]#N","[1*]Br.[2*](=O)[O-].C#N"),
            ("Substitution","Additional cyanide","Cyanide displaces bromide at carbon.",
             "[1*]Br.[2*](=O)[O-].[C-]#N","[1*]C#N.[2*](=O)[O-].[Br-]",{"C":[0,2,1]}),
            ("Protonation","Acid workup","Acidification releases the acid.",
             "[1*]C#N.[2*](=O)[O-].[OH3+]","[1*]C#N.[2*](=O)O.O")]
        if inputs[0].HasSubstructMatch(Chem.MolFromSmarts("BrCC(=O)O")):
            def adjacent(s):
                return s.replace("Br.[2*]","(Br)[2*]").replace("C#N.[2*]","(C#N)[2*]")
            frames=[(title,reagent,action,adjacent(a),adjacent(b),*extra)
                    for title,reagent,action,a,b,*extra in frames]
        return show("[C:1]Br.[C:2](=O)[OH]",frames)
    if key=="alicyclic-oxidation":
        if inputs[0].HasSubstructMatch(Chem.MolFromSmarts("C=O")):
            return show("[C:1](=O)@[C:2]",[
                ("Ring opening","Oxidation","This net oxidation-level scheme groups ring cleavage and oxygen transfer. It does not assign an elementary pathway.",
                 "[1*](=O)[2*].O=O","[1*](=O)O.[2*]=O"),
                ("Aldehyde oxidation","Oxidation","The remaining aldehyde end oxidises to a second acid. Water and electrons balance the half-reaction.",
                 "[1*](=O)O.[2*]=O.O","[1*](=O)O.[2*](=O)O.[H+].[H+]",{"electrons":-2})])
        return show("[CH2:1]",[
            ("Autoxidation","O₂","Radical chain steps are grouped into formation of a hydroperoxide.",
             "[1*].O=O","[1*]OO"),
            ("Alcohol formation","Catalyst","This reduction half-reaction follows the alcohol branch. Ketone may form alongside it.",
             "[1*]OO.[H+].[H+]","[1*]O.O",{"electrons":2})])
    if key=="carboxylate":
        return show("[C:1](=O)[OH]",[
            ("Proton transfer","Hydroxide","Hydroxide takes the acidic proton and becomes water.",
             "[1*](=O)O.[OH-]","[1*](=O)[O-].O")])
    if key=="acidify":
        return show("[C:1](=O)[O-]",[
            ("Proton transfer","Hydronium","Carboxylate accepts a proton from hydronium.",
             "[1*](=O)[O-].[OH3+]","[1*](=O)O.O")])
    if key=="acetylene-alkylation":
        return show("[CH2:1]Br",[
            ("Concerted substitution","Acetylide","The acetylide carbon attacks as bromide leaves in a single SN2 step.",
             "[1*]Br.[C-]#C","[1*]C#C.[Br-]")])
    if key=="aldol-acetone":
        if len(inputs)==2:
            return show(["[C;H2,H3:1][C:2]=O","[C:3]=O"],[
                ("Enolate formation","OH⁻","Hydroxide takes an α hydrogen. The carbon-centred contributor is shown.",
                 "[1*][2*]=O.[OH-]","[1*-][2*]=O.O"),
                ("Carbon–carbon bond formation","Ketone","The enolate attacks another ketone molecule.",
                 "[1*-][2*]=O.[3*]=O","[1*]([2*]=O)[3*][O-]"),
                ("Proton transfer","Water","Water protonates the alkoxide.",
                 "[1*]([2*]=O)[3*][O-].O","[1*]([2*]=O)[3*]O.[OH-]")])
        return show("[CH3:1][C:2](=O)[CH3:3]",[
            ("Enolate formation","OH⁻","Base removes a proton adjacent to the ketone.",
             "[1*][2*](=O)[3*].[OH-]","[1*-][2*](=O)[3*].O"),
            ("Carbon–carbon bond formation","Second ketone","The enolate attacks the second carbonyl carbon.",
             "[1*-][2*](=O)[3*].C(C)(C)=O","[1*]([2*](=O)[3*])C(C)(C)[O-]"),
            ("Proton transfer","Water","Water protonates the alkoxide and regenerates hydroxide.",
             "[1*]([2*](=O)[3*])C(C)(C)[O-].O","[1*]([2*](=O)[3*])C(C)(C)O.[OH-]")])
