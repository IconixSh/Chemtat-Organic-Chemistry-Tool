"""Functional-group extensions to the curated, molecule-specific examples.

A scope is an allow-list of heteroatom inventories, plus a local SMARTS
environment. A single optional aromatic halogen is allowed only where noted.
Keep example-only evidence, titles and publications off new predictions.
"""
from functools import lru_cache
from rdkit import Chem
from rdkit.Chem import AllChem


@lru_cache(maxsize=4096)
def profile(smiles):
    mol=Chem.MolFromSmiles(smiles)
    if "." in smiles or any(a.GetNumRadicalElectrons() or a.GetIsotope() or
                           (a.GetFormalCharge() and (a.GetSymbol(),a.GetFormalCharge()) not in (("N",1),("O",-1))) for a in mol.GetAtoms()):
        return None
    if any(a.GetSymbol()=="N" and a.GetFormalCharge() and a.GetTotalNumHs() for a in mol.GetAtoms()):
        return None
    atoms=mol.GetAtoms()
    inventory="".join(sorted(a.GetSymbol() for a in atoms if a.GetAtomicNum()!=6))
    aromatic=sum(a.GetIsAromatic() for a in atoms)
    if aromatic not in (0,6) or any(a.GetIsAromatic() and a.GetAtomicNum()!=6 for a in atoms):
        return None
    # Exclude other unsaturation except where the rule explicitly uses it.
    pi=tuple(sorted(b.GetBondTypeAsDouble() for b in mol.GetBonds()
                    if b.GetBeginAtom().GetAtomicNum()==b.GetEndAtom().GetAtomicNum()==6
                    and not b.GetIsAromatic() and b.GetBondTypeAsDouble()>1))
    halo=[a for a in atoms if a.GetSymbol() in ("F","Cl","Br") and a.GetDegree()==1
          and a.GetNeighbors()[0].GetIsAromatic()]
    simple_ring=aromatic==6 and len(mol.GetRingInfo().AtomRings())==1
    substituents=sum(a.GetIsAromatic() and a.GetDegree()==3 for a in atoms)
    return inventory,pi,aromatic,halo[0].GetSymbol() if len(halo)==1 else None,simple_ring,substituents


def eligible(rule,smiles):
    info=profile(smiles)
    if not info or smiles in rule["examples"]:
        return False
    atoms,pi,aromatic,halo,simple,substituents=info
    if rule.get("oneDirector") and substituents!=1:
        return False
    if rule.get("uniqueBenzylic"):
        mol=Chem.MolFromSmiles(smiles)
        if len(mol.GetSubstructMatches(BENZYLIC))!=1:
            return False
    if rule.get("saturatedRing") and not all(a.IsInRing() for a in Chem.MolFromSmiles(smiles).GetAtoms() if a.GetAtomicNum()==6):
        return False
    if rule.get("arylHalo") and halo and atoms not in rule["scope"]:
        atoms=atoms.replace(halo,"",1)
    return (atoms in rule["scope"] and pi==rule["pi"] and
            (not rule["aliphatic"] or not aromatic) and (not rule["ring"] or simple))


BENZYLIC=Chem.MolFromSmarts("[c][C;X4;!H0]")


def extensions(catalog):
    groups={g["id"]:g for g in catalog}
    result=[]
    def add(keys,scope,probe,title,why,smarts=None,*,pi=(),aryl=False,aliphatic=False,ring=False,self_pair=False,directed=False):
        for key in keys.split():
            group=groups[key]
            base=group["rules"][0]
            pattern=smarts or base["smarts"]
            rxn=AllChem.ReactionFromSmarts(pattern)
            rule=dict(title=title,why=why,smarts=pattern,probe=probe,scope=scope.split("|"),pi=pi,
                      saturatedRing=key in ("alicyclic-oxidation","cyclohexanol-dehydration"),
                      oneDirector=directed,uniqueBenzylic=key in ("sidechain-oxidation","bromotoluene-oxidation","named-26","benzylic-bromination","cumene-process"),
                      arylHalo=aryl,aliphatic=aliphatic,ring=ring,
                      examples=frozenset(r["substrate"] for r in group["rules"] if r.get("substrate")))
            if key in ("named-11a","named-11b","named-39","aldol-acetone","cyanoacetic"):
                rule["reagent"]={"named-11a":"Sulfuric acid and heat","named-11b":"Acid-catalysed ether formation",
                                 "aldol-acetone":"Aqueous hydroxide for ketone aldol addition",
                                 "cyanoacetic":"Cyanide substitution followed by acid workup",
                                 "named-39":"Anodic electrolysis of a carboxylate"}[key]
            if self_pair:
                rule["homocoupling"]=True
            elif "partner" in base:
                rule["partner"]=base["partner"]
            result.append((group,rule,rxn))

    # Oxygen chemistry. Exclude acids, esters, amides and tertiary alcohols.
    alcohol="[C;X4;H1,H2:1][OH:2]"
    carbonyl="[C;X3;!$(C(=O)[!#6]);!$(C(=O)=*):1]"
    add("named-20 named-21 named-22 named-68 named-67","O","CC(O)CC","Oxidise an alcohol",
        "The carbon bearing OH must have a hydrogen. Primary alcohols give aldehydes and secondary alcohols give ketones.",
        alcohol+">>[C:1]=[O:2]",aryl=True)
    add("named-27","O","OC1CCCCC1","Jones oxidation of a secondary alcohol",
        "Chromate ester formation and elimination give a ketone.",aryl=True)
    add("named-27","O","CCCO","Jones oxidation of a primary alcohol",
        "Water hydrates the intermediate aldehyde, allowing oxidation to a carboxylic acid.",
        "[CH2:1][OH:2]>>[C:1](=[O:2])O",aryl=True)
    add("named-31","O","O=Cc1ccccc1","Oxidise an aldehyde with Tollens’ reagent",
        "An aldehyde reduces silver(I) while its carbonyl carbon is oxidised to carboxylate.",aryl=True)
    add("named-45","O","CCC=O","Fehling’s test for an aliphatic aldehyde",
        "An aliphatic aldehyde reduces copper(II) to copper(I) oxide.",aliphatic=True)
    add("named-25","ClO","CCC(=O)Cl","Rosenmund reduction",
        "A moderated palladium catalyst converts the acyl chloride to an aldehyde.")
    add("named-29","O","O=C1CCCCC1","Clemmensen reduction",
        "The acidic metal surface reduces aldehydes and ketones to hydrocarbons.",carbonyl+"=O>>[C:1]")
    for key in ("named-58","named-59","named-73"):
        add(key,"O","CCC=O",groups[key]["rules"][0]["title"],
            "Nitrogen adds to the aldehyde or ketone. Proton transfers and loss of water form C=N.",
            groups[key]["rules"][0]["smarts"].replace("[C:1]=O",carbonyl+"=O"),aryl=True)
    add("methyl-ketone-cleavage","O","CCC(C)=O","Haloform cleavage and acid workup",
        "Three iodinations of the methyl group allow cleavage. Acidification gives the carboxylic acid.",
        "[#6:1][C:2](=[O:3])[CH3]>>[*:1][C:2](=[O:3])O",aryl=True)
    add("hvz","OO","CCCC(=O)O","α-Bromination of a carboxylic acid",
        "An α hydrogen allows enolisation of the acyl bromide before bromination.",
        "[C;X4;!H0:1][C:2](=[O:3])[OH:4]>>Br[C:1][C:2](=[O:3])[OH:4]")
    add("amino-acid","BrOO","CCC(Br)C(=O)O","Amination of an α-bromo acid",
        "Ammonia displaces bromide on the α carbon. Elimination can compete.",
        "[C;X4;H1,H2;$(C(Br)C(=O)O):1]Br.[NH3:2]>>[C:1][NH2:2]")
    add("acylation","N","CCCN","Acetylation of an amine","A primary or secondary amine attacks acetic anhydride.",
        "[N;H1,H2;X3;+0:1].[CH3:2][C:3](=[O:4])OC(=O)C>>[N:1][C:3](=[O:4])[CH3:2]",aryl=True)
    add("acylation","O","CCCO","O-acetylation","The alcohol or phenol oxygen attacks acetic anhydride.",
        "[OH;$(O[#6]):1].[CH3:2][C:3](=[O:4])OC(=O)C>>[O:1][C:3](=[O:4])[CH3:2]",aryl=True)
    add("aldol-dehydration","OO","CCC(O)CC=O","Dehydrate a β-hydroxy aldehyde",
        "Removal of an α hydrogen followed by hydroxide loss gives a conjugated aldehyde.",
        "[OH][C;X4:1][C;X4;!H0:2][CH:3]=[O:4]>>[C:1]=[C:2][CH:3]=[O:4]")
    add("named-23","","C#CCC","Hydrate a terminal alkyne","Markovnikov hydration gives an enol that tautomerises to a methyl ketone.",
        "[C;H0:1]#[CH:2]>>[C:1](=O)[CH3:2]",pi=(3,))
    add("named-35","","C1=CCCCC1","Dihydroxylate an alkene","A cyclic manganese ester hydrolyses to a vicinal diol.",pi=(2,))
    add("named-76","BrBr","CCC(Br)CBr","Zinc dehalogenation","Zinc removes two neighbouring bromines to give an alkene.",
        "Br[C;X4:1][C;X4:2]Br>>[C:1]=[C:2]")
    add("double-elimination","BrBr","CCC(Br)CBr","Double dehydrohalogenation",
        "Successive eliminations can give a terminal alkyne after workup. Other eliminations may compete.",
        "Br[CH2:1][CH:2]Br>>[CH:1]#[C:2]")
    add("named-11a","O","CCCO","Dehydrate a primary alcohol","Protonation turns OH into a water leaving group. The neighbouring carbon must have a hydrogen.",
        "[C;X4;H2,H3:1][CH2:2][OH]>>[C:1]=[CH2:2]",aliphatic=True)
    add("secondary-dehydration","O","CC(O)CC","Dehydrate a secondary alcohol",
        "Water loss and β-deprotonation can give different alkene positions. The more substituted alkene is often favoured.",
        "[CH;X4;!R;!$(C[C;X4;H0,H1]):1]([OH])[C;X4;!H0:2]>>[C:1]=[C:2]",aliphatic=True)
    add("cyclohexanol-dehydration","O","OC1CCCC1","Dehydrate a cyclic secondary alcohol",
        "A ring β hydrogen is lost after water leaves. This rule covers unbranched five- to eight-membered rings.",
        "[CH;R1;r5,r6,r7,r8:1]([OH])@[CH2;R1:2]>>[C:1]=[C:2]",aliphatic=True)
    add("named-55","Br","CCC(Br)(C)C","Hydrolysis of a tertiary bromide",
        "Ionisation produces a tertiary carbocation. Water capture competes with elimination.",
        "[C;X4;H0;!R:1]Br>>[C:1]O")
    add("named-66","O","CCC(O)(C)C","Lucas substitution","A tertiary alcohol loses water and chloride traps the carbocation.",
        "[C;X4;H0;!R:1][OH]>>[C:1]Cl")
    add("named-71","O","COc1ccc(C)cc1","Cleave an aryl methyl ether",
        "Iodide attacks methyl carbon after protonation. The aryl–oxygen bond stays intact.",aryl=True)
    # Nitrogen chemistry
    add("named-42 named-49","N","CCCC#N","Partial reduction of a nitrile",
        "Controlled reduction and hydrolysis of an imine equivalent give the aldehyde.",aryl=True)
    add("phenyl-nitrile-addition","N","CCC#N","Add phenyl to a nitrile","Phenyl adds at nitrile carbon. Acidic hydrolysis yields the ketone.")
    add("n-formylation","N","CCCN","Formylate a primary amine","The formate salt can lose water on heating to give a formamide.",aryl=True)
    add("formamide-dehydration","NO","CCCNC=O","Form an isocyanide","An N-substituted formamide can lose water on activation.",aryl=True)
    add("formamide-reduction","NO","CCCNC=O","Reduce an N-substituted formamide","Hydride reduction replaces the carbonyl oxygen with two hydrogens.")
    add("nitroalkane-reduction","NOO","CC[N+](=O)[O-]","Reduce a nitroalkane","Catalytic hydrogenation reduces the nitro group to an amine.")
    add("named-40","N","CCCN","Carbylamine reaction","A primary amine reacts with dichlorocarbene and loses hydrogen chloride equivalents.",
        "[NH2;X3;+0:1]>>[N+:1]#[C-]",aryl=True)
    add("named-46","N","CCCN","Hinsberg reaction","A primary amine attacks the sulfonyl chloride and gives a sulfonamide after workup.",aryl=True)
    for key,fragment in (("named-43","N"),("nitrite-substitution","[N+](=O)[O-]")):
        add(key,"Br","CCCCBr","Substitute a primary bromide",
            "A primary carbon permits backside attack and loss of bromide.",
            "[CH2;!$(C[C;X4;H0]):1]Br>>[CH2:1]"+fragment)
    add("di-nitrile-extension","ClCl","ClCCCCCCl","Substitute both terminal chlorides","Two cyanide substitutions extend both ends of the chain.",
        "(Cl[CH2;!$(C[C;X4;H0]):1].[CH2;!$(C[C;X4;H0]):2]Cl)>>(N#C[CH2:1].[CH2:2]C#N)")
    add("di-nitrile-reduction","NN","N#CCCCC#N","Reduce both nitriles","Hydride and water convert each nitrile end to a primary amine.",
        "([C:1]#N.[C:2]#N)>>([CH2:1]N.[CH2:2]N)")
    add("diamide","ClClOO","ClC(=O)CCC(=O)Cl","Amidate two acyl chlorides","Ammonia substitutes both acyl chlorides.",
        "([C:1](=O)Cl.[C:2](=O)Cl)>>([C:1](=O)N.[C:2](=O)N)")

    add("diazotization substituted-diazonium toluidine-diazotization","N|NNOO|NOO","Nc1ccc(F)cc1",
        "Diazotise a primary aromatic amine","Cold nitrous acid converts an aryl amine to a diazonium ion.",aryl=True,ring=True)
    for keys,fragment in (("diazo-cl named-1","Cl"),("diazo-oh substituted-diazonium-oh","O"),
                          ("diazo-cn","C#N"),("diazo-h tolyl-deamination",""),
                          ("aryl-fluoride substituted-diazonium-fluoride","F"),
                          ("tolyl-nitrodediazoniation","[N+](=O)[O-]")):
        add(keys,"NN|NNNOO|NNOO","N#[N+]c1ccc(F)cc1","Replace an aryl diazonium group",
            "Loss of nitrogen gas enables replacement at the original diazonium carbon.",
            "[c:1][N+]#N>>"+("[c:1]"+fragment if fragment else "[cH:1]"),aryl=True,ring=True)
    add("aryl-nitrile","Br","Cc1ccc(Br)cc1","Cyanation of an aryl bromide","Copper-mediated substitution replaces aryl bromide with nitrile.",ring=True)
    add("aryl-nitrile-hydrolysis","N|NNOO","N#Cc1ccc(C)cc1","Hydrolyse an aromatic nitrile","Hydration gives an amide before acid hydrolysis.",
        "[C;$(C-c):1]#N>>[C:1](=O)O",aryl=True,ring=True)
    add("cyanoacid-hydrolysis","NOO","N#CCCC(=O)O","Hydrolyse a cyano acid","The nitrile becomes a second acid group.",
        "[C;$(C-CCCCC(=O)O),$(C-CCCC(=O)O),$(C-CCC(=O)O),$(C-CC(=O)O):1]#N>>[C:1](=O)O")
    add("phenol-deoxygenation","O","Cc1ccc(O)cc1","Remove phenolic oxygen","Heated zinc removes the phenolic oxygen.",
        "[c:1][OH]>>[cH:1]",ring=True)
    add("sidechain-oxidation bromotoluene-oxidation","|NOO|OO","Cc1ccc(F)cc1","Oxidise a benzylic methyl group",
        "A benzylic hydrogen permits oxidation of the methyl group to a carboxylic acid.",aryl=True,ring=True)
    add("named-26","", "Cc1ccc(F)cc1","Étard oxidation","Benzylic oxidation and hydrolysis give an aromatic aldehyde.",aryl=True,ring=True)
    add("benzylic-bromination","","Cc1ccc(F)cc1","Benzylic bromination","Resonance stabilises the benzylic radical.",aryl=True,ring=True)
    add("alkane-bromination","","CCC","Radical bromination","Hydrogen abstraction gives a radical. Different carbon sites may compete; more substituted radicals are usually favoured.",
        "[C;X4;!H0:1]>>[C:1]Br",aliphatic=True)
    add("grignard-carboxylation","Br|Cl","CCCBr","Carboxylate a Grignard reagent",
        "Magnesium insertion, carbon dioxide capture and acid workup add one carbon.",
        "[#6;!$([C;H0]):1][Cl,Br].[O:2]=[C:3]=[O:4]>>[*:1][C:3](=[O:2])[OH:4]")
    add("aryl-coupling named-6","Br","Cc1ccc(Br)cc1","Couple aryl bromides","Two aryl fragments couple at the carbons originally bearing bromine.",
        "[c:1]Br.[c:2]Br>>[c:1]-[c:2]",self_pair=True,ring=True)
    add("secondary-homocoupling","Cl","CCC(Cl)CC","Wurtz coupling of secondary chlorides",
        "Coupling is possible, but elimination may be a major competing reaction.",self_pair=True,aliphatic=True)
    # Only a single director on an isolated benzene ring. No ranking of
    # ortho versus para yields and no arbitrary substitution on deactivated rings.
    for key,fragment in (("arene-nitration","[N+](=O)[O-]"),("benzene-bromination","Br"),("benzene-chlorination","Cl")):
        for position in ("c:c","c:c:c:c"):
            query="[cH;$("+position+"-[C;X4]),$(" +position+"-[F,Cl,Br]):1]"
            pattern=query+(".[Cl:2]Cl>>[c:1][Cl:2]" if fragment=="Cl" else ">>[c:1]"+fragment)
            add(key,"|Cl|Br|F","CCc1ccccc1","Electrophilic aromatic substitution",
                "A single alkyl group or halogen directs substitution towards ortho and para positions. Both may form.",
                pattern,ring=True,directed=True)
    for keys,fragment in (("activated-aryl-amination","N"),("activated-aryl-phenol snar-hydrolysis","O")):
        site="[c;$(c:c-[N+](=O)[O-]),$(c:c:c:c-[N+](=O)[O-]):1][Cl,Br,F]"
        add(keys,"BrNOO|ClNOO|FNOO","Cc1cc(Cl)ccc1[N+](=O)[O-]","Nucleophilic aromatic substitution",
            "An ortho or para nitro group stabilises the addition intermediate. A meta nitro group alone is insufficient.",
            site+(".[NH3:2]>>[c:1][NH2:2]" if fragment=="N" else ">>[c:1]O"),ring=True)
    add("named-85","ClO","CCC(=O)Cl","Acyl substitution with a methyl donor",
        "Methyl transfer and chloride departure give a ketone.")
    add("named-11b","O","CCCO","Form a symmetrical ether",
        "A second primary alcohol attacks the protonated alcohol. Elimination can compete.",
        "[CH2;!$(C[C;X4;H0]):1][OH].[CH2:2][OH:3]>>[CH2:1][O:3][CH2:2]",self_pair=True,aliphatic=True)
    add("named-39","OO","CCC(=O)[O-]","Kolbe electrolysis",
        "Two carboxylate ions lose carbon dioxide. Coupling of the two radicals can form a symmetrical alkane.",
        "[C;X4;H2,H3:1]C(=O)[O-].[C;X4;H2,H3:2]C(=O)[O-]>>[C:1][C:2]",aliphatic=True,self_pair=True)
    add("named-37","O","Cc1ccc(C=O)cc1","Cannizzaro disproportionation",
        "Two non-enolisable aldehydes give an alcohol and carboxylate. The route follows the alcohol.",
        "[c:1][CH:2]=[O:3].[c][CH]=O>>[c:1][CH2:2][OH:3]",aryl=True,ring=True,self_pair=True)
    add("aldol-addition","O","CCC=O","Aldol addition",
        "The enolate of one aldehyde attacks a second molecule. Dehydration may follow.",
        "[C;X4;H2,H3:1][CH:2]=[O:3].[CH:4]=[O:5]>>[C:1]([CH:2]=[O:3])[C:4][OH:5]",self_pair=True)
    add("acetophenone-aldol","O","Cc1ccc(C=O)cc1","Crossed aldol condensation",
        "Ethanal supplies the enolate. The aromatic aldehyde has no α hydrogen. Ethanal self-condensation can compete.",aryl=True,ring=True)
    add("phenyl-grignard","Br","Cc1ccc(Br)cc1","Add an aryl Grignard reagent to ethanal",
        "Magnesium inserts into the aryl bromide. The aryl group attacks ethanal before aqueous workup.",
        "[c:1]Br.[CH3:2][CH:3]=[O:4]>>[c:1][CH:3]([OH:4])[CH3:2]",ring=True)
    add("named-7","Br","Cc1ccc(Br)cc1","Mixed Wurtz–Fittig coupling",
        "The aryl fragment may couple with ethyl bromide. Self-coupled products can also form.",ring=True)
    add("named-47","NN|NNNOO","N#[N+]c1ccc(F)cc1","Azo coupling",
        "Phenoxide activates the para carbon towards the terminal nitrogen of the diazonium ion.",aryl=True,ring=True)
    add("named-53","O","CCOc1ccccc1","Bromination of an alkoxybenzene",
        "The alkoxy group directs bromination to ortho and para sites. This branch follows the less crowded para position.",
        "[cH;$(c:c:c:c-O-[C;X4]):1]>>[c:1]Br",ring=True,directed=True)
    add("named-50","O","CCC(=O)c1ccccc1","Nitration of an aromatic carbonyl compound",
        "A directly attached carbonyl group withdraws electron density and directs substitution meta.",
        "[cH;$(c:c:c-C=O):1]>>[c:1][N+](=O)[O-]",ring=True,directed=True)
    add("aryl-bromination-directed","O|OO","O=C(O)c1ccccc1","Meta bromination",
        "The carbonyl group deactivates the ring. Bromination favours meta substitution and can require forcing conditions.",
        "[cH;$(c:c:c-C=O):1]>>[c:1]Br",ring=True,directed=True)
    for position in ("c:c","c:c:c:c"):
        for key,partner,fragment in (("benzene-ethylation","[CH2:2]([CH3:3])Cl","[CH2:2][CH3:3]"),
                                     ("named-14","[CH:2]Cl","[CH:2]"),
                                     ("arene-acylation","[CH3:2][C:3](=[O:4])Cl","[C:3](=[O:4])[CH3:2]")):
            add(key,"","Cc1ccccc1","Friedel–Crafts substitution",
                "An alkyl substituent directs electrophilic attack ortho and para. Steric crowding can favour para attack.",
                "[cH;$("+position+"-[C;X4]):1]."+partner+">>[c:1]"+fragment,ring=True,directed=True)
        add("phenol-nitration","O","Cc1ccccc1O","Phenol nitration",
            "OH strongly activates available ortho and para sites. Further substitution can compete.",
            "[cH;$("+position+"-[OH]):1].[N+:2](=[O:3])([O-:4])O>>[c:1][N+:2](=[O:3])[O-:4]",ring=True)
    add("para-acid-reduction selective-acid-reduction","OO|NOOOO","CCC(=O)O","Borane reduction of a carboxylic acid",
        "Borane reacts with the acid group. Hydrolysis releases a primary alcohol. Selectivity can depend on conditions.",aryl=True)
    add("benzoylation","ClO","CCC(=O)Cl","Acylate benzene","The acyl chloride supplies an electrophile for benzene substitution. Unbranched acyl donors without other functional groups are modelled.",
        "[C;$(C-[#6]):1](=[O:2])Cl.[cH:3]>>[C:1](=[O:2])[c:3]",aliphatic=True)
    add("aldol-acetone","O","CCC(C)=O","Ketone self-aldol addition",
        "One ketone forms an enolate that attacks a second molecule. Different α positions can give different products and dehydration may compete.",
        "[C;X4;H2,H3:1][C;H0:2](=[O:3]).[C;H0:4]=[O:5]>>[C:1]([C:2]=[O:3])[C:4][OH:5]",self_pair=True)
    add("aldol-ketone-dehydration","OO","CC(=O)CC(O)CC","Dehydrate a β-hydroxy ketone",
        "Loss of water can give an alkene conjugated with the ketone.",
        "[C;H0:1](=[O:2])[C;X4;!H0:3][C;X4:4][OH]>>[C:1](=[O:2])[C:3]=[C:4]")
    add("named-57","","C1=CCCCC1","Allylic bromination",
        "Hydrogen abstraction gives a resonance-stabilised allylic radical. This branch follows bromination at the abstraction site; resonance can give other products.",
        "[C;X4;!H0;$(CC=C):1]>>Br[C:1]",pi=(2,),aliphatic=True)
    add("named-38","OO","CCCC(=O)[O-]","Soda-lime decarboxylation",
        "Loss of the carboxylate carbon gives the hydrocarbon with one fewer carbon.",
        "[C;X4:1]C(=O)[O-]>>[C:1]",aliphatic=True)
    add("cyanoacetic","BrOO","BrCCC(=O)O","Substitute a primary bromo acid",
        "Cyanide displaces bromide before acidification. Competing elimination or ring closure is possible.",
        "Br[CH2;$(CCC(=O)[OH]),$(CCCC(=O)[OH]):1].[C-:2]#[N:3]>>[CH2:1][C;+0:2]#[N:3]")
    add("haloform","O","CCC(C)=O","Iodoform formation",
        "A methyl ketone cleaves to iodoform and a carboxylate. This branch follows iodoform.",
        "[CH3:1]C(=O)[#6]>>I[CH:1](I)I",aryl=True)
    add("kolbe-schmitt","O","Cc1ccc(O)cc1","Ortho carboxylation of a phenol",
        "The phenoxide activates a free ortho position. Other positions can compete.",
        "[cH;$(c:c-[OH]):1].[O:2]=[C:3]=[O:4]>>[c:1][C:3](=[O:2])[OH:4]",ring=True)
    add("reimer-tiemann","O","Cc1ccc(O)cc1","Ortho formylation of a phenol",
        "Phenoxide directs dichlorocarbene to an available ortho site. Para substitution can compete.",
        "[cH;$(c:c-[OH]):1].[CH:2](Cl)(Cl)Cl>>[c:1][CH:2]=O",ring=True)
    add("arene-formylation","","Cc1ccccc1","Formylate an alkylbenzene",
        "The alkyl group activates the ring. This branch follows substitution at a free para carbon.",
        "[cH;$(c:c:c:c-[C;X4]):1].[C-:2]#[O+:3]>>[c:1][CH;+0:2]=[O;+0:3]",ring=True,directed=True)
    add("named-69","OO","Cc1cc(O)ccc1O","Oxidise a hydroquinone",
        "Two proton and electron losses give the para quinone.",
        "[OH:1][c:2]1[c:3][c:4][c:5]([OH:6])[c:7][c:8]1>>[O:1]=[C:2]1[C:3]=[C:4][C:5](=[O:6])[C:7]=[C:8]1",ring=True)
    add("acid-chloride","OOOO","OC(=O)CCCC(=O)O","Convert both carboxyl groups to acyl chlorides",
        "Both acid groups can be activated with sufficient thionyl chloride.",
        "([C;$(C-[#6]):1](=O)[OH].[C;$(C-[#6]):2](=O)[OH])>>([C:1](=O)Cl.[C:2](=O)Cl)")
    add("ethylene-dibromide","","C=CCC","Bromine addition","The bromonium bridge opens to a vicinal dibromide.",
        "[C:1]=[C:2].[Br:3][Br:4]>>[C:1]([Br:3])[C:2][Br:4]",pi=(2,))
    add("alicyclic-oxidation","","C1CCCC1","Oxidise a cycloalkane",
        "Catalytic oxidation can give a mixture. The animation follows the alcohol branch.",
        "[CH2;R1;r5,r7,r8:1]>>[CH:1]O",aliphatic=True)
    add("brominate-para-nitrotoluene","NOO","CCc1ccc([N+](=O)[O-])cc1","Brominate a para-nitroalkylbenzene",
        "The alkyl group directs ortho and nitro directs meta to the same sites.",
        "[cH;$(c:c(-[C;X4]):c:c:c-[N+](=O)[O-]):1]>>[c:1]Br",ring=True)
    add("cumene-process","","CC(C)c1ccc(F)cc1","Oxidise and cleave an isopropylbenzene",
        "Oxidation at the benzylic hydrogen forms a hydroperoxide. Acid promotes aryl migration and cleavage.",
        aryl=True,ring=True,directed=False)
    for key,x,scope in (("named-52","OH","O"),("aniline-bromination","NH2","N")):
        for pos,start in ((1,"Cc1ccccc1"),(2,"Cc1cccc({})c1"),(3,"Cc1ccc({})cc1")):
            atom="O" if x=="OH" else "N"
            probe=start+atom if pos==1 else start.format(atom)
            lhs="[c:1]1(["+x+":7])"
            rhs="[c:1]1([*:7])"
            for i in range(1,6):
                lhs+=("[c;$(c-[C;X4]):" if i==pos else "[cH:")+str(i+1)+"]"
                rhs+="[c:"+str(i+1)+"]"+("(Br)" if i in (1,3,5) and i!=pos else "")
            add(key,scope,probe,"Brominate the activated ring",
                "Excess bromine can replace the remaining ortho and para hydrogens. Partial bromination can also occur.",
                lhs+"1>>"+rhs+"1",ring=True)
    add("named-84","ClCl","CCC(Cl)Cl","Exchange geminal chlorides for fluorides",
        "Successive halogen exchanges can replace two chlorines on the same carbon. Partial exchange is possible.",aliphatic=True)
    add("small-amine-deamination","N","NCc1ccccc1","Deaminate a benzylamine",
        "Loss of nitrogen gives a resonance-stabilised benzylic site that water can capture. Other products may compete.",
        "[CH2;$(C-c):1][NH2]>>[CH2:1]O",aryl=True,ring=True)
    # The side-chain carbon next to the ring survives. Extra carbons are
    # accounted for as CO2 in the idealised complete oxidation limit.
    for tail,probe in (("[CH2:2][CH3]","CCc1ccccc1"),("[CH2:2][CH2][CH3]","CCCc1ccccc1"),
                       ("[CH:2]([CH3])[CH3]","CC(C)c1ccccc1")):
        add("sidechain-oxidation","|NOO|OO",probe,"Oxidise an alkyl side chain",
            "Oxidative cleavage requires a benzylic hydrogen. The benzylic carbon becomes the acid carbon.",
            "[c:1]"+tail+">>[c:1][C:2](=O)O",aryl=True,ring=True)
    return result
