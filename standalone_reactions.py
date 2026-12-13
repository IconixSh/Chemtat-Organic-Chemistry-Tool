"""Standalone operations available in the forward reaction workspace."""
from rdkit.Chem import AllChem


def stage(key, reagent, formula, title, why, smarts, **options):
    group=dict(id=key,reagent=reagent,reagentFormula=formula,why=why)
    return group,dict(title=title,**options),AllChem.ReactionFromSmarts(smarts)


def grignard_addition(key, reagent, formula, first, second, partner):
    return stage(key,reagent,formula,"Form a magnesium alkoxide",
                 "The organomagnesium carbon adds to the carbonyl carbon. The oxygen remains bound to magnesium until protonation.",
                 first+"."+second+">>[*:1][C:4]([O:5][Mg:2][*:3])",partner=partner)


organomagnesium="[#6:1][Mg:2][Cl,Br,I:3]"
carbonyl="[C;!$([C](=O)[!#6]):4]=[O:5]"
STANDALONE=[
    stage("water-stage","Aqueous workup","H₂O","Protonate the magnesium alkoxide",
          "The alkoxide oxygen gains a proton during workup, releasing the alcohol.",
          "[O:1]([#6:2])[Mg][Cl,Br,I]>>[OH:1][*:2]"),
    stage("water-stage","Aqueous workup","H₂O","Quench the Grignard reagent",
          "Water protonates the organomagnesium carbon, giving the hydrocarbon.",
          "[#6:1][Mg][Cl,Br,I]>>[*:1]"),
]
for key,name,formula,partner in [
        ("ethanal-stage","Acetaldehyde (ethanal)","CH₃CHO","CC=O"),
        ("methanal-stage","Formaldehyde (methanal)","HCHO","C=O")]:
    STANDALONE.append(grignard_addition(key,name,formula,organomagnesium,carbonyl,partner))
for key,name,formula,partner in [
        ("phenyl-stage","Phenylmagnesium bromide","C₆H₅MgBr","Br[Mg]c1ccccc1"),
        ("methyl-stage","Methylmagnesium bromide","CH₃MgBr","C[Mg]Br"),
        ("ethyl-stage","Ethylmagnesium bromide","C₂H₅MgBr","CC[Mg]Br")]:
    STANDALONE.append(grignard_addition(key,name,formula,carbonyl,organomagnesium,partner))
