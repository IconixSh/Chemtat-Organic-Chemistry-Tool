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
    stage("carboxylate","Aqueous hydroxide","OH⁻ / H₂O","Neutralise the acid",
          "Hydroxide removes the acidic proton. The product is a carboxylate until acidification.",
          "[C:1](=[O:2])[OH:3]>>[C:1](=[O:2])[O-:3]"),
    stage("saponification","Aqueous hydroxide","OH⁻ / H₂O","Hydrolyse the ester",
          "Hydroxide cleaves the ester. Follow the carboxylate fragment here. Acidify in a separate step to obtain the free acid.",
          "[C;$(C-[#6]),H1:1](=[O:2])!@O[C;X4].[OH-:3]>>[C:1](=[O:2])[O-:3]",partner="[OH-]"),
    stage("acidify","Acidification","H⁺","Protonate the carboxylate",
          "The carboxylate accepts a proton to give the carboxylic acid.",
          "[C:1](=[O:2])[O-:3]>>[C:1](=[O:2])[OH;+0:3]"),
    stage("acid-ester-hydrolysis","Heat with dilute acid","H₃O⁺ / Δ","Hydrolyse the ester",
          "Acid catalyses hydrolysis in excess water. Follow the acid fragment as the alcohol leaves.",
          "[C;$(C-[#6]),H1:1](=[O:2])!@O[C;X4].[OH2:3]>>[C:1](=[O:2])[OH:3]",partner="O"),
    stage("dichromate-aldehyde","Acidified potassium dichromate","K₂Cr₂O₇ / H⁺",
          "Oxidise the aldehyde to a carboxylic acid",
          "In aqueous acid the aldehyde reacts with water. Dichromate oxidises the hydrated aldehyde to the acid.",
          "[CH:1](=[O:2])[#6:3]>>[C:1](=[O:2])([OH])[#6:3]",elements=[8]),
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
