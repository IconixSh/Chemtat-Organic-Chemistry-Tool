"""Public planner checks on molecules distinct from the scope audit fixtures."""
import unittest

from rdkit import Chem
from audit_synthesis import validate
from route_planner import plan, possible


def products(key, substrate):
    return {goal for goal,*_ in possible(Chem.MolFromSmiles(substrate),None,{key})}


class SubstrateScopeTests(unittest.TestCase):
    def test_different_scaffolds(self):
        cases=[
            ("named-22","CC(C)CO","CC(C)C=O"),
            ("named-27","CC(C)CO","CC(C)C(=O)O"),
            ("named-25","CCCC(=O)Cl","CCCC=O"),
            ("named-58","O=C1CCCCC1","ON=C1CCCCC1"),
            ("named-42","N#Cc1ccccc1","O=Cc1ccccc1"),
            ("named-43","CCCCCBr","CCCCCN"),
            ("named-23","C#CCCC","CCCC(C)=O"),
            ("named-35","CC=CCC","CC(O)C(O)CC"),
            ("named-76","CC(Br)C(Br)C","CC=CC"),
            ("named-11b","CCCCO","CCCCOCCCC"),
            ("alkane-bromination","C1CCCCC1","BrC1CCCCC1"),
            ("grignard-carboxylation","CC(C)CBr","CC(C)CC(=O)O"),
            ("amino-acid","CCCC(Br)C(=O)O","CCCC(N)C(=O)O"),
            ("hvz","CC(C)C(=O)O","CC(C)(Br)C(=O)O"),
            ("aryl-nitrile","Brc1ccc(CC)cc1","N#Cc1ccc(CC)cc1"),
            ("diazotization","Nc1ccc(Cl)cc1","N#[N+]c1ccc(Cl)cc1"),
            ("diazo-oh","N#[N+]c1ccc(Cl)cc1","Oc1ccc(Cl)cc1"),
            ("activated-aryl-amination","Fc1ccc([N+](=O)[O-])cc1","Nc1ccc([N+](=O)[O-])cc1"),
            ("kolbe-schmitt","CCc1ccc(O)cc1","CCc1ccc(O)c(C(=O)O)c1"),
            ("sidechain-oxidation","CCc1ccc(Cl)cc1","O=C(O)c1ccc(Cl)cc1"),
            ("named-69","CCc1cc(O)ccc1O","CCC1=CC(=O)C=CC1=O"),
        ]
        for key,start,goal in cases:
            with self.subTest(key=key,start=start):
                result=plan(dict(mode="forward",reactant=start,condition=key))
                step=next(s for s in result["outcomes"] if s["product"]==Chem.CanonSmiles(goal))
                self.assertGreater(len(step.get("stages",[])),1)
                validate(step)
                starts={p.get("structure") for s in step["stages"] for p in s["model"]["participants"]}
                self.assertIn(Chem.CanonSmiles(start),starts)

    def test_rejections(self):
        for key,start in [
            ("named-22","CC(C)(C)O"),("named-22","Oc1ccccc1"),
            ("named-45","O=Cc1ccccc1"),("named-31","CCC(C)=O"),
            ("named-58","CCOC(=O)C"),("named-58","CC(N)=O"),
            ("named-43","CC(Br)CC"),("named-43","CC(C)(C)CBr"),
            ("named-23","CC#CC"),("named-35","C=CC=C"),
            ("hvz","CC(C)(C)C(=O)O"),("amino-acid","BrCCC(=O)O"),
            ("sidechain-oxidation","CC(C)(C)c1ccccc1"),
            ("sidechain-oxidation","Cc1ccc(C)cc1"),
            ("grignard-carboxylation","OCCBr"),("grignard-carboxylation","CC(Br)C=O"),
            ("aldol-addition","O=Cc1ccccc1"),("diazotization","CNc1ccccc1"),
            ("activated-aryl-amination","Fc1cccc([N+](=O)[O-])c1"),
            ("activated-aryl-amination","Clc1ccccc1"),
            ("arene-acylation","O=[N+]([O-])c1ccccc1"),
            ("arene-acylation","Nc1ccccc1"),("nitroalkane-reduction","O=[N+]([O-])c1ccccc1"),
        ]:
            with self.subTest(key=key,start=start):
                self.assertFalse(products(key,start))

    def test_directors(self):
        self.assertEqual(products("arene-nitration","CCc1ccccc1"),
                         {Chem.CanonSmiles(x) for x in ("CCc1ccccc1[N+](=O)[O-]","CCc1ccc([N+](=O)[O-])cc1")})

    def test_route_and_method(self):
        for mode in ("routes","check-method"):
            with self.subTest(mode=mode):
                result=plan(dict(mode=mode,reactant="CCCCO",target="CCCC=O",depth=1,
                                 reagents=["named-22"],groups=[["named-22"]]))
                step=result["steps" if mode=="routes" else "outcomes"][0]
                self.assertEqual(step["product"],"CCCC=O")
                self.assertEqual(len(step["stages"]),2)
