"""Representative A-level routes. Each row is start, target and optional coupling partner."""
import math
import unittest

from rdkit import Chem
from route_planner import plan, possible


CASES = """CCBr CCN
CCCCl CCCN
CC#N CCN
CCC#N CCCN
N#Cc1ccccc1 NCc1ccccc1
CCO CCCl
CC(C)O CC(C)Br
CC(=O)O CC(=O)Cl
CCC(=O)O CCC(=O)Cl
CC(=O)Cl CC(=O)O
CC(=O)Cl CC(N)=O
CC(=O)Cl CCOC(C)=O CCO
CC(=O)Cl CNC(C)=O CN
CC(=O)Cl CC(=O)Nc1ccccc1 Nc1ccccc1
CC(=O)OC(C)=O CC(=O)O
CC(=O)OC(C)=O CCOC(C)=O CCO
CC(=O)OC(C)=O CC(N)=O
CC(N)=O CC(=O)O
CC(N)=O CCN
CC=O CC(O)C#N
CC(C)=O CC(C)(O)C#N
CCO CC(=O)O
CCO C=C
C=C CCO
C=C OCCO
CC=C CC(O)CO
C1=CCCCC1 OC1CCCCC1
C1=CCCCC1 BrC1CCCCC1
C1=CCCCC1 BrC1CCCCC1Br
OC1CCCCC1 O=C1CCCCC1
Oc1ccccc1 Oc1c(Br)cc(Br)cc1Br
Oc1ccccc1 O=[N+]([O-])c1ccc(O)cc1
c1ccccc1 Clc1ccccc1
c1ccccc1 CCc1ccccc1
Cc1ccccc1 O=C(O)c1ccccc1
Brc1ccccc1 Oc1ccccc1
O=[N+]([O-])c1ccccc1 Nc1ccccc1
CC(=O)O CCOC(C)=O CCO
CCOC(C)=O CC(=O)O
CC(C)=O CC(C)O""".splitlines()


class ConversionTests(unittest.TestCase):
    def test_routes_and_animation_geometry(self):
        for case in CASES + ["CCC(=O)Cl CCC(N)=O", "CCO CCC(=O)OCC CCC(=O)Cl",
                             "C1=CCCC1 OC1CCCC1", "CCC=O CCC(O)C#N", "CCC(N)=O CCCN"]:
            with self.subTest(case=case):
                start, target, *partner = case.split()
                steps = plan(dict(reactant=start, target=target,
                                  partner=partner[0] if partner else "", depth=4))["steps"]
                self.assertEqual(steps[-1]["product"], Chem.CanonSmiles(target))
                self.assertLessEqual(len(steps), 2 if case == "CCO CC(=O)O" else 1)
                for step in steps:
                    models = [stage["model"] for stage in step.get("stages", [])] or [step["animation"]]
                    for model in models:
                        count = len(model["symbols"])
                        for key, bonds in [("start","before"), ("end","after")]:
                            points = model[key]
                            self.assertEqual(len(points), count)
                            for p in points:
                                if p is not None:
                                    self.assertEqual(len(p), 3)
                                    self.assertTrue(all(map(math.isfinite, p)))
                            for a, b, order in model[bonds]:
                                self.assertTrue(0 <= a < count and 0 <= b < count and a != b)
                                self.assertGreater(order, 0)

    def test_specificity(self):
        for start, group in [("Brc1ccccc1", "alkyl-ammonia"), ("CC(C)(C)Br", "alkyl-ammonia"),
                             ("CC(=O)OC", "acyl-ammonia"), ("Oc1ccccc1", "alcohol-chlorination"),
                             ("CC=CC=C", "alkene-diol"), ("CC(=O)O", "amide-reduction")]:
            with self.subTest(start=start, group=group):
                self.assertFalse(list(possible(Chem.MolFromSmiles(start), None, {group})))

    def test_transfer_stages(self):
        for start, target, intermediate in [
            ("ethanoyl chloride", "ethanamide", "Tetrahedral intermediate"),
            ("ethanal", "2-hydroxypropanenitrile", "Alkoxide"),
            ("bromoethane", "ethylamine", "Alkylammonium ion"),
        ]:
            with self.subTest(start=start):
                first, second = plan(dict(reactant=start, target=target, depth=1))["steps"][0]["stages"]
                self.assertEqual(first["model"]["productLabel"], intermediate)
                self.assertEqual(second["model"]["participants"][0]["label"], intermediate)
