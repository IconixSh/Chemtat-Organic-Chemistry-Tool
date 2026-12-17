"""Check scaffold transfer independently of the fixed named examples."""
import json
import unittest
from rdkit import Chem
from route_planner import plan


class SynthesisMechanisms(unittest.TestCase):
    def check_stages(self,step):
        phases=step["stages"]
        self.assertGreater(len(phases),1)
        self.assertEqual(phases[-1]["model"]["productStructure"],step["product"])
        json.dumps(phases,allow_nan=False)
        for phase in phases:
            m=phase["model"]
            self.assertTrue(m["spatial"])
            self.assertTrue(phase["action"])
            self.assertEqual(sum(m["chargesBefore"].values())-m.get("electronChange",0),sum(m["chargesAfter"].values()))
            self.assertEqual(sorted(m["productAtoms"]+[i for part in m["coproducts"] for i in part["atoms"]]),
                             list(range(len(m["symbols"]))))
            for xyz in [m["start"],*m["path"],m["end"]]:
                self.assertEqual(len(xyz),len(m["symbols"]))
                self.assertTrue(all(len(point)==3 for point in xyz))

    def test_non_example_substrates(self):
        for key,start,product in [
            ("alkene-dibromination","C1=CCCCC1","BrC1CCCCC1Br"),
            ("alkene-diol","CC(C)=C","CC(C)(O)CO"),
            ("hydroboration-oxidation","CC(C)C=C","CC(C)CCO"),
            ("hydroboration-oxidation","CC=C(C)C","CC(O)C(C)C"),
            ("radical-hbr","CC(C)=C","CC(C)CBr"),
            ("alcohol-chlorination","OC1CCCCC1","ClC1CCCCC1"),
            ("acid-reduction","CCC#N","CCCN"),
            ("amide-reduction","CCC(=O)NC","CCCNC"),
            ("nitrile-hydrolysis","N#Cc1ccccc1","O=C(O)c1ccccc1"),
            ("amide-hydrolysis","CC(C)C(N)=O","CC(C)C(=O)O"),
            ("carbonyl-deoxygenation","O=C1CCCCC1","C1CCCCC1"),
            ("nitro-reduction","Cc1ccc([N+](=O)[O-])cc1","Cc1ccc(N)cc1"),
            ("grignard-formation","Clc1ccccc1","Cl[Mg]c1ccccc1"),
            ("hydrogen","C#CCC","CCCC"),
        ]:
            with self.subTest(key=key,start=start):
                result=plan(dict(mode="forward",reactant=start,condition=key))
                matches=[s for s in result["outcomes"] if s["product"]==Chem.CanonSmiles(product)]
                self.assertTrue(matches)
                self.check_stages(matches[0])

    def test_coupling_partners(self):
        for key,start,partner,product in [
            ("esterification","CC(C)C(=O)O","CC(C)O","CC(C)C(=O)OC(C)C"),
            ("esterification","OC1CCCCC1","CC(=O)O","CC(=O)OC1CCCCC1"),
            ("suzuki","Cc1ccc(Br)cc1","OB(O)c1ccc(F)cc1","Cc1ccc(-c2ccc(F)cc2)cc1"),
        ]:
            with self.subTest(key=key,start=start):
                result=plan(dict(mode="forward",reactant=start,partner=partner,condition=key))
                step,=result["outcomes"]
                self.assertEqual(step["product"],Chem.CanonSmiles(product))
                self.check_stages(step)
