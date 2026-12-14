import unittest

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from constitutional_isomers import alternatives
from stereo_compare import compare


def search(value):
    return compare({"mode":"constitutional", "a":value})


class ConstitutionalIsomerTests(unittest.TestCase):
    def test_butane_and_butanol_counts_and_structures(self):
        self.assertEqual([c["name"] for c in search("butane")["groups"]["chain"]], ["2-methylpropane"])
        result = search("butan-1-ol")
        self.assertTrue(result["complete"])
        self.assertEqual({k:len(v) for k,v in result["groups"].items()},
                         {"chain":2,"positional":1,"functional":3,"ring":0})
        self.assertEqual(result["groups"]["positional"][0]["name"], "butan-2-ol")
        smiles = [c["smiles"] for group in result["groups"].values() for c in group]
        self.assertEqual(len(set(smiles)), 6)
        self.assertNotIn(result["parent"]["smiles"], smiles)
        self.assertTrue(all(CalcMolFormula(Chem.MolFromSmiles(s))=="C4H10O" for s in smiles))

    def test_functional_and_ring_isomers(self):
        result = search("propanal")
        groups = result["groups"]
        self.assertTrue(result["complete"])
        self.assertIn("CC(C)=O", [c["smiles"] for c in groups["functional"]])
        self.assertEqual(len(groups["ring"]),3)
        self.assertEqual(sum(map(len, groups.values())),8)

    def test_input_stereochemistry_is_excluded(self):
        self.assertEqual(search("CC[C@H](C)O")["groups"],search("butan-2-ol")["groups"])
        self.assertFalse(any(search("methane")["groups"].values()))

    def test_budget_and_paged_drawings(self):
        groups,complete=alternatives(Chem.MolFromSmiles("CCCCC"),max_results=1)
        self.assertFalse(complete)
        self.assertEqual(sum(map(len,groups.values())),1)
        result=search("CCCCCCCC")
        self.assertEqual(len(result["groups"]["chain"]),17)
        page=[c["smiles"] for c in result["groups"]["chain"][6:12]]
        images=compare({"mode":"draw-isomers","structures":page})["images"]
        self.assertEqual(set(images),set(page))
        self.assertTrue(all(src.startswith("data:image/svg+xml") for src in images.values()))

    def test_unsupported_chemistry(self):
        for value in ("[13CH3]C","C[NH3+]","[CH3]","CP(=O)(O)O"):
            with self.subTest(value=value), self.assertRaises(ValueError):
                search(value)
