import unittest

from rdkit import Chem
from rdkit.Chem.rdMolDescriptors import CalcMolFormula

from constitutional_isomers import alternatives, strain_warnings
from stereo_compare import compare


def search(value):
    return compare({"mode":"constitutional", "a":value})


class ConstitutionalIsomerTests(unittest.TestCase):
    def test_default_preserves_aromatic_framework_and_symmetry(self):
        for value in ("Brc1ccccc1", "Clc1ccccc1", "Cc1ccccc1", "Oc1ccccc1", "c1ccccc1",
                      "c1ccncc1", "c1ccc2ccccc2c1", "c1cc[nH]c1"):
            with self.subTest(value=value):
                result = search(value)
                self.assertEqual(result["level"], "alevel")
                self.assertTrue(result["complete"] and result["aromatic"])
                self.assertFalse(any(result["groups"].values()))
        for value, count in (("Brc1ccccc1Br", 2), ("Clc1ccccc1Br", 2),
                             ("Cc1ccccc1C", 2), ("Cc1ccncc1", 2),
                             ("Brc1ccc2ccccc2c1", 1), ("CC1CC(C)CCC1", 3)):
            with self.subTest(value=value):
                groups, complete = alternatives(Chem.MolFromSmiles(value))
                self.assertTrue(complete)
                self.assertEqual(len(groups["positional"]), count)
        ethyl, complete = alternatives(Chem.MolFromSmiles("CCc1ccccc1"))
        self.assertTrue(complete)
        self.assertEqual(len(ethyl["chain"]), 3)

    def test_advanced_keeps_formula_matches_and_warns_about_strain(self):
        result = compare({"mode":"constitutional","level":"advanced","a":"Brc1ccccc1"})
        self.assertTrue(result["complete"] and result["monosubstituted"])
        cards = [c for group in result["groups"].values() for c in group]
        self.assertEqual(len({c["smiles"] for c in cards}), 684)
        self.assertNotIn(result["parent"]["smiles"], [c["smiles"] for c in cards])
        self.assertTrue(all(CalcMolFormula(Chem.MolFromSmiles(c["smiles"])) == "C6H5Br" for c in cards))
        self.assertTrue(any(c["warnings"] for c in cards))
        self.assertTrue(any(not c["warnings"] for c in cards))
        with self.assertRaises(ValueError):
            compare({"mode":"constitutional","level":"unknown","a":"CC"})

    def test_cyclic_and_acyclic_teaching_filters(self):
        for value in ("C1CC1","C1CCCCC1","C1=CCCCC1","C=CCC","CC#CC"):
            with self.subTest(value=value):
                mol = Chem.MolFromSmiles(value)
                school, done = alternatives(mol)
                advanced, full = alternatives(mol, level="advanced")
                self.assertTrue(done and full)
                self.assertTrue(school["ring"])
                for key, structures in school.items():
                    self.assertTrue(set(structures).issubset(advanced[key]))
                    self.assertFalse(any(strain_warnings(Chem.MolFromSmiles(s)) for s in structures))
        for value in ("C1#CCCCC1","C1=C=CCCC1","C1=CC1","C1=C2CCC1CC2"):
            self.assertTrue(strain_warnings(Chem.MolFromSmiles(value)), value)
        for value in ("C1CC1","C1=CCCCC1","C1#CCCCCCC1","C#CCC1CC1"):
            self.assertFalse(strain_warnings(Chem.MolFromSmiles(value)), value)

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
