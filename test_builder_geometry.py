"""Regression checks for 3D builder edits and reversible starting structures."""
import unittest
import numpy as np

from molecule_builder import build, edit


class BuilderGeometryTests(unittest.TestCase):
    def test_search_import_preserves_history_and_bonds_at_selected_atoms(self):
        base = [{"scaffold": "chain", "count": 3}]
        ethanol = {"structure": "CCO"}
        self.assertEqual(build({"actions": base + [ethanol]})["smiles"], "CCO")
        for site, expected in ((None, 3), (2, 5)):
            with self.subTest(site=site):
                action = dict(ethanol, anchor=1, site=site, order=1)
                mol, selected = edit(base + [action])
                self.assertEqual(selected, expected)
                self.assertIsNotNone(mol.GetBondBetweenAtoms(1, expected))
                self.assertIsNone(mol.GetBondBetweenAtoms(0, expected))
        with self.assertRaisesRegex(ValueError, "valence"):
            edit(base + [dict(ethanol, anchor=1, order=3)])
        self.assertEqual(build({"actions": base})["smiles"], "CCC")

    def test_scaffolds_and_positions(self):
        for shape,n,smiles in [("chain",1,"C"),("chain",8,"CCCCCCCC"),
                               ("ring",3,"C1CC1"),("ring",6,"C1CCCCC1"),("benzene",6,"c1ccccc1")]:
            with self.subTest(shape=shape,n=n):
                result=build({"actions":[{"scaffold":shape,"count":n}]})
                self.assertEqual(result["smiles"],smiles)
                self.assertEqual(result["hasBenzene"],shape=="benzene")
                geometry=result["geometry"]
                self.assertEqual(geometry["symbols"][:n],["C"]*n)
                self.assertTrue(np.isfinite(geometry["positions"]).all())
                self.assertEqual(np.array(geometry["positions"]).shape,(len(geometry["symbols"]),3))
                if shape=="benzene":
                    self.assertEqual(sum(order==1.5 for _,_,order in geometry["bonds"]),6)
                    strokes = geometry["aromaticStrokes"]
                    self.assertEqual(sorted(i for a,b,_ in strokes for i in (a,b)),list(range(6)))
                    self.assertTrue(all(set(ring)==set(range(6)) for _,_,ring in strokes))
                else:
                    self.assertEqual(geometry["aromaticStrokes"],[])

    def test_count_validation(self):
        for shape,n in [("ring",2),("chain",0),("chain",81),("ring",5.5),("chain",True)]:
            with self.subTest(shape=shape,n=n),self.assertRaises(ValueError):
                edit([{"scaffold":shape,"count":n}])

    def test_orbital_labels_follow_selected_bond(self):
        for order,hybrid in [(1,"SP3"),(2,"SP2"),(3,"SP")]:
            with self.subTest(order=order):
                geometry=build({"actions":[{"anchor":0,"item":"C","order":order}]})["geometry"]
                self.assertEqual(geometry["hybridization"][:2],[hybrid,hybrid])
                self.assertEqual(len(geometry["hybridization"]),len(geometry["positions"]))
                self.assertEqual(geometry["bonds"][0],[0,1,order])

    def test_replacement_undo_and_selected_site(self):
        actions=[{"anchor":0,"item":"Br","order":1},{"scaffold":"chain","count":3},
                 {"anchor":1,"item":"Hydroxyl","order":1}]
        self.assertEqual(build({"actions":actions})["smiles"],"CC(C)O")
        self.assertEqual(build({"actions":actions[:2]})["smiles"],"CCC")
        self.assertEqual(build({"actions":actions[:1]})["smiles"],"CBr")

    def test_attach_skeletons_to_existing_sites(self):
        base = [{"scaffold":"chain","count":3}]
        for shape,count,smiles in [("chain",2,"CCC(C)C"),("benzene",6,"CC(C)c1ccccc1"),
                                   ("ring",4,"CC(C)C1CCC1")]:
            with self.subTest(shape=shape):
                result=build({"actions":base+[{"anchor":1,"order":1,"scaffold":shape,"count":count}]})
                self.assertEqual(result["smiles"],smiles)
                self.assertEqual(result["selected"],3)
                self.assertIsNotNone(result["geometry"])
        self.assertEqual(build({"actions":base})["smiles"],"CCC")
        with self.assertRaisesRegex(ValueError,"80 heavy atoms"):
            edit(base+[{"anchor":1,"order":1,"scaffold":"chain","count":78}])
        with self.assertRaisesRegex(ValueError,"valence"):
            edit([{"anchor":0,"item":"Cl","order":1},{"anchor":1,"order":1,"scaffold":"benzene"}])
