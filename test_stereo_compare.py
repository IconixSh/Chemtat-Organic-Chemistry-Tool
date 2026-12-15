import unittest
from io import BytesIO
from unittest.mock import patch
from molecule_builder import name_for
from stereo_compare import compare
from route_planner import plan


class StereoLabTests(unittest.TestCase):
    def test_mirror_names_preserve_absolute_configuration(self):
        result=compare(dict(a="C[C@H](O)CC",b=""))
        self.assertEqual(name_for(result["a"]["smiles"]),"(2S)-butan-2-ol")
        self.assertEqual(name_for(result["a"]["mirror"]),"(2R)-butan-2-ol")

    def test_naming_services_must_match_stereochemistry(self):
        responses=[
            BytesIO(b'{"PropertyTable":{"Properties":[{"IUPACName":"2-fluorobutane","SMILES":"CCC(F)C"}]}}'),
            BytesIO(b"2-fluorobutane"),
            BytesIO(b'{"smiles":"CCC(F)C"}')
        ]
        with patch("molecule_builder.verified_names",return_value={}), patch("molecule_builder.urlopen",side_effect=responses):
            self.assertIsNone(name_for("CC[C@H](F)C"))

    def test_mirror_coordinates(self):
        models=compare(dict(a="C[C@H](O)CC",b=""))["models"]
        for point,reflection in zip(models["left"]["positions"],models["initial"]):
            self.assertEqual(reflection,[-point[0],point[1],point[2]])
        self.assertNotEqual(models["left"]["positions"],models["right"]["positions"])

    def test_conformers_and_tautomers(self):
        models=compare(dict(a="CCCC",b="CCCC",mode="conformer"))["models"]
        self.assertEqual(models["torsion"][0],models["left"]["positions"])
        self.assertNotEqual(models["torsion"][0],models["torsion"][-1])
        forms=compare(dict(a="CC(C)=O",mode="tautomers"))
        self.assertEqual(forms["formula"],"C3H6O")
        self.assertEqual({m["smiles"] for m in forms["forms"]},{"CC(C)=O","C=C(C)O"})

    def test_relationships(self):
        for a,b,description in [
            ("C[C@H](O)CC","C[C@@H](O)CC","Enantiomers"),
            ("F/C=C/F","F/C=C\\F","Diastereomers"),
            ("C[C@H](O)[C@H](O)C","C[C@@H](O)[C@@H](O)C","Identical"),
            ("CCO","COC","Different molecular graphs"),
            ("CC(O)CC","","unspecified")]:
            with self.subTest(a=a):
                self.assertIn(description,compare(dict(a=a,b=b))["reason"])

    def test_multi_reagent_and_spatial_mapping(self):
        result=plan(dict(reactant="CCBr",target="CCOCC",reagents=[],libraryReagents=[
            dict(name="Methylamine",smiles="CN"),dict(name="Ethoxide",smiles="CC[O-]")]))
        step,=result["steps"]
        self.assertEqual(step["reagent"],"Ethoxide")
        animation=step["animation"]
        self.assertTrue(animation["spatial"])
        self.assertTrue(all(len(p)==3 for p in animation["end"] if p))
