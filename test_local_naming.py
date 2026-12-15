import unittest
from unittest.mock import patch

from rdkit import Chem
from local_naming import parse_names, verified_names
from molecule_builder import build
from molecule_names import resolve_names
from stereo_compare import compare


class LocalNamingTests(unittest.TestCase):
    def test_screenshot_and_all_constitutional_isomers(self):
        name = "1,1,5-trifluorohexane"
        with patch("web_predict.urlopen", side_effect=AssertionError("Expected offline parsing")):
            result = compare({"mode": "constitutional", "a": name})
        self.assertTrue(result["complete"])
        self.assertEqual(result["parent"]["name"], name)
        self.assertEqual(result["parent"]["smiles"], "CC(F)CCCC(F)F")
        groups = result["groups"]
        self.assertEqual((len(groups["chain"]), len(groups["positional"])), (83, 25))
        cards = [result["parent"], *groups["chain"], *groups["positional"]]
        names = [card["name"] for card in cards]
        self.assertNotIn(None, names)
        self.assertEqual(len(set(names)), 109)
        rebuilt = parse_names(names)
        for card in cards:
            self.assertEqual(Chem.CanonSmiles(rebuilt[card["name"]]), card["smiles"])

    def test_shared_lookup_and_builder_offline(self):
        structures = ["CC(F)CCCC(F)F", "CC[C@H](F)C", "CC[C@@H](F)C",
                      "C/C=C/Cl", "C/C=C\\Cl", "O=C1CCCCC1", "CC(=O)OCC"]
        with patch("molecule_builder.urlopen", side_effect=AssertionError("Expected offline naming")):
            names = resolve_names(structures)
            card = build({"actions": [{"structure": structures[0]}], "lookup": True})
        self.assertEqual(card["name"], "1,1,5-trifluorohexane")
        self.assertEqual(names[structures[0]], card["name"])
        self.assertTrue(all(names.values()))
        self.assertEqual(len(set(names.values())), len(structures))

    def test_reject_mismatch_and_missing_verification(self):
        with patch("local_naming.parse_names", return_value={"(2R)-2-fluorobutane": "CCC(F)C"}):
            self.assertEqual(verified_names(["CC[C@H](F)C"]), {})
        with patch("local_naming.subprocess.run", side_effect=FileNotFoundError):
            self.assertEqual(verified_names(["CC(F)CCCC(F)F"]), {})

    def test_unparseable_row_does_not_shift_names(self):
        parsed = parse_names(["ethanol", "nonamezz", "propane"])
        self.assertEqual({n: Chem.CanonSmiles(s) for n, s in parsed.items()},
                         {"ethanol": "CCO", "propane": "CCC"})
