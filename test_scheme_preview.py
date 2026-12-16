import unittest
from unittest.mock import patch

from web_predict import (Chem, FALLBACK_NUCS, SOLVENTS, SOLVENT_STRUCTURES,
                         common_substrates, parse_names, scheme_drawings)


class SchemePreviewTests(unittest.TestCase):
    def test_catalog(self):
        self.assertEqual(set(SOLVENT_STRUCTURES), {s.lower() for s in SOLVENTS})
        drawings = scheme_drawings({"catalog": True})
        for role, choices in (("solvent", SOLVENT_STRUCTURES), ("nucleophile", FALLBACK_NUCS),
                              ("substrate", dict(common_substrates()))):
            for name in choices:
                self.assertTrue(drawings[f"{role}:{name}"].startswith("data:image/svg+xml;base64,"))

    def test_preloaded_names(self):
        substrates = dict(common_substrates())
        parsed = parse_names(list(substrates))
        if not parsed:
            self.skipTest("Local OPSIN not available")
        for name, smiles in substrates.items():
            with self.subTest(name=name):
                self.assertEqual(Chem.CanonSmiles(parsed[name]), Chem.CanonSmiles(smiles))

    @patch("web_predict.urlopen", side_effect=AssertionError("Typing must stay local"))
    def test_incomplete_name_does_not_block_other_fields(self, _):
        result = scheme_drawings({"fields": {"substrate": "2-bromo-", "donor": "CCN", "medium": "CO"}})
        self.assertIsNone(result["substrate:2-bromo-"])
        self.assertTrue(result["donor:CCN"])
        self.assertTrue(result["medium:CO"])
