import unittest
import re

from route_planner import NAMED, plan
from rdkit import Chem


class WorksheetCoverage(unittest.TestCase):
    def test_pdf_numbers_and_reference_entries(self):
        numbers={int(n) for row in NAMED for n in re.findall(r"\d+",row["number"])}
        self.assertEqual(numbers,set(range(1,87)) - {81})
        self.assertEqual({row["number"] for row in NAMED if "start" not in row},{"83","86"})

    def test_named_examples_through_planner(self):
        for row in NAMED:
            if "start" not in row:
                continue
            with self.subTest(topic=row["name"]):
                result=plan(dict(reactant=row["start"],target=row["target"],
                                 reagents=row["ids"],depth=len(row["ids"])))
                self.assertTrue(result["steps"],result.get("message"))
                self.assertEqual(result["steps"][-1]["product"],Chem.CanonSmiles(row["target"]))
                self.assertTrue(all(step["animation"]["symbols"] for step in result["steps"]))
                for step in result["steps"]:
                    self.assertTrue(step["reagentFormula"])
                    self.assertEqual(len(step["inputFormulas"]),len(step["structures"]))
                    self.assertTrue(step["productFormula"])
                if row["number"] in ("11a","11b","13","55","71"):
                    self.assertGreaterEqual(len(result["steps"][0]["stages"]),2)
                if len(row["ids"])==1:
                    self.assertIn(row["name"],[topic["name"] for topic in result["steps"][0]["worksheetTopics"]])

    def test_selector_scheme(self):
        scheme=plan(dict(mode="worksheet-scheme",topic="SN2 substitution"))
        step,=scheme["steps"]
        self.assertEqual(step["reagentFormula"],"NaOH (aq)")
        self.assertEqual(step["inputFormulas"],["C₂H₅Br","HO⁻"])
        self.assertEqual(step["productFormula"],"C₂H₆O")
