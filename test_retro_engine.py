import unittest
import json
import os
from pathlib import Path
from subprocess import CompletedProcess
from unittest.mock import patch
from retro_engine import order_tree, evidence, plan


class RetroTests(unittest.TestCase):
    def test_required_leaf_and_stock(self):
        tree={"smiles":"CCOC","children":[{"children":[{"smiles":"CCO","in_stock":True},{"smiles":"CBr","in_stock":False}]}]}
        self.assertTrue(order_tree(tree,"CBr"))
        self.assertFalse(order_tree(tree,"N"))
        self.assertFalse(order_tree(tree,None))

    def test_precedent_specificity(self):
        self.assertEqual(evidence(["OC1CCCCC1"],"C1=CCCCC1"),"Reported")
        self.assertEqual(evidence(["OC1CCCCCC1"],"C1=CCCCCC1"),"Analogous")
        self.assertEqual(evidence(["CCO"],"CC=O"),"Predicted")

    def test_model_checks_required_leaf(self):
        tree={"smiles":"CCOC","children":[{"children":[{"smiles":"CCO","in_stock":True},{"smiles":"CBr","in_stock":True}]}]}
        process=CompletedProcess([],0,stdout=json.dumps([tree]))
        with patch("retro_engine.subprocess.run",return_value=process), patch.dict(os.environ,{"AIZYNTH_CONFIG":str(Path(__file__))}):
            result=plan({"target":"CCOC","reactant":"CCO"})
            self.assertEqual([s["evidence"] for s in result["steps"]],["Predicted"])
            self.assertFalse(plan({"target":"CCOC","reactant":"N"})["steps"])
