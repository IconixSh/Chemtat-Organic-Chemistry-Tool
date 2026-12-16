import unittest

from route_planner import plan


def routes(start="CCBr", target="CCO", **options):
    result=plan(dict(mode="routes",reactant=start,target=target,**options))
    return [result["steps"], *result.get("alternatives",[])]


def check(groups, start="CCBr", target="CCO", **options):
    return plan(dict(mode="check-method",reactant=start,target=target,groups=groups,**options))


class RouteOptions(unittest.TestCase):
    def test_suggested_finish_is_separate_from_submitted_steps(self):
        for tail in ([],[[]],[["hydroxide"]]):
            result=check([["hydroxide"]]+tail,target="CC(=O)O")
            self.assertEqual(result["verdict"],"unsupported" if tail else "different")
            self.assertEqual(result["keepSteps"],1)
            self.assertEqual(len(result["stages"]+result["outcomes"]),1)
            step,=result["suggestedSteps"]
            self.assertEqual((step["reactant"],step["product"]),("CCO","CC(=O)O"))
            self.assertTrue(step["animation"])
        self.assertNotIn("suggestedSteps",check([["hydroxide"]]))
        self.assertNotIn("suggestedSteps",check([["ethanolic-base"]],"CCC(Br)C","C=CCC"))

    def test_method_help_respects_limits_and_finds_earlier_intermediate(self):
        options=dict(target="CC(=O)O",depth=3,reagents=["acid-hydration","dichromate-reflux"])
        result=check([["ethanolic-naoh"]],**options)
        self.assertEqual([s["product"] for s in result["suggestedSteps"]],["CCO","CC(=O)O"])
        self.assertIn("hint",check([["ethanolic-naoh"]],**dict(options,depth=2)))
        self.assertIn("hint",check([["hydroxide"]],target="CC(=O)O",reagents=["acid-hydration"]))
        wrong=check([["hydroxide"],["dichromate-reflux"]],target="CC=O",depth=2)
        self.assertEqual(wrong["keepSteps"],1)
        self.assertEqual(wrong["suggestedSteps"][0]["product"],"CC=O")
        overshot=check([["hydroxide"],["dichromate-reflux"]])
        self.assertEqual((overshot["keepSteps"],overshot["suggestedSteps"]),(1,[]))

    def test_distinct_intermediates_and_ranking(self):
        paths=routes()
        self.assertEqual(len(paths[0]),1)
        self.assertIn("hydroxide",paths[0][0]["reagent"])
        self.assertIn(["C=C","CCO"],[[s["product"] for s in p] for p in paths])
        self.assertEqual(list(map(len,paths)),sorted(map(len,paths)))
        for path in paths:
            self.assertEqual([s["reactant"] for s in path],["CCBr"]+[s["product"] for s in path[:-1]])
            self.assertEqual(path[-1]["product"],"CCO")
            self.assertTrue(all(s["animation"] for s in path))
            self.assertEqual(len(set(s["reactant"] for s in path)),len(path))

    def test_restrictions_and_reagent_variants(self):
        self.assertEqual(routes(depth=1,reagents=["ethanolic-base","acid-hydration"]),[[]])
        only,=routes(depth=2,reagents=["ethanolic-base","acid-hydration"])
        self.assertEqual(len(only),2)
        paths=routes("CCO","CC=O",depth=1,reagents=["dmp","dichromate-alcohol"])
        self.assertEqual(len(paths),2)
        self.assertIn("dichromate",paths[0][0]["reagent"])

    def test_reflux_and_stepwise_oxidation(self):
        paths=routes(target="CC(=O)O")
        self.assertEqual(len(paths[0]),2)
        self.assertEqual(paths[0][-1]["stages"][-1]["model"]["productStructure"],"CC(=O)O")
        self.assertTrue(any("CC=O" in [step["product"] for step in p] for p in paths))
        for groups in [[["hydroxide"],["dichromate-reflux"]],
                       [["ethanolic-base"],["acid-hydration"],["dichromate-reflux"]],
                       [["hydroxide"],["dichromate-alcohol"],["aldehyde-oxidation"]]]:
            self.assertEqual(check(groups,target="ethanoic acid")["verdict"],"match")

    def test_wrong_target_unmodeled_step_and_stereochemistry(self):
        self.assertEqual(check([["hydroxide"]],target="CC=O")["verdict"],"different")
        partial=check([["hydroxide"],["hydroxide"]])
        self.assertEqual(partial["verdict"],"unsupported")
        self.assertIn("Step 2",partial["message"])
        self.assertEqual(len(partial["stages"]),1)
        self.assertEqual(check([["borohydride"]],"CC(=O)CC","C[C@H](O)CC")["verdict"],"different")

    def test_choose_outcome_and_later_partner(self):
        groups=[["ethanolic-base"]]
        branch=check(groups,"CCC(Br)C","C=CCC")
        self.assertEqual(branch["verdict"],"choose")
        for i,step in enumerate(branch["outcomes"]):
            checked=check(groups,"CCC(Br)C","C=CCC",picks={"0":i})
            self.assertEqual(checked["verdict"],"match" if step["product"]=="C=CCC" else "different")
        self.assertEqual(check([["hydroxide"],["esterification"]],target="CCOC(C)=O",
                               partners=["","ethanoic acid"])["verdict"],"match")

    def test_alcoholic_sodium_hydroxide(self):
        for group in [["ethanolic-naoh"],["component:NaOH","component:C₂H₅OH"]]:
            result=check([group],target="C=C")
            self.assertEqual(result["verdict"],"match")
            step=result["outcomes"][0]
            self.assertEqual(step["mechanism"],"E2")
            self.assertEqual(len(step["animation"]["motion"]),101)
        self.assertEqual(check([["component:NaOH"]])["verdict"],"match")

    def test_grouped_grignard(self):
        groups=[["component:Mg","component:(C₂H₅)₂O"],["component:CH₃CHO"],["component:H₂O"]]
        result=check(groups,"bromobenzene","CC(O)c1ccccc1")
        self.assertEqual(result["verdict"],"match")
        self.assertEqual(len(result["stages"]),2)

    def test_bounds(self):
        for groups in [[],[[]],[["hydroxide"]]*13,[[{}]]]:
            with self.assertRaises(ValueError):
                check(groups)
