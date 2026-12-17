import unittest
from unittest.mock import patch

from route_planner import CATALOG, known_route_names, plan


def search(start, target, reagents=None, partner="", depth=4):
    return plan(dict(reactant=start,target=target,partner=partner,depth=depth,
                     reagents=reagents if reagents is not None else [g["id"] for g in CATALOG]))


class RoutePlannerTests(unittest.TestCase):
    def test_haloarene_hydrolysis_and_proton_transfers(self):
        for substrate,leaving in (("bromobenzene","Bromide"),("chlorobenzene","Chloride")):
            with self.subTest(substrate=substrate):
                step,=plan(dict(reactant=substrate,target="phenol",depth=1))["steps"]
                self.assertEqual(step["product"],"Oc1ccccc1")
                self.assertIn("pressure",step["reagent"])
                stages=step["stages"]
                self.assertEqual([s["model"]["productStructure"] for s in stages],
                                 ["c1ccccc#1","[O-]c1ccccc1","Oc1ccccc1"])
                self.assertIn(leaving,stages[0]["model"]["annotations"][0]["label"])
                for stage in stages:
                    model=stage["model"]
                    self.assertTrue(model["reagentAtoms"])
                    self.assertTrue(model["spatial"])
                    self.assertNotIn(None,model["start"]+model["end"])
                forward=plan(dict(mode="forward",reactant=substrate,condition="named-18"))
                self.assertEqual([s["product"] for s in forward["outcomes"]],["Oc1ccccc1"])
                self.assertFalse(search(substrate,"phenol",["hydroxide"],depth=1)["steps"])

    def test_activated_aryl_hydrolysis_distinguishes_positions(self):
        for start in ("O=[N+]([O-])c1ccccc1Cl","O=[N+]([O-])c1ccc(Cl)cc1"):
            target=start.replace("Cl","O")
            self.assertTrue(search(start,target,["snar-hydrolysis"],depth=1)["steps"])
        self.assertFalse(search("O=[N+]([O-])c1cccc(Cl)c1","O=[N+]([O-])c1cccc(O)c1",
                                ["snar-hydrolysis","named-18"],depth=1)["steps"])

    def test_names_for_route_and_forward_scenes(self):
        model=dict(participants=[dict(structure="CCO"),dict(label="Catalyst")],productStructure="CC=O")
        step=dict(name="Unverified user text",product="Unknown",stages=[dict(model=model)])
        expected={"CCO":"ethanol","CC=O":"ethanal"}
        for branch in ("steps","outcomes","stages"):
            self.assertEqual(known_route_names({branch:[step]}),expected)
        self.assertEqual(known_route_names(dict(steps=[dict(animation=model)])),expected)

    def test_replace_oxidant_preserves_product_and_updates_the_scene(self):
        step,=plan(dict(reactant="CCO",target="CC=O"))["steps"]
        for option in step["alternatives"]:
            with self.subTest(reagent=option["reagent"]):
                request=dict(mode="alternative",reactant=step["reactant"],target=step["product"],
                             choice=option["reagent"],groupId=option["groupId"])
                changed,=plan(request)["steps"]
                self.assertEqual(changed["reagent"],option["reagent"])
                self.assertEqual(changed["product"],step["product"])
                self.assertIn(step["reagent"],[a["reagent"] for a in changed["alternatives"]])
                if option["groupId"]=="named-67":
                    model=changed["animation"]
                    self.assertIn("Cu",model["symbols"])
                    self.assertTrue(any(model["symbols"][i]==model["symbols"][j]=="H" for i,j,_ in model["after"]))
                else:
                    first,last=changed["stages"]
                    element="I" if option["groupId"]=="dmp" else "Cr"
                    self.assertTrue(any(element in event and "forms" in event for event in first["model"]["bondChanges"]))
                    self.assertEqual(last["model"]["productStructure"],step["product"])
                with self.assertRaises(ValueError):
                    plan(dict(request,target="CCBr"))
    def test_chromate_explanation_targets_follow_transferred_atoms(self):
        step,=search("CCO","CC=O",["dichromate-alcohol"])["steps"]
        first=step["stages"][0]["model"]
        refs={term:target for target in first["textTargets"] for term in target["terms"]}
        self.assertIs(refs["Potassium dichromate"],refs["K₂Cr₂O₇"])
        self.assertEqual(refs["K₂Cr₂O₇"]["atoms"],first["participants"][1]["atoms"])
        proton,=refs["H⁺"]["atoms"]
        self.assertIsNone(first["start"][proton])
        self.assertIsNotNone(first["end"][proton])
        water=refs["water"]["atoms"]
        self.assertIn(proton,water)
        self.assertEqual(sorted(first["symbols"][i] for i in water),["H","H","O"])
        self.assertEqual(refs["chromate ester"]["atoms"],first["productAtoms"])

    def test_grouped_grignard_sequence(self):
        from rdkit import Chem
        groups=[["component:Mg","component:(C₂H₅)₂O"],["component:CH₃CHO"],["component:H₂O"]]
        result=plan(dict(mode="forward",reactant="bromobenzene",groups=groups))
        steps=result["stages"]+result["outcomes"]
        expected=["Br[Mg]c1ccccc1","CC(O[Mg]Br)c1ccccc1","CC(O)c1ccccc1"]
        self.assertEqual([step["product"] for step in steps],list(map(Chem.CanonSmiles,expected)))
        self.assertEqual([s["reactant"] for s in steps[1:]],[s["product"] for s in steps[:-1]])
        for step in steps:
            self.assertTrue(step["animation"]["spatial"])
        from molecule_builder import name_for
        self.assertEqual([name_for(step["product"]) for step in steps],
                         ["phenylmagnesium bromide","bromido(1-phenylethanolato)magnesium","1-phenylethanol"])
        for step in steps[:2]:
            scene=step["animation"]
            self.assertEqual(len(scene["coordination"]),2)
            for contact in scene["coordination"]:
                self.assertEqual(scene["symbols"][contact["donor"]],"O")
                self.assertEqual(scene["symbols"][contact["metal"]],"Mg")
                self.assertFalse(any({a,b}=={contact["metal"],contact["donor"]} for a,b,_ in scene["after"]))
        scene=steps[-1]["animation"]
        water=next(p for p in scene["participants"] if p.get("label")=="Water · proton donor")
        oxygen,proton,_=water["atoms"]
        self.assertIn([oxygen,proton,1],scene["before"])
        self.assertNotIn([oxygen,proton,1],scene["after"])
        self.assertTrue(any(proton in (a,b) and oxygen not in (a,b) for a,b,_ in scene["after"]))
        self.assertTrue(all(p is not None for p in scene["start"]+scene["end"]))
        with self.assertRaisesRegex(ValueError,"step 2"):
            plan(dict(mode="forward",reactant="bromobenzene",groups=[groups[0],[]]))

    def test_combined_reagents(self):
        def apply(start, conditions, application="together"):
            return plan(dict(mode="forward",reactant=start,conditions=["component:"+c for c in conditions],application=application))
        for mixture in [["Ni","H₂"],["H₂","Ni"]]:
            step,=apply("ethene",mixture)["outcomes"]
            self.assertEqual(step["product"],"CC")
        self.assertFalse(apply("ethene",["Ni","H₂","Mg"])["outcomes"])
        sequence=["Mg","CH₃CHO","H₂O"]
        self.assertFalse(apply("bromobenzene",sequence)["outcomes"])
        result=apply("bromobenzene",sequence,"sequence")
        self.assertEqual(len(result["stages"]),2)
        self.assertEqual(result["outcomes"][0]["product"],"CC(O)c1ccccc1")
        stopped=apply("bromobenzene",["Mg","H₂O","CH₃CHO"],"sequence")
        self.assertFalse(stopped["outcomes"])
        self.assertIn("Step 3",stopped["message"])

    def test_together_matches_preset_in_either_order(self):
        from rdkit import Chem
        for substrate,condition,pair,product in [
            ("bromobenzene","grignard-formation",["Mg","(C₂H₅)₂O"],"Br[Mg]c1ccccc1"),
            ("Cc1ccc(Br)cc1","grignard-formation",["Mg","(C₂H₅)₂O"],"Cc1ccc([Mg]Br)cc1"),
            ("CCBr","grignard-formation",["Mg","(C₂H₅)₂O"],"CC[Mg]Br"),
            ("CCI","grignard-formation",["Mg","(C₂H₅)₂O"],"CC[Mg]I"),
            ("CCBr","iodide",["NaI","(CH₃)₂CO"],"CCI"),
            ("CCBr","ethoxide",["C₂H₅ONa","C₂H₅OH"],"CCOCC"),
            ("C#C","hydrogen",["H₂","Pd–C"],"CC"),
            ("c1ccccc1","benzene-bromination",["Br₂","FeBr₃"],"Brc1ccccc1"),
        ]:
            with self.subTest(substrate=substrate,condition=condition):
                def outcomes(conditions):
                    result=plan(dict(mode="forward",reactant=substrate,conditions=conditions,application="together"))
                    return {step["product"] for step in result["outcomes"]}
                expected=outcomes([condition])
                self.assertIn(Chem.CanonSmiles(product),expected)
                for order in (pair,pair[::-1]):
                    self.assertEqual(outcomes(["component:"+c for c in order]),expected)
        for substrate in ("benzene","Fc1ccccc1","Oc1ccc(Br)cc1"):
            self.assertFalse(plan(dict(mode="forward",reactant=substrate,condition="grignard-formation"))["outcomes"])

    def test_grignard_components_stop_at_intermediates(self):
        from rdkit import Chem
        start="Brc1ccccc1"
        for component,expected in [("Mg","Br[Mg]c1ccccc1"),
                                   ("CH₃CHO","CC(O[Mg]Br)c1ccccc1"),
                                   ("H₂O","CC(O)c1ccccc1")]:
            outcome,=plan(dict(mode="forward",reactant=start,condition="component:"+component))["outcomes"]
            start=outcome["product"]
            self.assertEqual(start,Chem.CanonSmiles(expected))
        for component in ["CH₃CHO","H₂O","(C₂H₅)₂O"]:
            prediction=plan(dict(mode="forward",reactant="Brc1ccccc1",condition="component:"+component))
            self.assertFalse(prediction["outcomes"])
        quench,=plan(dict(mode="forward",reactant="Br[Mg]c1ccccc1",condition="component:H₂O"))["outcomes"]
        self.assertEqual(quench["product"],"c1ccccc1")

    def test_forward_condition_and_partner(self):
        for fields, expected in [
            (dict(reactant="ethene",condition="nickel-hydrogenation"),"CC"),
            (dict(reactant="ethanol",partner="ethanoic acid"),"CCOC(C)=O"),
            (dict(reactant="bromoethane",partner="NaOH"),"CCO"),
        ]:
            with self.subTest(fields=fields):
                outcomes=plan(dict(mode="forward",**fields))["outcomes"]
                self.assertTrue(any(s["product"]==expected and s["animation"] and s["reagentFormula"] for s in outcomes))
        self.assertFalse(plan(dict(mode="forward",reactant="ethene",partner="methane",condition="nickel-hydrogenation"))["outcomes"])
        with self.assertRaises(ValueError):
            plan(dict(mode="forward",reactant="ethene"))

    def test_leaving_groups_stay_visible_and_keep_internal_bonds(self):
        for start,target,group,name in [
            ("CCBr","CCO","hydroxide","Bromide"),("N#[N+]c1ccccc1","Oc1ccccc1","diazo-oh","Nitrogen"),
            ("CC(C)O","CC=C","secondary-dehydration","Water"),("Nc1ccccc1","CC(=O)Nc1ccccc1","acylation","Acetate")]:
            with self.subTest(group=group):
                step,=search(start,target,[group],depth=1)["steps"]
                m=step["animation"]
                tag,=[n for n in m["annotations"] if n["kind"]=="leaving"]
                self.assertIn(name,tag["label"])
                self.assertTrue(all(m["end"][i] for i in tag["atoms"]))
                self.assertNotEqual(m["start"][tag["atom"]],m["end"][tag["atom"]])
                internal=[edge for edge in m["before"] if set(edge[:2])<=set(tag["atoms"])]
                self.assertTrue(all(edge in m["after"] for edge in internal))

    def test_reagent_transfers_and_workup_sequence(self):
        for start,target,group,count in [
            ("CC=C","CC(Br)C","hbr",2),("CC=C","CC(O)C","acid-hydration",3),
            ("CC=O","CCO","borohydride",2),("CC=O","CCC(C)O","ethyl-grignard",2),
            ("CCO","CC=O","dichromate-alcohol",2),("C#C","CC","hydrogen",4)]:
            with self.subTest(group=group):
                step,=search(start,target,[group],depth=1)["steps"]
                stages=[s["model"] for s in step.get("stages",[])] or [step["animation"]]
                self.assertEqual(len(stages),count)
                for scene in stages:
                    self.assertTrue(scene["bondChanges"])
                    for phase,coords in (("before","start"),("after","end")):
                        for a,b,_ in scene[phase]:
                            self.assertTrue(scene[coords][a] and scene[coords][b])
                if group in ("borohydride","ethyl-grignard"):
                    water=next(n["atom"] for n in stages[-1]["annotations"] if n["label"]=="Workup water")
                    self.assertIsNone(stages[0]["start"][water])
                    self.assertTrue(stages[-1]["start"][water])
                if group=="hydrogen":
                    self.assertEqual([s["productStructure"] for s in stages],["C#C","C=C","C=C","CC"])
                    for scene in stages:
                        self.assertEqual(sum(scene["symbols"][i]=="H" for i in scene["reagentAtoms"]),2)
                        self.assertTrue(all(scene["end"][i] for i in scene["reagentAtoms"]))
                if group=="dichromate-alcohol":
                    scene=stages[1]
                    oxygen=next(n["atom"] for n in scene["annotations"] if n["label"]=="Water base")
                    self.assertEqual(sum(oxygen in edge[:2] for edge in scene["before"]),2)
                    self.assertEqual(sum(oxygen in edge[:2] for edge in scene["after"]),3)
                    self.assertTrue(any(n["kind"]=="leaving" and scene["symbols"][n["atom"]]=="Cr" for n in scene["annotations"]))
    def test_textbook_preference_and_step_alternatives(self):
        step,=plan(dict(reactant="CC=C",target="CCC"))["steps"]
        self.assertIn("nickel",step["reagent"])
        self.assertTrue(any("palladium" in a["reagent"].lower() for a in step["alternatives"]))
        limited,=search("CC=C","CCC",["nickel-hydrogenation"])["steps"]
        self.assertFalse(limited["alternatives"])
        oxidation,=plan(dict(reactant="ethanol",target="ethanal"))["steps"]
        self.assertTrue(any("Dess" in a["reagent"] for a in oxidation["alternatives"]))
        choices={a["reagent"]:a["components"] for a in oxidation["alternatives"]}
        for parts in choices.values():
            self.assertTrue(any(p.get("image","").startswith("data:image/svg+xml;base64,") for p in parts))
        complex_,solvent=choices["Chromium trioxide–pyridine complex in dichloromethane"]
        self.assertIn("oxidant",complex_["role"])
        self.assertEqual(solvent["role"],"Solvent")
        self.assertNotEqual(complex_["image"],solvent["image"])
        copper,heat=choices["Heated copper"]
        self.assertIn("catalyst",copper["role"])
        self.assertNotIn("image",heat)
        grignard,=search("CC=O","CCC(O)C",["ethyl-grignard"])["steps"]
        from rdkit import Chem
        self.assertIn(Chem.CanonSmiles("CC[Mg]Br"),grignard["inputSmiles"])
        self.assertIn("Grignard",grignard["rationale"])
        self.assertEqual(grignard["preference"],"Introductory textbook choice")

    def test_alcohol_oxidant_preferences(self):
        for start,target,reagent in [("ethanol","ethanal","distil"),("propan-2-ol","propanone","dichromate"),
                                     ("OCc1ccccc1","O=Cc1ccccc1","manganese"),("C=CCO","C=CC=O","manganese")]:
            with self.subTest(start=start):
                step,=plan(dict(reactant=start,target=target))["steps"]
                self.assertIn(reagent,step["reagent"].lower())
        for allowed in (["dmp"],["dichromate-alcohol","dmp"]):
            step,=search("CCCCCO","CCCCC=O",allowed,depth=1)["steps"]
            self.assertIn("Dess",step["reagent"])
        self.assertFalse(search("CCCCCO","CCCCC=O",["dichromate-alcohol"],depth=1)["steps"])

    def test_oxidative_ozonolysis_is_one_operation_with_two_reagent_stages(self):
        for target in ("adipic acid","hexane-1,6-dioic acid"):
            row,=plan(dict(reactant="cyclohexene",target=target,depth=1))["steps"]
            self.assertEqual(row["product"],"O=C(O)CCCCC(=O)O")
            first,second=row["stages"]
            for stage,n in ((first,3),(second,2)):
                m=stage["model"]
                self.assertEqual(sum(m["symbols"][i]=="O" for i in m["reagentAtoms"]),n)
                self.assertTrue(any(m["end"][i] for i in m["reagentAtoms"]))
        self.assertFalse(search("CC1=CCCCC1","O=C(O)CCCCC(=O)O",["oxidative-ozonolysis"])["steps"])
        self.assertFalse(search("cyclohexene","adipic acid",["hydrogen"],depth=1)["steps"])

    def test_mapped_atoms_include_partner_and_attached_hydrogens(self):
        row,=search("CC=O","CC(O)C",["carbonyl-addition"])["steps"]
        model=row["animation"]
        self.assertEqual(len(row["inputSmiles"]),2)
        self.assertTrue(any(symbol=="H" and a and b for symbol,a,b in zip(model["symbols"],model["start"],model["end"])))
        self.assertEqual(sum(symbol=="C" and a is not None and b is not None for symbol,a,b in zip(model["symbols"],model["start"],model["end"])),3)

    def test_patent_fallback_preserves_reagent_restrictions(self):
        record=dict(inputs=["OCCCBr","CS(=O)(=O)Cl"],agents=["CCN(CC)CC"],url="https://example.org/record")
        with patch("route_planner.patent_example",return_value=record) as lookup:
            query=dict(reactant="OCCCBr",target="CS(=O)(=O)OCCCBr",depth=1)
            step,=plan(query)["steps"]
            self.assertEqual(step["evidence"],"Patent record")
            self.assertTrue(step["animation"]["spatial"])
            self.assertFalse(plan(dict(query,reagents=["hydroxide"]))["steps"])
            self.assertEqual(lookup.call_count,1)

    def test_direct_record_precedes_longer_predicted_route(self):
        record=dict(inputs=["CCBr"],agents=[],url="https://example.org/record")
        with patch("route_planner.patent_example",return_value=record):
            only,=plan(dict(reactant="CCBr",target="CC(=O)O"))["steps"]
            self.assertEqual(only["evidence"],"Patent record")

    def test_chain_extension_and_ring_positions(self):
        for a,b in [("CCO","CCC#N"),("CCCl","CCC(=O)O"),("CCBr","CCCO"),("c1ccccc1","Nc1ccccc1")]:
            self.assertTrue(search(a,b)["steps"])
        for reactant,substituent,positions in [("Brc1ccccc1","Br",{2,4}),("O=C(O)c1ccccc1","O=C(O)",{3})]:
            for position,ring in [(2,"c1ccccc1"),(3,"c1cccc(X)c1"),(4,"c1ccc(X)cc1")]:
                target=substituent+(ring+"X" if position==2 else ring).replace("X","[N+](=O)[O-]")
                self.assertEqual(bool(search(reactant,target,["arene-nitration"])["steps"]),position in positions)
        self.assertFalse(search("OCCBr","OCCCO",["grignard-formation","formaldehyde-addition"])["steps"])

    def test_default_donors_and_alkene_regiochemistry(self):
        self.assertEqual(plan({"reactant":"CCCCCl","target":"CCCCI"})["steps"][0]["reagent"],"Sodium iodide in acetone")
        self.assertEqual(len(search("CCBr","CCOCC",["ethoxide"])["steps"]),1)
        for condition,product,wrong in [("acid-hydration","CC(O)C","CCCO"),
                                        ("hbr","CC(Br)C","CCCBr"),
                                        ("radical-hbr","CCCBr","CC(Br)C"),
                                        ("hcl","CC(Cl)C","CCCCl")]:
            self.assertEqual(len(search("CC=C",product,[condition])["steps"]),1)
            self.assertFalse(search("CC=C",wrong,[condition])["steps"])
        self.assertFalse(search("CCCCCl","CCCCI",["hydroxide"])["steps"])

    def test_named_multistep_route_has_ordered_animated_intermediates(self):
        steps=search("bromoethane","ethanoic acid",["hydroxide","dichromate-alcohol","aldehyde-oxidation"])["steps"]
        self.assertEqual([s["product"] for s in steps],["CCO","CC=O","CC(=O)O"])
        self.assertEqual([s["reactant"] for s in steps],["CCBr","CCO","CC=O"])
        self.assertEqual(steps[0]["mechanism"],"SN2")
        for s in steps:
            self.assertFalse(s["hasBenzene"])
            m=s["animation"]
            for a,b,_ in m["before"]: self.assertTrue(m["start"][a] and m["start"][b])
            for a,b,_ in m["after"]: self.assertTrue(m["end"][a] and m["end"][b])
            self.assertTrue(any(p and q for p,q in zip(m["start"],m["end"])))
            self.assertNotEqual(m["before"],m["after"])

    def test_partner_reactions(self):
        for acid,alcohol in [("ethanoic acid","ethanol"),("ethanol","ethanoic acid")]:
            step,=search(acid,"ethyl ethanoate",["esterification"],alcohol)["steps"]
            self.assertEqual(len(step["inputSmiles"]),2)
        step,=search("bromobenzene","biphenyl",["suzuki"],"phenylboronic acid")["steps"]
        self.assertTrue(step["hasBenzene"])
        self.assertEqual(len(step["inputSmiles"]),2)
        self.assertFalse(search("ethanoic acid","ethyl ethanoate",["esterification"])["steps"])

    def test_boundaries_and_unresolved_stereochemistry(self):
        self.assertFalse(search("bromoethane","ethanoic acid",depth=1)["steps"])
        self.assertFalse(search("bromoethane","ethanol",["dmp"])["steps"])
        self.assertFalse(search("CC(=O)CC","C[C@H](O)CC",["borohydride"])["steps"])
        self.assertIn("already",search("ethanol","CCO")["message"])
        for reagents in [[],["unknown"]]:
            with self.assertRaises(ValueError): search("ethanol","ethanal",reagents)
        with patch("web_predict.urlopen",side_effect=OSError("offline")):
            with self.assertRaisesRegex(ValueError,"SMILES"):search("unresolved molecule","ethanol")

    def test_elimination_reduction_and_hydrolysis(self):
        step,=search("2-bromopropane","propene",["ethanolic-base"])["steps"]
        self.assertEqual(step["mechanism"],"E2")
        for a,b,reagent in [("propanone","propan-2-ol","borohydride"),("ethyne","ethane","hydrogen"),
                            ("ethyl ethanoate","ethanol","hydrolysis"),("ethyl ethanoate","ethanoic acid","hydrolysis")]:
            self.assertEqual(len(search(a,b,[reagent])["steps"]),1)
