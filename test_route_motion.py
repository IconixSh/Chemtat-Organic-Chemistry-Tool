import unittest
import numpy as np

from route_planner import plan


def scene(start, condition, index=0):
    step=plan(dict(mode="forward",reactant=start,condition=condition))["outcomes"][0]
    return step["stages"][index]["model"] if step.get("stages") else step["animation"]


class InlineMechanisms(unittest.TestCase):
    def test_incoming_fragment_clearance_throughout_sn2(self):
        for start,condition in (("CCBr","acetate-alkylation"),("CCCBr","acetate-alkylation"),
                                ("CCBr","ethoxide"),("CCBr","nitrile-extension")):
            with self.subTest(start=start,condition=condition):
                model=scene(start,condition)
                frames=np.array([frame["xyz"] for frame in model["motion"]])
                incoming=set(model["reagentAtoms"])
                heavy={i for i,s in enumerate(model["symbols"]) if s in ("O","C","N")}
                for i in heavy & incoming:
                    for j in heavy - incoming:
                        if any({i,j}=={a,b} for a,b,_ in model["after"]):
                            continue
                        distances=np.linalg.norm(frames[:,i]-frames[:,j],axis=1)
                        self.assertGreater(distances.min(),1.9,(i,j))
                # The incoming group turns as a unit, retaining its internal geometry.
                for a,b,_ in model["before"]:
                    if a in incoming and b in incoming:
                        lengths=np.linalg.norm(frames[:,a]-frames[:,b],axis=1)
                        self.assertLess(np.ptp(lengths),.004)

    def test_charge_transfer(self):
        frames=scene("CCBr","hydroxide")["motion"]
        self.assertEqual(sorted(frames[50]["partialCharges"].values()),["δ−","δ−"])
        self.assertFalse(frames[-1]["partialCharges"])
        for start,condition,expected in [
            ("C=C","acid-hydration",["O+","C+","O+","O+"]),
            ("C=C","hbr",["","Br- C+",""]),
            ("CC=O","borohydride",["B-","O-",""]),
        ]:
            with self.subTest(condition=condition):
                stages=plan(dict(mode="forward",reactant=start,condition=condition))["outcomes"][0]["stages"]
                for i,stage in enumerate(stages):
                    m=stage["model"]
                    for j,phase in enumerate(("chargesBefore","chargesAfter")):
                        signs=sorted(m["symbols"][a]+("+" if q>0 else "-") for a,q in m[phase].items())
                        self.assertEqual(" ".join(signs),expected[i+j])

    def test_sn2_transition_and_multiple_bonds(self):
        for condition in ["hydroxide","iodide","ethoxide","nitrile-extension","acetate-alkylation","alkyl-ammonia"]:
            with self.subTest(condition=condition):
                model=scene("CCBr",condition)
                frames=model["motion"]
                self.assertEqual(len(frames),101)
                self.assertEqual(sorted(frames[50]["orders"].values()),[.5,.5])
                self.assertIn("Br-",frames[-1]["labels"])
                self.assertEqual(frames[0]["xyz"],model["start"])
                self.assertEqual(frames[-1]["xyz"],model["end"])
                if condition=="nitrile-extension":
                    for phase in ["before","after"]:
                        self.assertIn(3,[n for a,b,n in model[phase]])

    def test_sn1_carbocation_then_water_capture(self):
        step=plan(dict(mode="forward",reactant="CC(C)(C)Br",condition="named-55"))["outcomes"][0]
        self.assertEqual(step["mechanism"],"SN1")
        ion,capture,loss=[s["model"] for s in step["stages"]]
        self.assertIn("C+",ion["motion"][-1]["labels"])
        self.assertEqual(ion["end"],capture["start"])
        self.assertIn("O+",capture["motion"][-1]["labels"])
        self.assertEqual(loss["productStructure"],step["product"])

    def test_e1_water_leaves_before_proton_transfer(self):
        for start,condition in [("CC(C)O","secondary-dehydration"),("OC1CCCCC1","cyclohexanol-dehydration")]:
            model=scene(start,condition)
            frames=model["motion"]
            self.assertIn("C+",frames[42]["labels"])
            self.assertNotIn("C+",frames[-1]["labels"])
            self.assertEqual(len(model["annotations"][0]["atoms"]),3)
            self.assertIn("O+",frames[-1]["labels"])
            self.assertIn(2,[n for a,b,n in model["after"]])

    def test_match_site_on_dibromides(self):
        for condition,target in (("ethanolic-base","C=C(C)Br"),("iodide","CC(Br)CI")):
            steps=plan(dict(mode="forward",reactant="CC(Br)CBr",condition=condition))["outcomes"]
            step=next(s for s in steps if s["product"]==target)
            scene=step["animation"]
            self.assertEqual(scene["motion"][-1]["labels"].count("Br-"),1)
            self.assertEqual(scene["productStructure"],target)

    def test_e2_four_synchronised_bond_changes(self):
        m=scene("CCBr","ethanolic-base")
        orders=m["motion"][50]["orders"]
        self.assertEqual(len(orders),4)
        self.assertTrue(all(v!=int(v) for v in orders.values()))
        self.assertTrue(any(1<v<2 for v in orders.values()))
        self.assertIn("Br-",m["motion"][-1]["labels"])
        self.assertNotIn("O-",m["motion"][-1]["labels"])
