"""Regression checks for the products and frames consumed by the Next.js viewer."""
import unittest

import numpy as np
from web_predict import calculate


def prediction(substrate, mechanism="Automatic", temperature="Normal"):
    return calculate(dict(substrate=substrate, mechanism=mechanism, temperature=temperature,
                          solvent="DMSO", strength="strong", nucleophile="Hydroxide"))


def connected(frame, a, b):
    return any({a,b} == set(edge) for edge in frame[2])


class MechanismTests(unittest.TestCase):
    def test_spectator_multiple_bonds_in_animation_indices(self):
        result=calculate(dict(substrate="BrCCc1ccccc1",mechanism="Automatic",temperature="Normal",
                              solvent="DMSO",strength="strong",nucleophile="Cyanide"))
        row=next(r for r in result["rows"] if r["family"]=="SN2")
        self.assertEqual(sorted(order for _,_,order in row["multipleBonds"]),[1.5]*6+[3])
        for i,j,order in row["multipleBonds"]:
            for frame in (row["frames"][0],row["frames"][-1]):
                self.assertTrue(connected(frame,i,j))
                if order==3:
                    self.assertEqual({frame[0][k].rstrip("+-") for k in (i,j)},{"C","N"})

    def test_bromobutane_regioisomer_connectivity_and_transfer(self):
        for mechanism in ("E1","E2"):
            with self.subTest(mechanism=mechanism):
                rows = prediction("CC(Br)CC", mechanism)["rows"]
                self.assertEqual({r["smiles"] for r in rows}, {"C=CCC","CC=CC"})
                for row in rows:
                    self.assertEqual(len(row["frames"]), 101)
                    start, middle, end = [row["frames"][t] for t in (0,45,100)]
                    sites = row["cameraAtoms"]
                    a,b,h = sites["reaction center"],sites["beta carbon"],sites["target"]
                    lg,base = sites["leaving group"],sites["base"]
                    self.assertTrue(connected(start,a,lg) and connected(start,b,h))
                    self.assertFalse(connected(end,a,lg) or connected(end,b,h))
                    self.assertTrue(connected(end,base,h) and connected(end,a,b))
                    self.assertEqual(end[6],[(a,b,1.)])
                    self.assertEqual(end[0][lg],"Br-")
                    self.assertEqual(end[0][base],"O")
                    self.assertTrue(all(np.isfinite(f[1]).all() for f in row["frames"]))
                    if mechanism=="E1":
                        self.assertEqual(middle[0][a],"C+")
                        self.assertTrue(connected(middle,b,h))
                        self.assertFalse(middle[6])
                    else:
                        self.assertEqual(len(middle[3]),3)
                        self.assertTrue(0 < middle[6][0][2] < 1)
                        xyz=np.array(start[1])
                        axis=xyz[b]-xyz[a]
                        lg_normal=np.cross(axis,xyz[lg]-xyz[a])
                        h_normal=np.cross(axis,xyz[h]-xyz[b])
                        cosine=np.dot(lg_normal,h_normal)/(np.linalg.norm(lg_normal)*np.linalg.norm(h_normal))
                        self.assertLess(cosine,-.999)

    def test_beta_hydrogen_and_ring(self):
        for smiles in ("CBr","BrCC(C)(C)C","Brc1ccccc1"):
            with self.assertRaisesRegex(ValueError,"alkyl halide"):
                prediction(smiles,"E2")
        ring=prediction("BrC1CCCCC1","E2")["rows"]
        self.assertEqual(len(ring),1)
        self.assertEqual(ring[0]["smiles"],"C1=CCCCC1")
        self.assertEqual(len(ring[0]["frames"]),101)

    def test_automatic_substitution_and_temperature(self):
        for temp in ("Normal","High"):
            rows=prediction("CC(Br)C",temperature=temp)["rows"]
            for mechanism in ("SN1","SN2"):
                matches=[r for r in rows if r["path"].startswith(mechanism)]
                self.assertTrue(matches)
                self.assertEqual(matches[0]["smiles"],"CC(C)O")
                self.assertEqual(len(matches[0]["frames"]),101)
                self.assertEqual(len(matches[0]["frames"][0]),6)
            self.assertEqual({r["path"] for r in rows if r["path"].startswith("E")},
                             {"E1","E2"} if temp=="High" else {"E2"})


if __name__=="__main__":
    unittest.main()
