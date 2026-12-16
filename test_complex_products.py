"""Direct product and ranking regressions for the integrated web predictor."""
import unittest

from rdkit import Chem
from web_predict import calculate


def run(smiles, reagent="Hydroxide", **options):
    data = dict(substrate=smiles, solvent="DMSO", nucleophile=reagent,
                strength="strong", temperature="High")
    return calculate({**data, **options})


def structures(result, family):
    return {row["smiles"] for row in result["rows"] if row["family"] == family}


def canonical(*structures):
    return {Chem.MolToSmiles(Chem.MolFromSmiles(s)) for s in structures}


class ComplexProducts(unittest.TestCase):
    def test_oxonium_and_product_after_proton_loss(self):
        for donor,adduct,final in [("Methanol","CC[OH+]C","CCOC"),("Water","CC[OH2+]","CCO")]:
            row=run("CCBr",donor,reaction="SN2")["rows"][0]
            self.assertEqual(row["smiles"],Chem.CanonSmiles(adduct))
            self.assertEqual(row["afterProtonLoss"]["smiles"],final)
            self.assertNotEqual(row["image"],row["afterProtonLoss"]["image"])
        self.assertNotIn("afterProtonLoss",run("CCBr",reaction="SN2")["rows"][0])

    def test_proton_transfer_frames(self):
        for substrate, reagent, family, product in [
            ("CCBr","Methanol","SN2","CCOC"), ("CCBr","Ammonia","SN2","CCN"),
            ("CCBr","Methylamine","SN2","CCNC"), ("CCBr","Dimethylamine","SN2","CCN(C)C"),
            ("CC(C)(C)Br","Water","SN1","CC(C)(C)O"), ("CCBr","CS","SN2","CCSC")]:
            with self.subTest(reagent=reagent):
                row=run(substrate,reagent,reaction=family)["rows"][0]
                self.assertEqual(row["afterProtonLoss"]["smiles"],Chem.CanonSmiles(product))
                sites=row["cameraAtoms"]
                d,h,a=(sites[k] for k in ("nucleophile","transferred proton","proton acceptor"))
                frames=row["frames"]
                self.assertEqual(len(frames),101)
                for labels,coords,*_ in frames:
                    self.assertEqual(len(labels),len(row["radii"]))
                    self.assertEqual(len(coords),len(labels))
                    self.assertEqual(sum(s.count("+")-s.count("-") for s in labels),0)
                self.assertTrue(frames[75][0][d].endswith("+"))
                self.assertEqual({frozenset(pair[:2]) for pair in frames[86][3]},
                                 {frozenset((d,h)),frozenset((a,h))})
                labels,_,bonds,*_=frames[-1]
                self.assertEqual(labels[h],"H")
                self.assertEqual(labels[a],labels[d]+"+")
                self.assertEqual([set(pair) for pair in bonds if h in pair],[{a,h}])
                self.assertIn({d,sites["target"]},[set(pair) for pair in bonds])

    def test_structural_rates_and_ring_expansion(self):
        from chemistry import best_leaving_group,substitution_rates
        def rate(s):
            mol=Chem.MolFromSmiles(s)
            return substitution_rates(best_leaving_group(mol).GetNeighbors()[0])
        self.assertGreater(rate("CCCBr")["sn2"],rate("CC(C)(C)CBr")["sn2"])
        self.assertGreater(rate("CC(C)(C)Br")["sn1"],rate("CC(Br)C")["sn1"])
        self.assertGreater(rate("C=CCBr")["sn1"],rate("CCCBr")["sn1"])
        self.assertEqual(rate("CC(C)(C)Br")["sn2"],0)
        self.assertIn("OC1CCCC1",structures(run("BrCC1CCC1",reaction="SN1"),"SN1"))
        bridgehead=run("BrC12CCC(CC1)C2")
        self.assertFalse(structures(bridgehead,"SN2") | structures(bridgehead,"E2"))
        self.assertTrue(all(r["percent"] is None for r in bridgehead["rows"]))
        assisted=run("BrCC1CC1",reaction="SN1")
        self.assertEqual(structures(assisted,"SN1"),canonical("OCC1CC1"))
        self.assertTrue(assisted["rates"]["cyclopropylcarbinyl"])
        self.assertIsNone(assisted["rows"][0]["percent"])

    def test_major_minor_and_carboxylate(self):
        rows=run("CCC(Br)C",reaction="E2")["rows"]
        self.assertEqual([(r["smiles"],r["productRank"]) for r in rows],[("CC=CC","Predicted major"),("C=CCC","Predicted minor")])
        self.assertTrue(rows[1]["rankReason"])
        from route_planner import plan
        row,=plan(dict(reactant="CCBr",target="ethyl ethanoate",reagents=["acetate-alkylation"]))["steps"]
        self.assertIn(row["product"],structures(run("CCBr",reaction="SN2",nucleophileSmiles=row["donor"]),"SN2"))
        self.assertFalse(plan(dict(reactant="CC(C)(C)Br",target="CC(=O)OC(C)(C)C",reagents=["acetate-alkylation"]))["steps"])
        propanoate,=plan(dict(reactant="CCBr",partner="[Na+].CCC(=O)[O-]",target="CCC(=O)OCC",
                              reagents=["carboxylate-alkylation"]))["steps"]
        self.assertEqual(propanoate["product"],Chem.CanonSmiles("CCC(=O)OCC"))

    def test_chiral_benzylic_center(self):
        result = run("C[C@H](Br)c1ccccc1")
        for row in result["rows"]:
            self.assertEqual(len(row["frames"]),101)
            strokes = row["aromaticStrokes"]
            self.assertEqual(len(strokes),3)
            for frame in row["frames"]:
                edges = {frozenset(edge) for edge in frame[2]}
                self.assertTrue(all(frozenset((a,b)) in edges for a,b,_ in strokes))
        self.assertEqual(structures(result,"SN2"),canonical("C[C@@H](O)c1ccccc1"))
        self.assertEqual(structures(result,"SN1"),canonical("CC(O)c1ccccc1"))
        for f in ("E1","E2"):
            self.assertEqual(structures(result,f),canonical("C=Cc1ccccc1"))
        self.assertEqual(structures(run("CC(Br)c1ccccc1","Water"),"SN1"),
                         canonical("CC([OH2+])c1ccccc1"))

    def test_allylic_diene(self):
        result = run("C/C=C/[C@H](Br)CC=C")
        self.assertEqual(structures(result,"SN2"),canonical("C/C=C/[C@@H](O)CC=C"))
        self.assertEqual(structures(result,"SN1"),canonical("C/C=C/C(O)CC=C","CC(O)C=CCC=C"))
        for f in ("E1","E2"):
            self.assertEqual(structures(result,f),canonical("C/C=C/C=CC=C"))
        self.assertTrue(any("resonance-site" in note for note in result["uncertainties"]))
        self.assertTrue(all(len(r["frames"])==101 for r in result["rows"] if "resonance capture" not in r["path"]))

    def test_polyene_elimination_isomers_and_tertiary_exclusion(self):
        result = run("C/C=C/C=C/CC(C)(Br)C")
        expected = canonical("C/C=C/C=C/C=C(C)C","C/C=C/C=C/CC(C)=C")
        for f in ("E1","E2"):
            self.assertEqual(structures(result,f),expected)
        self.assertFalse(structures(result,"SN2"))

    def test_saturated_and_unsaturated_rings(self):
        for substrate,alcohol,alkene in [("ClC1CCCC1","OC1CCCC1","C1=CCCC1"),
                                          ("BrC1C=CCCC1","OC1C=CCCC1","C1=CC=CCC1")]:
            with self.subTest(substrate=substrate):
                result = run(substrate)
                for f in ("SN1","SN2"):
                    self.assertEqual(structures(result,f),canonical(alcohol))
                for f in ("E1","E2"):
                    self.assertEqual(structures(result,f),canonical(alkene))

    def test_cyclohexane_epimers_and_scope(self):
        blocked = run("Br[C@H]1[C@H](C)CCCC1")
        accessible = run("Br[C@H]1[C@@H](C)CCCC1")
        self.assertNotIn("CC1=CCCCC1",structures(blocked,"E2"))
        self.assertIn("CC1=CCCCC1",structures(accessible,"E2"))
        self.assertIn("CC1=CCCCC1",structures(blocked,"E1"))
        self.assertTrue(any("excluded from scoring" in note for note in blocked["uncertainties"]))
        for smi in ("Brc1ccccc1","CC=C(Br)C"):
            with self.assertRaisesRegex(ValueError,"sp3"):
                run(smi)

    def test_menthyl_and_neomenthyl_e2(self):
        # PubChem CIDs 244509 and 11084384; OpenStax Organic Chemistry 11.9.
        menthyl = run("C[C@@H]1CC[C@H]([C@@H](C1)Cl)C(C)C",reaction="E2")
        neo = run("C[C@H]1CC[C@@H]([C@@H](C1)Cl)C(C)C",reaction="E2")
        self.assertEqual(structures(menthyl,"E2"),canonical("C[C@@H]1CC[C@H](C=C1)C(C)C"))
        self.assertEqual(structures(neo,"E2"),canonical("C[C@H]1CC[C@@H](C=C1)C(C)C",
                                                       "C[C@H]1CCC(=CC1)C(C)C"))

    def test_score_accounting_and_explanation(self):
        result = run("CC(Br)c1ccccc1",solvent="Water",strength="weak")
        self.assertAlmostEqual(sum(result["scores"].values()),100,delta=.2)
        self.assertGreater(result["scores"]["SN1"],result["scores"]["SN2"])
        self.assertIn("spread", result["explanations"]["SN1"])
        self.assertIn("direct attack", result["explanations"]["SN2"])
        self.assertIn("carbocation", result["explanations"]["E1"])
        self.assertIn("same step", result["explanations"]["E2"])
        for reason in result["explanations"].values():
            self.assertNotRegex(reason, r"points|weight|%|score|\+\d")
        for f,share in result["scores"].items():
            rows=[r for r in result["rows"] if r["family"]==f]
            self.assertAlmostEqual(sum(r["percent"] for r in rows),share,delta=.15)
            self.assertTrue(result["explanations"][f])
            self.assertTrue(all(r["explanation"] for r in rows))
        self.assertGreater(result["scores"]["E2"],result["scores"]["E1"])
        self.assertEqual(run("CC(Br)C",reaction="E2")["scores"],{})
        self.assertTrue(all(r["percent"] is None for r in run("CC(Br)C",reaction="E1")["rows"]))
