import unittest

from chemistry import Chem, INPUTS, input_name, library_donor
from web_predict import calculate, resolve_donor, scheme_drawings


def predict(donor, solvent="DMF", reaction="SN2", **changes):
    data = dict(substrate="CCBr", nucleophile=donor, solvent=solvent,
                reaction=reaction, strength="strong", temperature="Normal")
    return calculate({**data, **changes})


class PredictorInputs(unittest.TestCase):
    def test_automatic_strength(self):
        for donor, solvent, level in [
            ("Cl-", "Water", "moderate"), ("Cl-", "DMSO", "strong"),
            ("iodide", "Water", "strong"), ("ethanol", "DMF", "weak"),
            ("hydroxide", "Hexane", "uncertain"), ("CC(C)(C)[O-]", "DMSO", "weak"),
            ("ethylamine", "Acetonitrile", "strong"), ("acetate", "Water", "moderate")
        ]:
            with self.subTest(donor=donor, solvent=solvent):
                data = dict(nucleophile=donor, solvent=solvent, assess=True)
                preview = scheme_drawings(data)["assessment"]
                self.assertEqual(preview["level"], level)
                self.assertTrue(preview["reason"])
                self.assertEqual(preview, predict(donor, solvent)["assessment"])
        self.assertIsNone(scheme_drawings(dict(assess=True, nucleophile="CC", solvent="Water"))["assessment"])

    def test_strength_is_derived_even_with_legacy_slider(self):
        data = dict(substrate="CC(Br)C", nucleophile="Water", solvent="DMSO", temperature="Normal")
        weak = calculate(data)
        self.assertEqual(weak["scores"], calculate(dict(data, strength="strong"))["scores"])
        strong = calculate(dict(data, nucleophileSmiles="[Na+].CC[O-]"))
        self.assertEqual(strong["assessment"]["level"], "strong")
        self.assertGreater(strong["scores"]["SN2"], weak["scores"]["SN2"])

    def test_catalog_and_aliases(self):
        for group in ("solvents", "donors"):
            for name, item in INPUTS[group].items():
                self.assertIsNotNone(Chem.MolFromSmiles(item["smiles"]))
                for alias in [name, *item["aliases"]]:
                    self.assertEqual(input_name(group, alias), name)
                if group == "donors":
                    with self.subTest(name=name):
                        row, = predict(name)["rows"]
                        self.assertEqual(len(row["frames"]), 101)

    def test_donor_atom_and_charge(self):
        for donor, product in [("CN−", "CCC#N"), ("I-", "CCI"), ("NaOEt", "CCOCC"),
                               ("CC[S-]", "CCSCC"), ("methylamine", "CC[NH2+]C"),
                               ("CCCCC[O-]", "CCCCCOCC"), ("[Na+].CC(=O)[O-]", "CCOC(C)=O")]:
            with self.subTest(donor=donor):
                row, = predict(donor)["rows"]
                self.assertEqual(row["smiles"], product)

    def test_invalid_donors_and_salts(self):
        for text in ["Cl", "Br", "[Na+]", "[Cu]", "[Cl]", "CC", "OCCO", "C[N+](C)(C)C",
                     "CC(=O)N", "O=O", "CO.CN", "[Na+].CCO", "[K+].[K+].[OH-]", "OO"]:
            with self.subTest(text=text), self.assertRaises(ValueError):
                resolve_donor(text)
        with self.assertRaises(ValueError):
            library_donor("CCO trailing text")
        with self.assertRaises(ValueError):
            predict("Ethoxide", nucleophileSmiles="[Na+]")

    def test_reference_and_mixtures(self):
        ref = predict("iodide", "tetrahydrofuran")["solventReference"]
        self.assertEqual((ref["eps"], ref["temperature"]), (7.58, 25))
        self.assertEqual(predict("hydroxide", "dimethyl sulfoxide")["solventReference"]["eps"], 46.68)
        for text in ["", "Water/ethanol", "NaCl", "Br", "not a solvent"]:
            with self.assertRaisesRegex(ValueError, "dielectric"):
                predict("hydroxide", text)

    def test_e2_requires_a_base(self):
        with self.assertRaisesRegex(ValueError, "strong base"):
            predict("iodide", reaction="E2")
        self.assertNotIn("E2", predict("iodide", reaction="Compare pathways", temperature="High")["scores"])
        row, = predict("ethoxide", reaction="E2")["rows"]
        self.assertEqual((row["smiles"], len(row["frames"])), ("C=C", 101))
