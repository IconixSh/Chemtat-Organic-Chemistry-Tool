"""Exercise Check my method through the public planner entry point."""
import unittest
from test_route_options import check


def cases():
    for length in range(1, 5):
        r = "C"*length
        for hal in ("Br", "Cl", "I"):
            for base in ("NaOH", "KOH", "KOH H₂O", "OH⁻ H₂O"):
                yield r+hal, base, r+"O"
            for salt in ("CN⁻", "NaCN", "KCN"):
                yield r+hal, salt, r+"C#N"
        for base in ("NaOH", "KOH"):
            yield r+"C(=O)OC", base+";H₃O⁺", r+"C(=O)O"
            yield r+"C(=O)O", base, r+"C(=O)[O-]"
            yield r+"CBr", base+" C₂H₅OH", r[:-1]+"C=C"
        yield r+"C#N", "H₃O⁺ Δ", r+"C(=O)O"
        yield r+"C(=O)N", "H₂SO₄ H₂O reflux", r+"C(=O)O"
        yield r+"C(=O)Cl", "CH₃OH", r+"C(=O)OC"
        yield r+"C(=O)O", "C₂H₅OH H⁺", r+"C(=O)OCC"
        yield r+"C=O", "NaBH₄", r+"CO"
        yield r+"C(=O)C", "NaBH₄", r+"C(O)C"
        yield r+"CO", "K₂Cr₂O₇ H₂SO₄ reflux", r+"C(=O)O"
        yield r+"C=O", "K₂Cr₂O₇ H⁺", r+"C(=O)O"
        yield r+"C(O)C", "K₂Cr₂O₇ H⁺ reflux", r+"C(=O)C"
    for acid in ("H₃O⁺", "H₂O H₂SO₄", "H₂O H⁺"):
        yield "CCBr", "NaOH C₂H₅OH;"+acid+";K₂Cr₂O₇ H₂SO₄ reflux", "CC(=O)O"
    for substrate, selections in [
        ("C=C", ["H₂O", "H₂SO₄", "H₂", "H₂ Ni Mg", "NaOH", "NaBH₄"]),
        ("CCO", ["K₂Cr₂O₇", "NaOH", "H₂O", "H₃O⁺"]),
        ("Brc1ccccc1", ["KOH", "NaCN", "OH⁻ H₂O"]),
        ("CC(=O)O", ["NaBH₄", "C₂H₅OH"]),
        ("CCBr", ["KOH HCl", "H₂O", "H₂SO₄", "Mg H₂O", "NaOH C₂H₅OH Mg"]),
        ("CC#N", ["H₂O", "H₂SO₄"]),
    ]:
        for selection in selections:
            yield substrate, selection, None


class MethodStress(unittest.TestCase):
    def test_partner_is_not_a_complete_condition(self):
        for start,target,partner in [
            ("C=C","CCO","water"),("C=C","CC","hydrogen"),("C=C","CC","nickel"),
            ("CCO","CC=O","potassium dichromate"),("c1ccccc1","Brc1ccccc1","bromine"),
        ]:
            with self.subTest(partner=partner):
                self.assertEqual(check([[]],start,target,partners=[partner])["verdict"],"unsupported")

    def test_split_inputs_and_product_identity(self):
        for base in ("KOH","NaOH"):
            with self.subTest(base=base):
                aqueous=check([["component:"+base]],partners=["water"])
                self.assertEqual(aqueous["verdict"],"match")
                self.assertIn(base,aqueous["outcomes"][0]["reagentFormula"])
                alcoholic=check([["component:"+base]],target="C=C",partners=["ethanol"])
                self.assertEqual(alcoholic["verdict"],"match")
                salt=check([["component:"+base]],"CC(=O)OC","CC(=O)O")
                self.assertEqual(salt["verdict"],"different")
                self.assertEqual(salt["outcomes"][0]["product"],"CC(=O)[O-]")

    def test_matrix(self):
        for start, sequence, target in cases():
            with self.subTest(start=start, sequence=sequence, target=target):
                groups = [["component:"+f for f in step.split()] for step in sequence.split(";")]
                result = check(groups, start, target or "C")
                self.assertEqual(result["verdict"], "match" if target else "unsupported", result.get("message"))
