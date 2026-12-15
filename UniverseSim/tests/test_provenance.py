from dataclasses import replace
import unittest
from immortalis.constants import REGISTRY
from immortalis.parameters import get_parameters
from validation.check_nist import verify, TABLE


class Provenance(unittest.TestCase):
    def test_snapshot(self):
        self.assertEqual(verify(TABLE.read_bytes()), 20)

    def test_missing_and_wrong_edition(self):
        data = TABLE.read_bytes()
        for term in (b"2022 CODATA", b"Bohr radius"):
            with self.assertRaises(ValueError):
                verify(data.replace(term, b"missing"))

    def test_mismatch(self):
        for change in (dict(value=0), dict(std_uncertainty=0), dict(unit="m")):
            with self.assertRaisesRegex(ValueError, "alpha:"):
                verify(TABLE.read_bytes(), dict(REGISTRY, alpha=replace(REGISTRY["alpha"], **change)))

    def test_iau_nominal(self):
        self.assertEqual(REGISTRY["GM_sun"].value, 1.3271244e20)
        self.assertGreater(REGISTRY["M_Planck_reduced_GeV"].std_uncertainty, 0)

    def test_spectrum_variant(self):
        p = get_parameters()
        for key in ("tau_reio", "n_s", "ln10As"):
            v = p.variant(**{key: 0.9}, status=p.status, reference=p.reference)
            self.assertEqual(v.status, "USER_MODIFIED")
            self.assertFalse(v.reference or v.reference_sigma or v.sigma)
            self.assertNotEqual(v.parameter_hash(), p.parameter_hash())
            self.assertTrue(p.reference)
