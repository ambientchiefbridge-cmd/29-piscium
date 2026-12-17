"""Unit checks for the phase and header diagnostics."""

import unittest, csv
import numpy as np
import oc, phaseplot
from shared import ROOT, design


def read(name):
    with (ROOT / "results" / (name + ".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


class Delay(unittest.TestCase):
    def test_sign_gaps_and_polarity(self):
        rng = np.random.default_rng(50)
        t = np.r_[np.arange(4) * 0.03, np.arange(5) * 0.01 + 5000]
        b = rng.normal(size=(4, 47))
        m = np.array([[1.98331, 3.4e-8], [2.03593, 2.6e-8]])
        H = oc.shapes(t, m, b)
        for delays in [[0.2, -0.45], [0.6, 0.99], [0.0, 0.0]]:
            phi = (
                2
                * np.pi
                * (t[:, None] * m[:, 0] + 0.5 * t[:, None] ** 2 * m[:, 1] - delays)
            )
            y = np.sin(phi) @ b[::2] + np.cos(phi) @ b[1::2]
            z, _ = oc.fit_lags(y, H, np.ones(len(t)))
            np.testing.assert_allclose(oc.lag(z), oc.wrap(np.array(delays)), atol=1e-9)
            rev, _ = oc.fit_lags(-y, H, np.ones(len(t)))
            np.testing.assert_allclose(rev, -z, atol=1e-10)
        with self.assertRaises(ValueError):
            oc.fit_lags(y, H * 0, np.ones(len(t)))
        with self.assertRaises(ValueError):
            oc.fit_lags(y * np.nan, H, np.ones(len(t)))

    def test_wrap(self):
        np.testing.assert_allclose(
            oc.wrap(np.array([-0.51, 0.5, 0.51, 1.51])), [0.49, -0.5, -0.49, -0.49]
        )

    def test_inventory(self):
        for k, n in [
            ("oc_dates", 278),
            ("oc_years", 46),
            ("oc_eras", 32),
            ("clock", 312),
        ]:
            self.assertEqual(len(read(k)), n)
        self.assertEqual(len(set(r["epoch"] for r in read("oc_dates"))), 137)
        self.assertEqual(
            sum(int(r["n"]) for r in read("oc_dates") if r["wave"] == "A"), 312
        )
        self.assertTrue(
            all(r["lo"] == "" for r in read("oc_years") if int(r["dates"]) < 3)
        )
        self.assertTrue(all(abs(float(r["bjdSec"])) < 0.002 for r in read("clock")))
        self.assertEqual(
            phaseplot.render(ROOT / "results"), (ROOT / "oc.svg").read_bytes()
        )

    def test_limits(self):
        with (ROOT / "catalogs/refs.csv").open(encoding="utf8") as f:
            bib = [r["bibcode"] for r in csv.DictReader(f)]
        with (ROOT / "catalogs/screen.csv").open(encoding="utf8") as f:
            records = list(csv.DictReader(f))
        self.assertEqual([r["bibcode"] for r in records], bib)
        self.assertEqual(len(bib), 234)
        self.assertTrue(
            all(
                bool(r["abstractSHA256"]) == (r["abstractSource"] != "unavailable")
                for r in records
            )
        )
        self.assertIn(
            "4885       <0.20",
            (ROOT / "catalogs/wendker3697.txt").read_text(encoding="utf8"),
        )
        self.assertTrue(all(r["phase"] for r in read("oc_eras")))


if __name__ == "__main__":
    unittest.main()
