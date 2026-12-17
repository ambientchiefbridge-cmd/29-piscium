"""Synthetic diagnostics and counterevidence regression tests. Run from repository root."""

import tempfile, unittest
from pathlib import Path
import numpy as np
import acceleration as acc
import cycles, lighttest as lt, widths, replay, guard
from shared import ROOT, design, score, weight, p
import csv


def result(name):
    with (ROOT / "results" / (name + ".csv")).open(encoding="utf8") as f:
        return list(csv.DictReader(f))


class Unit(unittest.TestCase):
    def test_missing_constant_and_polarity(self):
        a = np.array([1.0, 0.0, -1.0])
        with self.assertRaises(ValueError):
            score(a, a * np.nan)
        with self.assertRaises(ValueError):
            score(a * 0, a)
        self.assertEqual(score(a, 2 * a), score(-a, -2 * a))
        with self.assertRaises(ValueError):
            cycles.search(a, np.zeros(3, int), np.ones(3), np.ones((3, 2)))
        with self.assertRaises(ValueError):
            widths.moment(np.ones((1, 401)), 95)

    def test_group_identity_and_gaps(self):
        d = np.array(["a", "a", "a", "b"])
        g = np.array([0, 0, 1, 1])
        t = np.array([1.0, 1.1, 1.3, 7800.0])
        days, T, G, Y = cycles.nights(d, t, g, t[:, None])
        np.testing.assert_allclose(T, [1.05, 1.3, 7800])
        np.testing.assert_allclose(Y[:, 0], T)
        np.testing.assert_allclose(weight(days), [0.5, 0.5, 1.0])

    def test_known_light_time(self):
        r = np.random.default_rng(15)
        t = r.uniform(-3800, 4100, 380)
        g = r.integers(0, 3, len(t))
        f = np.array([1.9833, 2.03597])
        for k in [1.5e-8, -0.5e-8]:
            truth = np.c_[f, k * f]
            y = design(t, truth) @ r.normal(size=(4, 10)) + 3 * g[:, None]
            solution = acc.joint(
                t, g, np.ones(len(t)), y, "common", np.c_[f + 2e-6, np.zeros(2)]
            )
            np.testing.assert_allclose(solution[:, 1] / solution[:, 0], k, atol=4e-11)
            self.assertLess(
                abs(solution[0, 1] / solution[0, 0] - solution[1, 1] / solution[1, 0]),
                1e-20,
            )

    def test_velocity_response(self):
        t = np.array([-3920.0, -3350.0, -1230.0, 1200.0, 2050.0, 3910.0] * 2)
        g = np.repeat([0, 1], 6)
        d = np.array([str(i) for i in range(len(t))])
        dv = 6 * g - 0.65 * t / 365.25
        x = 1 - 0.08 * np.exp(-0.5 * ((p.V - 14.0 - dv[:, None, None]) / 19.0) ** 2)
        x = x + np.random.default_rng(41).normal(0, 2.0e-5, (len(t), 6, 401))
        (rv, shifted, mock), _ = acc.velocities(x, t, d, g, 1.35)
        for y, k in [(rv, -0.65), (shifted - rv, 1.35), (mock, 1.35)]:
            self.assertAlmostEqual(acc.slope(t, y, g, weight(d)), k, delta=0.003)
        with self.assertRaises(ValueError):
            acc.velocities(x * 0, t, d, g, 0.0)

    def test_blended_moment(self):
        raw = np.tile(1 - 0.1 * np.exp(-0.5 * ((p.V - 14) / 12) ** 2), (5, 1))
        for fraction in [0.25, 0.5, 0.75]:
            dv = np.arange(-16.0, 17.0, 8.0)
            y = widths.blend(raw, dv, fraction)
            np.testing.assert_allclose(
                widths.moment(y, 95) - widths.moment(raw, 95),
                fraction * (1 - fraction) * dv**2,
                atol=1.0e-6,
            )

    def test_phase_wrap_and_sum(self):
        self.assertAlmostEqual(lt.angle(np.exp(2j * np.pi * 0.51)), -0.49)
        t = np.linspace(-12.0, 12.0, 1000)
        a, b = 0.918, 1.065
        z1, z2 = 0.8 + 0.9j, -0.4 + 0.2j
        y = lt.waves(t, [a]) @ lt.vec(z1) * (lt.waves(t, [b]) @ lt.vec(z2))
        fit = np.linalg.lstsq(lt.waves(t, [a + b, b - a]), y, rcond=None)[0]
        np.testing.assert_allclose(fit[:2], lt.vec(-0.5j * z1 * z2), atol=1e-12)
        self.assertAlmostEqual(np.linalg.norm(fit[2:]), np.linalg.norm(fit[:2]))

    def test_no_future_spectra(self):
        for r in result("pretransfer"):
            self.assertEqual(int(r["trainDates"]), 98)
            self.assertLess(
                float(r["lastSpectrum"]),
                lt.parts(r["source"], int(r["degree"]), 42)[0].min(),
            )

    def test_wavelength_registration(self):
        rows = p.read("headers")
        self.assertEqual(len(rows), 272)
        self.assertEqual({r["system"] for r in rows}, {"BARYCENT"})
        self.assertEqual(
            sum(
                r["field"] == "WAVE_AIR" and 83 < float(r["shiftKmS"]) < 84
                for r in rows
            ),
            2,
        )

    def test_figure(self):
        import figure

        self.assertEqual(
            figure.render(ROOT / "results"), (ROOT / "velocity.svg").read_bytes()
        )

    def test_guard_boundary(self):
        guard.validate("data", 5000000)
        for name, size in [
            ("data", 5000001),
            ("study/south.npz", 134),
            ("study/__pycache__/a.pyc", 55),
        ]:
            with self.assertRaises(ValueError):
                guard.validate(name, size)

    def test_compare_fails_closed(self):
        with tempfile.TemporaryDirectory() as tmp:
            a = Path(tmp) / "a"
            b = Path(tmp) / "b"
            a.write_text("f,q\n2,3e-8\n")
            for v in [
                "f,q\n2,3e-8\n2,3e-8\n",
                "f,q\n2,NaN\n",
                "f,q\n2,2e-8\n",
                "f,r\n2,3e-8\n",
                "f,q\n2\n",
            ]:
                b.write_text(v)
                with self.assertRaises(ValueError):
                    replay.compare(a, b)

    def test_astrometry_disagreement(self):
        rows = result("sky")
        self.assertEqual([q["flag"] for q in rows[:4]], ["1", "0", "1", "0"])
        self.assertAlmostEqual(
            float(rows[-1]["chi2"]), float(rows[-1]["referenceChi2"]), delta=0.01
        )

    def test_preserve_failures(self):
        era = [
            r
            for r in p.read("eras")
            if r["model"] == "omitted" and float(r["gain"]) < 0
        ]
        self.assertEqual(
            {(r["group"], r["term"], r["first"]) for r in era},
            {
                ("new", "A", "2004"),
                ("new", "B", "2004"),
                ("new", "B", "2024"),
                ("isolated", "B", "2004"),
                ("isolated", "B", "2024"),
            },
        )
        self.assertEqual(sum(float(r["score"]) < 0 for r in result("motion_eras")), 5)
        self.assertEqual(len(result("broad")), 84)
        self.assertEqual(
            sum(r["control"] == "signed dates" for r in result("broad")), 28
        )
        self.assertEqual(len(result("widths")), 81)
        self.assertEqual(len(result("twins")), 27)
        self.assertEqual(len(result("pretransfer")), 48)
        self.assertEqual(len(result("product_blocks")), 18)


if __name__ == "__main__":
    unittest.main()
