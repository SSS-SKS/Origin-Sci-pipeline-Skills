import unittest
from tempfile import TemporaryDirectory
import plot_dft as d
from pathlib import Path
import numpy as np
from scipy.stats import linregress


class TestPlots(unittest.TestCase):
    def setUp(self):
        folder = TemporaryDirectory()
        self.addCleanup(folder.cleanup)
        self.addCleanup(d.plt.close, "all")
        self.p = Path(folder.name) / "inputs"
        d.demo(self.p)

    def test_center(self):
        self.assertAlmostEqual(d.center(np.array([-3, -1, 2]), np.ones(3)), -.5)
        with self.assertRaises(ValueError):
            d.center(np.arange(3), np.zeros(3))

    def test_ols(self):
        x, y = np.arange(5), np.array([1, 3, 4, 6, 11])
        u, line, h, m, b = d.fit(x, y)
        ref = linregress(x, y)
        self.assertAlmostEqual(m, ref.slope)
        self.assertAlmostEqual(b, ref.intercept)
        self.assertAlmostEqual(h[0], 3.182446305 * ref.intercept_stderr)
        with self.assertRaises(ValueError):
            d.fit(x[:2], y[:2])

    def test_spin(self):
        ax = d.render("pdos", self.p, .005).axes[0]
        self.assertLessEqual(max(ax.lines[3].get_ydata()), 0)
        df = d.pd.read_csv(self.p / "pdos.csv")
        df["down"] *= -1
        df.to_csv(self.p / "pdos.csv", index=False)
        with self.assertRaises(ValueError):
            d.render("pdos", self.p, .005)

    def test_cohp(self):
        ax = d.render("cohp", self.p, .005).axes[0]
        raw = d.pd.read_csv(self.p / "cohp.csv")
        np.testing.assert_allclose(ax.lines[-1].get_ydata(), -raw.cohp)

    def test_neb(self):
        ax = d.render("neb", self.p, .005).axes[0]
        self.assertIn("0.62 eV", [a.get_text() for a in ax.texts])
        self.assertLessEqual(max(ax.lines[0].get_ydata()), .6200001)

    def test_grid(self):
        f = self.p / "volcano.csv"
        d.pd.read_csv(f).iloc[1:].to_csv(f, index=False)
        with self.assertRaises(ValueError):
            d.render("volcano", self.p, .005)

    def test_threshold(self):
        with self.assertRaises(ValueError):
            d.render("charge", self.p, 20.)

    def test_steps(self):
        ax = d.render("free_energy", self.p, .005).axes[0]
        self.assertIn("+0.65 eV", [a.get_text() for a in ax.texts])
        self.assertEqual(len(ax.child_axes), 3)


if __name__ == "__main__":
    unittest.main()
