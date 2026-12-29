import unittest
import numpy as np
from plot import demo, render, gap_values, plt


class Checks(unittest.TestCase):
    def setUp(self):
        self.d = demo()

    def tearDown(self):
        plt.close("all")

    def test_signs(self):
        g = self.d["gap"]
        np.testing.assert_allclose(gap_values(g), [30, 20, 50])
        np.testing.assert_allclose(gap_values(g.iloc[::-1]), [-30, -20, -50])

    def test_restart(self):
        a = render("cycling", self.d["cycling"]).axes[0]
        self.assertFalse(
            any(min(l.get_xdata()) <= 24 and max(l.get_xdata()) >= 25 for l in a.lines)
        )
        self.assertEqual(
            sum(len(l.get_xdata()) for l in a.lines if len(l.get_xdata()) > 2), 240
        )

    def test_drt(self):
        f = render("drt", self.d["drt"])
        a, b, r = f.axes[:3]
        self.assertTrue(a.get_shared_x_axes().joined(a, b))
        self.assertTrue(a.get_shared_y_axes().joined(a, r))
        self.assertTrue(np.ma.getmaskarray(a.collections[0].get_array()).any())

    def test_invalid(self):
        for k, col in [
            ("drt", "tau_s"),
            ("ragone", "power_W_kg"),
            ("nyquist", "frequency_Hz"),
        ]:
            t = self.d[k].copy()
            t.loc[0, col] = 0
            with self.assertRaises(ValueError):
                render(k, t)
        for k in ["pdos", "free_energy"]:
            with self.assertRaises(ValueError):
                render(k, self.d[k].iloc[1:])

    def test_markers(self):
        for style in ["flat", "sphere", "gradient"]:
            a = render("ragone", self.d["ragone"], style=style).axes[0]
            self.assertEqual(len(a.collections), 2 if style == "flat" else 24)
            self.assertEqual(a.get_xscale(), "log")

    def test_impedance(self):
        a = render("nyquist", self.d["nyquist"]).axes[0]
        self.assertEqual(a.get_aspect(), 1)
        self.assertEqual(a.child_axes[0].get_aspect(), 1)
        self.assertGreater(min(a.lines[0].get_ydata()), 0)


if __name__ == "__main__":
    unittest.main()
