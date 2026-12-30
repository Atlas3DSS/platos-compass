"""Reproducible synthetic tests for the public two-arm diagnostic."""

import itertools
import json
import math
import unittest
from dataclasses import replace

from platos_compass import BatonPair, BatonReading, optimal_opening


def read(plan, left, right, center=None):
    """Measure supplied ticks or intervals without implicit zero filling."""

    def sample(side, v):
        """Build a distinct named observation."""
        interval = (v, v) if type(v) is int else v
        return BatonReading(plan.pin, side, side + "1", interval, 1)

    return plan.observe(
        sample("left", left),
        sample("right", right),
        None if center is None else sample("center", center),
    )


class CompassTests(unittest.TestCase):
    """Challenge recovery, geometry, noise assumptions and missing data."""

    def setUp(self):
        """Start in an affine chart. The bound is part of the fixture."""
        self.p = BatonPair(
            "plane",
            "x_y",
            math.sqrt(2),
            90,
            curvature_bound=0,
            bound_receipt="affine",
        )

    def test_chord(self):
        """Verify equal radii and the conditional two-radius bound."""
        for angle in range(181):
            for r in (0.25, 1.0, 2.0, 12.0):
                left, h = replace(self.p, radius=r, opening_deg=angle).points()
                self.assertAlmostEqual(math.dist((0.0, 0.0), left), r)
                self.assertAlmostEqual(math.dist((0.0, 0.0), h), r)
                chord = 2 * r * math.sin(math.radians(angle / 2))
                self.assertAlmostEqual(math.dist(left, h), chord)
                self.assertLessEqual(math.dist(left, h), 2 * r)

    def test_example(self):
        """Recover an affine direction and reflect its sideways component."""
        out = read(self.p, 11, 15, 10)
        self.assertAlmostEqual(out["strength"], math.sqrt(13))
        self.assertAlmostEqual(
            out["heading_deg"], math.degrees(math.atan2(2, 3))
        )
        self.assertIsNone(out["rise_deg"])
        self.assertFalse(out["live_activation"])
        tilt = read(replace(self.p, vertical_scale=0.1), 15, 11, 10)
        self.assertAlmostEqual(tilt["heading_deg"], -out["heading_deg"])
        self.assertAlmostEqual(
            tilt["rise_deg"], math.degrees(math.atan(0.1 * math.sqrt(13)))
        )

    def test_distinct_missing_and_unresolved(self):
        """Keep paid missing reads separate from a valid narrow margin."""
        x = read(self.p, None, 4, 3)
        self.assertEqual((x["reason"], x["spent"]), ("missing_pole", 3))
        self.assertIsNone(x["delta"])
        q = read(self.p, 11, 15)
        self.assertEqual((q["spent"], q["relation"]), (2, "right"))
        self.assertAlmostEqual(q["side_slope"][0], 2.0)
        self.assertIsNone(q["forward_slope"])
        self.assertIsNone(q["heading_deg"])
        p = replace(self.p, margin=2)
        self.assertEqual(read(p, (0, 1), (1, 2))["relation"], "within_margin")
        self.assertEqual(read(p, (0, 1), (1, 3))["relation"], "unknown")

    def test_same_samples_opposite_slopes(self):
        """Demonstrate why a secant is not always a tangent."""
        # f(u)=u and g(u)=2u^2-u agree at u=0 and u=1.
        for u in (0.0, 1.0):
            self.assertEqual(u, 2 * u * u - u)
        p = replace(self.p, curvature_bound=None, bound_receipt=None)
        self.assertEqual(read(p, 1, 1, 0)["reason"], "secants_only")
        p = replace(p, curvature_bound=4, bound_receipt="quadratic")
        self.assertEqual(read(p, 1, 1, 0)["reason"], "zero_in_box")
        self.assertIsNone(read(p, 1, 1, 0)["heading_deg"])

    def test_rank_defects(self):
        """Reject coincident and opposite arms for full recovery."""
        for a in (0.0, 1e-12, 180.0, 180.0 - 1e-12):
            self.assertIsNone(
                read(replace(self.p, opening_deg=a), 1, 1, 0)["heading_deg"]
            )
        p = replace(self.p, opening_deg=180)
        self.assertEqual(read(p, -1, 1, 0)["relation"], "right")
        self.assertIsNone(read(self.p, (0, 1), 2, (0, 6))["heading_deg"])

    def test_angle(self):
        """Compare analytic openings with direct variance minimization."""
        for rho, center, weight in [
            (0, 0, 1),
            (0.8, 0, 1),
            (0, 1, 1),
            (0, 0, 4),
        ]:
            angle = optimal_opening(
                correlation=rho, center_variance=center, side_weight=weight
            )

            def risk(a):
                """Trace of weighted noise covariance at unit radius."""
                t = math.radians(a / 2)
                return (
                    (1 + rho + 2 * center) / math.cos(t) ** 2
                    + weight * (1 - rho) / math.sin(t) ** 2
                ) / 2

            self.assertLessEqual(
                risk(angle), min(map(risk, range(1, 180))) + 1e-12
            )
        self.assertAlmostEqual(optimal_opening(), 90.0)
        self.assertAlmostEqual(optimal_opening(correlation=0.8), 60.0)

    def test_adversarial(self):
        """Reject wrong plans, duplicate IDs and malformed readings."""
        a = BatonReading(self.p.pin, "left", "a", (1, 2), 3)
        b = replace(a, side="right", receipt="b")
        for bad in (
            replace(b, side="left"),
            replace(b, pin="a" * 64),
            replace(b, receipt="a"),
        ):
            with self.assertRaises(ValueError):
                self.p.observe(a, bad)
        for x in (True, -1, 0, math.nan, math.inf):
            with self.assertRaises(ValueError):
                replace(self.p, radius=x)
        for bad in (
            dict(correlation=1),
            dict(correlation=-1),
            dict(center_variance=-1),
            dict(side_weight=0),
        ):
            with self.assertRaises(ValueError):
                optimal_opening(**bad)
        for interval in ((2, 1), [1, 1], (True, 0), (0, 2**55)):
            with self.assertRaises(ValueError):
                replace(a, interval=interval)
        with self.assertRaises(ValueError):
            replace(self.p, bound_receipt=None)
        with self.assertRaises(ValueError):
            replace(a, price=False)
        self.assertNotEqual(self.p.pin, replace(self.p, scope="other").pin)
        json.dumps(self.p.observe(a, b), allow_nan=False)

    def test_bounded_quadratics(self):
        """Replay every declared field and signed measurement corner."""
        tally = [0, 0, 0]
        for angle, r in itertools.product(range(1, 180), (0.5, 1.0, 2.0, 4.0)):
            p = replace(
                self.p,
                radius=r,
                opening_deg=angle,
                curvature_bound=6,
                bound_receipt="diagonal",
            )
            for gx, gy in [(0, 0), (2, 0), (-4, 2), (15, 4)]:
                for xx, yy in [(0, 0), (6, -6), (-6, -6)]:
                    z = [
                        gx * x + gy * y + (xx * x * x + yy * y * y) / 2
                        for x, y in p.points()
                    ] + [0.0]
                    for eps in itertools.product((-1, 1), repeat=3):
                        samples = [
                            (math.floor(v + e - 1), math.ceil(v + e + 1))
                            for v, e in zip(z, eps)
                        ]
                        out = read(p, *samples)
                        for true, (lo, hi) in zip(
                            (gx, gy), out["gradient_box"]
                        ):
                            self.assertTrue(lo - 1e-9 <= true <= hi + 1e-9)
                        a = out["heading_deg"]
                        if a is None:
                            tally[1] += 1
                        else:
                            tally[0] += 1
                            h = math.radians(a)
                            self.assertGreater(
                                gx * math.cos(h) + gy * math.sin(h), 0
                            )
                        wrong = replace(
                            p, curvature_bound=0, bound_receipt="stale"
                        )
                        h = read(wrong, *samples)["heading_deg"]
                        if h is not None:
                            t = math.radians(h)
                            tally[2] += int(
                                gx * math.cos(t) + gy * math.sin(t) <= 0
                            )
        self.assertEqual(sum(tally[:2]), 68736)
        self.assertGreater(tally[0], 0)
        self.assertGreater(tally[1], 0)
        self.assertGreater(tally[2], 0)
        print("issued, held, false with stale bound:", tally)


if __name__ == "__main__":
    unittest.main()
