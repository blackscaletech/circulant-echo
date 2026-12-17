"""Direct finite checks of both kinds of bounds and API contracts."""

from fractions import Fraction
from itertools import product
import unittest

from circulant_echo import Plan, Monitor, binary_bounds, compile_binary, dot
from examples.demo import sample
from tests.test_profiles import fixture, full


class Bounds(unittest.TestCase):
    def test_exact_distribution(self):
        # Determine equality ONLY by direct powers, without profile coordinates.
        for p, root in [(3, 2), (5, 2), (7, 3), (11, 2)]:
            for d in range(1, p):
                if (p - 1) % d:
                    continue
                w = [int(pow(x, (p - 1) // d, p) == 1) for x in range(p)]
                plan = Plan(w, root)
                cert = binary_bounds(plan)
                collisions = total = all_unique = 0
                caps = [binary_bounds(plan, k).max_distinct for k in range(p + 1)]
                for f in product((0, 1), repeat=p):
                    frames = [f]
                    for _ in range(d):
                        frames.append(full(w, frames[-1]))
                    rows = list(zip(*frames))
                    u = len(set(rows))
                    total += u
                    collisions += rows[0] == rows[1]
                    all_unique += u == p
                    self.assertLessEqual(u, caps[sum(f)])
                    self.assertEqual(plan.compile(f).distinct, u)
                self.assertLessEqual(
                    Fraction(collisions, 2**p), cert.pair_collision_upper
                )
                self.assertGreaterEqual(
                    Fraction(total, 2**p), cert.expected_distinct_lower
                )
                self.assertGreaterEqual(
                    Fraction(all_unique, 2**p), cert.all_distinct_probability_lower
                )

    def test_example(self):
        w, f = sample()
        self.assertEqual(f, tuple(fixture()[-1]))
        plan = Plan(w, 11)
        self.assertEqual(binary_bounds(plan, 72).max_distinct, 93)
        self.assertEqual(binary_bounds(plan).max_distinct, 145)
        first, second = plan.compile(f), compile_binary(plan, f)
        self.assertEqual(first.distinct, 46)
        self.assertEqual(second.distinct, 46)
        self.assertEqual(list(first.frames(20)), list(second.frames(20)))
        self.assertEqual(second.at(200), first.at(200))
        self.assertEqual(dot(first.aggregate(), plan.kernel(200)), 72 * 504**200)
        plan6 = Plan([int(pow(i, 168, 1009) == 1) for i in range(1009)], 11)
        self.assertGreater(
            binary_bounds(plan6).all_distinct_probability_lower, Fraction(77, 100)
        )

    def test_guards_and_empty_selection(self):
        scalar = Plan([2] + [0] * 6, 3)
        with self.assertRaises(ValueError):
            binary_bounds(scalar)
        a = Plan([0, 1, 1, 0, 1, 0, 0], 3)
        t = a.compile([1] * 7, [])
        self.assertEqual(t.at(10), ())
        self.assertEqual(t.aggregate(), (0, 0, 0))
        with self.assertRaises(ValueError):
            a.kernel(1, -1)
        with self.assertRaises(ValueError):
            list(a.kernels(-1))
        with self.assertRaises(ValueError):
            binary_bounds(a, 8)
        with self.assertRaises(ValueError):
            a.compile([1] * 7, method="unknown")
        mon = Monitor(a, [1] * 7, [0, 1])
        with self.assertRaises(ValueError):
            mon.step([(7, 3)])
        self.assertEqual(mon.read(), (1, 1))
        with self.assertRaises(ValueError):
            mon.step(op=-1)
        self.assertEqual(mon.read(), (1, 1))
