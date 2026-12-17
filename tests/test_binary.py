"""Check the binary fast path with signed, directed and switching operators."""

import unittest
from itertools import product
from random import Random
from circulant_echo.profiles import Plan, Traces, apply
from circulant_echo.binary import compile_binary as binary
from tests.test_profiles import fixture, full


class BinaryChecks(unittest.TestCase):
    def test_all_small(self):
        for p, g in [(3, 2), (5, 2), (7, 3), (11, 2)]:
            w = [2] + [3 if pow(x, (p - 1) // 2, p) == 1 else -1 for x in range(1, p)]
            a = Plan(w, g)
            for f in product((0, 1), repeat=p):
                t = binary(a, f)
                b = binary(a, f, "packed")
                for i in range(4):
                    self.assertEqual(t.at(i), f)
                    self.assertEqual(b.at(i), f)
                    f = full(w, f)

    def test_outlier_and_switches(self):
        w, f, i, flip, shuffle = fixture()
        a = Plan(w, 11, [-1] + [3 - 5 * x for x in w[1:]])
        self.assertIsInstance(binary(a, w), Traces)
        rng = Random(24)
        for v in (
            f,
            flip,
            shuffle,
            w,
            [0] * a.p,
            [1] * a.p,
            [rng.randrange(2) for _ in w],
        ):
            t = binary(a, v)
            b = a.compile(v)
            k = a.unit
            for i in range(50):
                self.assertEqual(t.render(k), b.render(k))
                k = apply(a.Q[rng.randrange(2)], k)
        with self.assertRaises(ValueError):
            binary(a, [2] * len(w))
        with self.assertRaises(ValueError):
            binary(Plan([1] * 7, 3), [0] * 7)
