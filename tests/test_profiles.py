"""Independent checks on small groups and the full review example."""

from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from random import Random
import unittest

from circulant_echo.profiles import (
    Plan,
    Monitor,
    apply,
    best_baseline,
    convolution,
    dot,
    matmul,
)
from circulant_echo import refine
from tests.oracle import quotient
from tests.test_refinement import canonical, direct


def fixture():
    p = 1009
    w = [int(pow(a, 504, p) == 1) for a in range(p)]
    f = [int(pow(x - 37, 72, p) == 1) for x in range(p)]
    r = Random(9007)
    i = r.randrange(p)
    flipped = f.copy()
    flipped[i] ^= 1
    shuffled = r.sample(f, k=p)
    return w, f, i, flipped, shuffled


def full(w, f):
    return tuple(
        sum(v * f[(x + a) % len(w)] for a, v in enumerate(w)) for x in range(len(w))
    )


def rank(rows):
    basis = {}
    for row in rows:
        row = list(map(Fraction, row))
        for i in range(len(row)):
            a = row[i]
            if not a:
                continue
            if i not in basis:
                basis[i] = [v / a for v in row]
                break
            row = [v - a * b for v, b in zip(row, basis[i])]
    return len(basis)


class Checks(unittest.TestCase):
    def test_signed_carries(self):
        rng = Random(99)
        for p in range(1, 37):
            for limit in (1, 127, 256, 2**91):
                a, b = [
                    [rng.randint(-limit, limit) for i in range(p)] for _ in range(2)
                ]
                self.assertEqual(convolution(a, b), full([a[-i] for i in range(p)], b))

    def test_builders_and_profiles(self):
        rng = Random(88)
        for p, g in [
            (2, 1),
            (3, 2),
            (5, 2),
            (7, 3),
            (11, 2),
            (13, 2),
            (17, 3),
            (19, 2),
            (31, 3),
            (41, 6),
            (61, 2),
            (101, 2),
        ]:
            for h in range(1, p):
                if (p - 1) % h:
                    continue
                w = [pow(a, h, p) - 4 for a in range(p)]
                a = Plan(w, g, method="rows")
                b = Plan(w, g, method="counts")
                self.assertEqual(a.Q, b.Q)
                self.assertEqual(a.h, h)
                self.assertEqual(
                    canonical(a.bins), canonical(direct(w, a.unit[:1] + (0,) * (p - 1)))
                )
                oracle, ids = quotient(w, a.bins)
                perm = [ids[a.bins.index(i)] for i in range(a.q)]
                self.assertEqual(
                    a.Q[0], tuple(tuple(oracle[i][j] for j in perm) for i in perm)
                )
                f = tuple(rng.randrange(-4, 4) for _ in range(p))
                xs = [0, p - 1, 0, p // 2]
                self.assertEqual(
                    a.profiles(f, method="packed"), a.profiles(f, method="sparse")
                )
                t = a.compile(f)
                ix = b.compile(f, xs, method="packed")
                co = (1, 3, 4, -2)
                for step in range(5):
                    self.assertEqual(t.at(step), f)
                    self.assertEqual(ix.at(step), tuple(f[x] for x in xs))
                    self.assertEqual(
                        dot(ix.aggregate(co), a.kernel(step)), dot(co, ix.at(step))
                    )
                    self.assertEqual(dot(t.aggregate(), a.kernel(step)), sum(f))
                    f = full(w, f)

    def test_trace_classification_and_energy(self):
        for p, g in [(3, 2), (5, 2), (7, 3), (11, 2), (13, 2)]:
            w = [int(pow(a, (p - 1) // 2, p) == 1) for a in range(p)]
            a = Plan(w, g)
            for f in product(range(2), repeat=p):
                rows = a.profiles(f, method="sparse")
                sig = [r[1] - r[2] for r in rows]
                u, k = len(set(sig)), sum(f)
                self.assertEqual(canonical(rows), canonical(sig))
                self.assertEqual(canonical(rows), canonical(zip(f, full(w, f))))
                self.assertEqual(sum(x * x for x in sig), k * (p - k))
                self.assertLessEqual(u**3 - u, 12 * k * (p - k))

    def test_general_trace_equivalence(self):
        for p, g in [(5, 2), (7, 3), (11, 2), (13, 2)]:
            for h in range(1, p):
                if (p - 1) % h:
                    continue
                w = [pow(a, h, p) for a in range(p)]
                plan = Plan(w, g)
                cols = [plan.kernel(t) for t in range(plan.q)]
                self.assertEqual(rank(cols), plan.q)
                for f in [
                    tuple(range(p)),
                    (1,) + (0,) * (p - 1),
                    tuple(i % 3 for i in range(p)),
                ]:
                    tape = plan.compile(f)
                    seq = []
                    for t in range(plan.q):
                        seq.append(f)
                        f = full(w, f)
                    self.assertEqual(canonical(zip(*seq)), tape.ids)
        scalar = Plan([3] + [0] * 6, 3)
        self.assertEqual(rank([scalar.kernel(t) for t in range(2)]), 1)

    def test_forcing_and_switching(self):
        rng = Random(871)
        for p, g, h, j in [
            (7, 3, 3, 6),
            (13, 2, 4, 6),
            (31, 3, 10, 15),
            (13, 2, 12, 12),
        ]:
            ops = [[pow(x, s, p) - 3 for x in range(p)] for s in (h, j)]
            a = Plan(ops[0], g, ops[1], method="counts")
            b = Plan(ops[0], g, ops[1], method="rows")
            self.assertEqual(a.Q, b.Q)
            f = tuple(rng.randrange(-5, 6) for _ in range(p))
            sites = rng.sample(range(p), a.h)
            obs = Monitor(a, f, sites)
            tape = a.compile(f)
            kernel = a.unit
            unforced = f
            for _ in range(30):
                op = rng.randrange(2)
                inj = [
                    (rng.randrange(p), rng.randrange(-6, 7))
                    for i in range(rng.randrange(8))
                ]
                f = list(full(ops[op], f))
                for y, v in inj:
                    f[y] += v
                self.assertEqual(obs.step(inj, op), tuple(f[x] for x in sites))
                unforced = full(ops[op], unforced)
                kernel = apply(a.Q[op], kernel)
                self.assertEqual(tape.render(kernel), unforced)

    def test_observation_rank(self):
        for p, g, h in [(5, 2, 2), (7, 3, 3), (7, 3, 2), (13, 2, 6), (13, 2, 4)]:
            w = [pow(x, h, p) for x in range(p)]
            a = Plan(w, g)
            mat = [tuple(w[(y - x) % p] for y in range(p)) for x in range(p)]
            powers = [tuple(tuple(int(y == x) for y in range(p)) for x in range(p))]
            for t in range(1, a.q):
                powers.append(matmul(powers[-1], mat))
            for m in range(1, h + 2):
                for xs in list(combinations(range(p), m))[:10]:
                    self.assertEqual(
                        rank(row[x] for row in powers for x in xs), 1 + a.d * min(m, h)
                    )
        # Neither individual operator separates the common frequency blocks.
        p = 13
        w, v = [[pow(x, s, p) for x in range(p)] for s in (4, 6)]
        a = Plan(w, 2, v)
        self.assertEqual(a.h, 2)
        for m in [1, 2, 3]:
            rs = [tuple(int(i == x) for i in range(p)) for x in range(m)]
            for _ in range(a.q):
                size = rank(rs)
                new = rs + [
                    tuple(
                        sum(r[i] * op[(y - i) % p] for i in range(p)) for y in range(p)
                    )
                    for r in rs
                    for op in (w, v)
                ]
                if rank(new) == size:
                    break
                rs = new
            self.assertEqual(rank(rs), 1 + a.d * min(m, a.h))

    def test_minimum_edit(self):
        for w, g in [
            ([0, 1, 0, 0, 1], 2),
            ([0, 1, 1, 0, 1, 0, 0], 3),
            ([0] + [2] * 6, 3),
        ]:
            p = len(w)
            states = list(product(range(2), repeat=p))
            width = {x: len(set(direct(w, x))) for x in states}
            for cap in {1, 2, 3, 4, p}:
                choices = [x for x in states if width[x] <= cap]
                for f in states:
                    cost, _, _, _, base = best_baseline(w, f, g, cap)
                    self.assertLessEqual(width[base], cap)
                    self.assertEqual(
                        cost, min(sum(a != b for a, b in zip(f, x)) for x in choices)
                    )
                    self.assertEqual(cost, sum(a != b for a, b in zip(f, base)))

    def test_review(self):
        w, f, i, flipped, shuffle = fixture()
        self.assertEqual(i, 342)
        p = len(w)

        def width(w, f):
            return len(set(refine(w, f, 11)))

        plan = Plan(w, 11)
        self.assertEqual([width(w, x) for x in (f, flipped, shuffle)], [15, p, p])
        self.assertEqual(
            [len(plan.compile(x).table) for x in (f, flipped, shuffle)], [9, 15, 46]
        )
        self.assertEqual(width(w, [int(x == 37) for x in range(p)]), 3)
        self.assertEqual(width([0, 2] + w[2:], f), p)
        self.assertEqual(width([0, 1] + [0] * (p - 3) + [1], f), 505)
        for y in (i, 37):
            unique = f.copy()
            unique[y] = 2
            self.assertEqual(width(w, unique), 15 if y == 37 else p)
        counts = Counter()
        for x in range(p):
            data = f.copy()
            data[x] ^= 1
            counts[width(w, data)] += 1
        self.assertEqual(counts, {15: 1, p: p - 1})
        rng = Random(9007)
        rng.randrange(p)
        self.assertEqual({width(w, rng.sample(f, k=p)) for _ in range(100)}, {p})
        self.assertEqual(best_baseline(w, flipped, 11, 15)[:4], (1, 15, 37, 72))
        self.assertEqual(plan.Q[0], ((0, 504, 0), (1, 251, 252), (0, 252, 252)))

    def test_guards(self):
        for bad, root in [([1, 2, 3, 4], 2), ([1, 2, 3], 1), ([1, 0, 0.0], 2)]:
            with self.assertRaises(ValueError):
                Plan(bad, root)
        with self.assertRaises(ValueError):
            Plan(list(range(7)), 3, max_q=4)
        a = Plan([0, 1, 0, 0, 1], 2)
        for badsites in [[], [1, 1], [0, 1, 2], [5]]:
            with self.assertRaises(ValueError):
                Monitor(a, [0] * 5, badsites)
        with self.assertRaises(ValueError):
            a.kernel(-1)


if __name__ == "__main__":
    unittest.main()
