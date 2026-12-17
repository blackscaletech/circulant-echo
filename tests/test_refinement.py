"""Compare the proposed refinement with direct weighted color refinement."""

import unittest
from fractions import Fraction
from random import Random

from circulant_echo import refine
from tests.oracle import quotient


def canonical(labels):
    """Rename classes by order of first occurrence."""
    index = {}
    return tuple(index.setdefault(x, len(index)) for x in labels)


def direct(weights, labels):
    """Split by the vector of sums into each current class until stable."""
    p = len(weights)
    groups = canonical(labels)
    while True:
        width = max(groups) + 1
        signatures = []
        for x in range(p):
            totals = [0] * width
            for y, group in enumerate(groups):
                totals[group] += weights[(y - x) % p]
            signatures.append((groups[x], tuple(totals)))
        updated = canonical(signatures)
        if updated == groups:
            return groups
        groups = updated


def examples():
    """Deterministic tests with symmetry, broken symmetry and signed weights."""
    rng = Random(0)
    roots = [
        (2, 1),
        (3, 2),
        (5, 2),
        (7, 3),
        (11, 2),
        (13, 2),
        (17, 3),
        (19, 2),
        (23, 5),
        (29, 2),
        (31, 3),
        (37, 2),
        (41, 6),
        (53, 2),
        (61, 2),
        (97, 5),
        (101, 2),
    ]
    for p, root in roots:
        for h in range(1, p):
            if (p - 1) % h:
                continue
            weights = [pow(a, h, p) - 2 for a in range(p)]
            for d in range(1, h + 1):
                if h % d:
                    continue
                center = rng.randrange(p)
                colors = [pow(x - center, d, p) for x in range(p)]
                for _ in range(2):
                    merge = [rng.randrange(3) for _ in range(p)]
                    yield weights, [merge[i] for i in colors], root
                yield weights, colors, root
                yield weights, [p] + colors[1:], root
        for _ in range(10):
            yield (
                [rng.randrange(-2, 3) for _ in range(p)],
                [rng.randrange(2) for _ in range(p)],
                root,
            )


class RefinementTests(unittest.TestCase):
    def test_example(self):
        weights = [int(i in {1, 2, 4}) for i in range(7)]
        labels = [1, 0, 0, 0, 0, 0, 0]
        for g in (3, 5):
            result = refine(weights, labels, g)
            self.assertEqual(canonical(result), (0, 1, 1, 2, 1, 2, 2))

    def test_uniform_and_unmarked(self):
        labels = ("x", "y", "z", "y", "x")
        self.assertEqual(refine([8, -1, -1, -1, -1], labels, 2), labels)
        self.assertEqual(refine(range(5), [None] * 5, 2), (None,) * 5)

    def test_exact_fractions(self):
        w = [Fraction(1, a) for a in (1, 2, 3, 3, 2)]
        c = [0, 1, 0, 0, 0]
        self.assertEqual(canonical(refine(w, c, 2)), direct(w, c))

    def test_bad_input(self):
        for n, g in [(9, 2), (8, 3), (7, 2), (1, 0), (0, 0), (5, 0)]:
            with self.assertRaises(ValueError):
                refine([0] * n, [0] * n, g)
        with self.assertRaises(ValueError):
            refine([0] * 7, [0] * 5, 3)

    def test_quotient(self):
        w = [0, 1, 1, 0, 1, 0, 0]
        groups = [0, 1, 1, 2, 1, 2, 2]
        matrix, _ = quotient(w, groups)
        self.assertEqual(matrix, [[0, 3, 0], [0, 1, 2], [1, 1, 1]])
        with self.assertRaises(ValueError):
            quotient(w, [1, 0, 0, 0, 0, 0, 0])

    def test_generated_examples(self):
        total = 0
        for weights, labels, root in examples():
            result = canonical(refine(weights, labels, root))
            self.assertEqual(result, direct(weights, labels), (weights, labels, root))
            total += 1
        self.assertEqual(total, 1650)


if __name__ == "__main__":
    unittest.main()
