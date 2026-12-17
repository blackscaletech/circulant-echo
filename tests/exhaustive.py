"""Optional exhaustive checks of refinement and the proposed classification."""

from itertools import product
from operator import itemgetter

from circulant_echo import refine
from tests.test_refinement import canonical, direct


def partitions(n, joined=False):
    """Restricted growth strings, optionally requiring 0 and 1 to agree."""
    word = [0] * n

    def visit(i, bound):
        if i == n:
            yield tuple(word)
            return
        for x in range(bound + 1):
            word[i] = x
            yield from visit(i + 1, max(bound, x + 1))

    yield from visit(2 if joined else 1, 1)


def verify_refinement():
    cases = 0
    initial = list(partitions(7))
    for tail in product((-1, 0, 1), repeat=6):
        weights = (0,) + tail
        for labels in initial:
            if canonical(refine(weights, labels, 3)) != direct(weights, labels):
                raise AssertionError((weights, labels))
            cases += 1
    if cases != 639333:
        raise AssertionError(cases)
    print(f"7 sites: {cases:,} direct comparisons passed", flush=True)


def predicted(p, h):
    yield (0,) * p
    yield tuple(range(p))
    for d in range(2, h + 1):
        if h % d == 0:
            for center in range(p):
                yield canonical(pow(x - center, d, p) for x in range(p))


def readers(p, h):
    """Precompute which neighbors belong to each step coset at each site."""
    group = [a for a in range(1, p) if pow(a, h, p) == 1]
    cosets = {tuple(sorted(a * b % p for a in group)) for b in range(1, p)}
    return [
        [itemgetter(*[(x + a) % p for a in block]) for block in sorted(cosets)]
        for x in range(p)
    ]


def equitable(pairs, values, reads, h):
    # Each color uses its own digit in base 2^bit_length(p). Counts never
    # carry. A singleton coset returns one value, not a tuple to be summed.
    for i, j in pairs:
        for left, right in zip(reads[i], reads[j]):
            a, b = left(values), right(values)
            if a != b if h == 1 else sum(a) != sum(b):
                return False
    return True


def verify_families(p, joined, expected):
    configs = [(h, readers(p, h), set()) for h in range(1, p - 1) if (p - 1) % h == 0]
    digits = [1 << (i * p.bit_length()) for i in range(p)]
    total = 0
    for labels in partitions(p, joined):
        total += 1
        values = tuple(map(digits.__getitem__, labels))
        reps = {}
        pairs = []
        for x, label in enumerate(labels):
            y = reps.setdefault(label, x)
            if x != y:
                pairs.append((x, y))
        for h, reads, passed in configs:
            if equitable(pairs, values, reads, h):
                passed.add(labels)
    if total != expected:
        raise AssertionError((total, expected))
    print(f"{p} sites: {total:,} partitions per subgroup, joined={joined}", flush=True)
    for h, _, passed in configs:
        family = set(predicted(p, h))
        want = {c for c in family if not joined or c[0] == c[1]}
        if passed != want:
            raise AssertionError((p, h, next(iter(passed ^ want))))
        print(f"  h={h}: {len(passed)} accepted, {len(family)} in full family")


if __name__ == "__main__":
    verify_refinement()
    verify_families(11, joined=False, expected=678570)
    # Any nondiscrete partition has an equal pair. An affine permutation
    # can move that pair to 0,1 while permuting the step cosets. See docs/partitions.md.
    verify_families(13, joined=True, expected=4213597)
