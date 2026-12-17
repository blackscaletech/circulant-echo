"""Finite bounds on the diversity of trajectories from binary input."""

from dataclasses import dataclass
from fractions import Fraction
from math import comb, prod


@dataclass(frozen=True)
class TraceBounds:
    """Worst-case trace cap and probability bounds under independent fair bits.

    If marks is supplied, only max_distinct conditions on that population.
    No probabilities for fixed populations are returned.
    """

    max_distinct: int
    pair_collision_upper: Fraction
    expected_distinct_lower: Fraction
    all_distinct_probability_lower: Fraction


def _cap(p, d, k):
    if k is None:
        k = p // 2
    if type(k) is not int or not 0 <= k <= p:
        raise ValueError("marks must lie between zero and the ring length")
    k = min(k, p - k)
    if not k:
        return 1
    if d == 1:
        return 2
    if d != 2:
        return min(p, comb(k + d - 1, d - 1) + comb(k + d - 2, d - 1))
    low, high = 1, min(p, 2 * k + 1)
    while low < high:
        u = (low + high + 1) // 2
        if u**3 - u <= 12 * k * (p - k):
            low = u
        else:
            high = u - 1
    return low


def binary_bounds(plan, marks=None):
    """Bound exact trace counts for one non-scalar integer operator.

    The probability model always uses independent fair bits. Restricting the
    population changes only max_distinct. See docs/collisions.md for the proof.
    """
    if len(plan.Q) != 1 or not any(plan.Q[0][0][1:]):
        raise ValueError("choose a single operator with a nonzero off-origin step")
    p, d, b = plan.p, plan.d, plan.bins
    cap = _cap(p, d, marks)
    # Compare sites 0 and 1. With y = 1-z, differences are z-1 and z.
    edges = [[0] * d for _ in range(d)]
    for z in range(2, p):
        i, j = b[z] - 1, b[z - 1] - 1
        if i != j:
            edges[i][j] += 1
            edges[j][i] += 1
    # The d star integrals have even powers after rounding down. Cache the
    # dyadic moments locally, so reuse does not retain previous large plans.
    moments = {}

    def moment(m):
        t = d * m // 4
        if t not in moments:
            moments[t] = Fraction(comb(2 * t, t), 1 << (2 * t))
        return moments[t]

    stars = sum(prod(moment(m) for m in row) for row in edges)
    pair = Fraction(stars, 2 * d)
    collisions = comb(p, 2) * pair
    expected = max(Fraction(1), p - collisions, p * p / (p + 2 * collisions))
    return TraceBounds(cap, pair, expected, max(Fraction(0), 1 - collisions))
