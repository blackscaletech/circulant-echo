"""Exact impulse quotients and trajectory profiles for integer prime rings.

The sign convention is (Tf)[x] = sum(w[a] * f[x+a]). All indexes wrap.
"""

from collections import Counter
from math import lcm

from .refinement import _offsets, _period


def integers(xs, p=None):
    xs = tuple(xs)
    if (p is not None and len(xs) != p) or any(type(x) is not int for x in xs):
        raise ValueError("expected a vector of Python integers of the right length")
    return xs


def _convolution(a, b):
    """Exact signed cyclic convolution by carry-free Kronecker substitution."""
    n = len(a)
    if not n or n != len(b):
        raise ValueError("equal, positive lengths required")
    lo, low = min(a), min(b)
    bound = n * (max(a) - lo) * (max(b) - low)
    base = lo * sum(b) + low * sum(a) - n * lo * low
    if not bound:
        return (base,) * n
    size = (bound.bit_length() + 7) // 8

    def encode(xs, floor):
        return int.from_bytes(
            b"".join((x - floor).to_bytes(size, "little") for x in xs), "little"
        )

    buf = (encode(a, lo) * encode(b, low)).to_bytes(2 * n * size, "little")
    coeff = [
        int.from_bytes(buf[i : i + size], "little") for i in range(0, len(buf), size)
    ]
    return tuple(base + x + y for x, y in zip(coeff, coeff[n:]))


def convolution(a, b):
    """Return cyclic convolution with index x-y. Reverse the offsets for Tf."""
    return _convolution(integers(a), integers(b))


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def apply(matrix, vector):
    return tuple(dot(row, vector) for row in matrix)


def matmul(a, b):
    bt = tuple(zip(*b))
    return tuple(tuple(dot(row, col) for col in bt) for row in a)


def power(matrix, start, t):
    if type(t) is not int or t < 0:
        raise ValueError("time must be a nonnegative integer")
    while t:
        if t & 1:
            start = apply(matrix, start)
        t //= 2
        if t:
            matrix = matmul(matrix, matrix)
    return start


def make_bins(order, d):
    bins = [0] * (len(order) + 1)
    for i, x in enumerate(order):
        bins[x] = 1 + i % d
    return tuple(bins)


def orbit_matrix(w, order, bins, d):
    """One row per representative. Works for finer subgroups too."""
    p = len(w)
    nz = [(a, v) for a, v in enumerate(w) if v]
    mat = []
    for x in [0] + order[:d]:
        row = [0] * (d + 1)
        for a, v in nz:
            row[bins[(x + a) % p]] += v
        mat.append(tuple(row))
    return tuple(mat)


def counts(bins, d):
    """Multiplicity table for z and z-1, excluding 0 and 1."""
    tab = [[0] * d for _ in range(d)]
    for z in range(2, len(bins)):
        tab[bins[z] - 1][bins[z - 1] - 1] += 1
    return tab


def fast_matrix(w, order, d, tab):
    """Build all nonzero-class blocks by d exact cyclic correlations."""
    h = (len(w) - 1) // d
    vals = [w[x] for x in order[:d]]
    mat = [[w[0]] + [h * v for v in vals]]
    mat.extend([w[-x]] + [0] * d for x in order[:d])
    for delta, row in enumerate(tab):
        corr = _convolution([row[-j] for j in range(d)], vals)
        for i, v in enumerate(corr):
            mat[i + 1][1 + (i + delta) % d] = v + (0 if delta else w[0])
    return tuple(map(tuple, mat))


class Plan:
    """Shared orbits for any listed operators. Estimate d before allocating Q."""

    def __init__(self, weights, generator, *others, method="auto", max_q=256):
        self.p = p = len(weights)
        order = _offsets(p, generator)
        ops = [integers(w, p) for w in (weights,) + others]
        self.d = d = lcm(*(_period([w[x] for x in order]) for w in ops))
        self.q = d + 1
        self.h = (p - 1) // d
        if max_q is not None and (type(max_q) is not int or max_q < 1):
            raise ValueError("max_q must be a positive integer or None")
        if max_q is not None and self.q > max_q:
            raise ValueError("large quotient, use direct convolution or raise max_q")
        self.bins = b = make_bins(order, d)
        if method == "auto":
            # Prefer sparse representative rows when work is near-linear.
            density = sum(sum(v != 0 for v in w) for w in ops)
            method = (
                "counts" if d >= 8 and d * d * len(ops) < density * d // 8 else "rows"
            )
        if method == "rows":
            self.Q = [orbit_matrix(w, order, b, d) for w in ops]
        elif method == "counts":
            tab = counts(b, d)
            self.Q = [fast_matrix(w, order, d, tab) for w in ops]
        else:
            raise ValueError("expected rows, counts or auto")
        self.sums = [sum(w) for w in ops]
        self.unit = (1,) + (0,) * d

    def _check_op(self, op):
        if type(op) is not int or not 0 <= op < len(self.Q):
            raise ValueError("operator index is out of range")

    def kernel(self, t, op=0):
        """Compute the coefficients at time t by repeated squaring."""
        self._check_op(op)
        return power(self.Q[op], self.unit, t)

    def advance(self, kernel, op=0):
        """Apply one listed operator to the current impulse response."""
        self._check_op(op)
        return apply(self.Q[op], integers(kernel, self.q))

    def kernels(self, steps, op=0):
        """Yield time 1 through steps for a single operator."""
        self._check_op(op)
        if type(steps) is not int or steps < 0:
            raise ValueError("steps must be a nonnegative integer")
        v = self.unit
        for _ in range(steps):
            v = apply(self.Q[op], v)
            yield v

    def profiles(self, f, sites=None, method="auto"):
        """Build exactly one row per requested site, including duplicates."""
        if method not in ("auto", "sparse", "packed"):
            raise ValueError("expected sparse, packed or auto")
        f = integers(f, self.p)
        p, d, b = self.p, self.d, self.bins
        xs = tuple(range(p)) if sites is None else tuple(sites)
        if any(type(x) is not int or not 0 <= x < p for x in xs):
            raise ValueError("invalid observation site")
        if not xs:
            return []
        total = sum(f)
        if d == 1:
            return [(f[x], total - f[x]) for x in xs]
        if method in ("auto", "sparse"):
            base = Counter(f).most_common(1)[0][0]
            edits = [(y, v - base) for y, v in enumerate(f) if v != base]
            if method == "sparse" or len(xs) * len(edits) <= 10 * p * (d - 1):
                start = [base] + [base * self.h] * d
                rows = []
                for x in xs:
                    row = start.copy()
                    for y, v in edits:
                        row[b[x - y]] += v  # Python negative indexing wraps once
                    rows.append(tuple(row))
                return rows
        rows = [[f[x]] for x in xs]
        for j in range(1, d):
            col = _convolution([int(i == j) for i in b], f)
            for x, row in zip(xs, rows):
                row.append(col[x])
        return [(*row, total - sum(row)) for row in rows]

    def compile(self, f, sites=None, method="auto"):
        """Compile a fixed integer input for all or selected output sites."""
        return Traces(self, self.profiles(f, sites, method))


class Traces:
    """One fixed input. IDs retain the order and multiplicity of requested sites."""

    def __init__(self, plan, rows):
        self.plan = plan
        seen = {}
        self.ids = tuple(seen.setdefault(r, len(seen)) for r in rows)
        self.table = tuple(seen)
        self.distinct = len(seen)
        freq = Counter(self.ids)
        self.frequency = tuple(freq[i] for i in range(len(seen)))

    def values(self, kernel):
        return apply(self.table, kernel)

    def expand(self, values):
        return tuple(map(values.__getitem__, self.ids))

    def render(self, kernel):
        return self.expand(self.values(kernel))

    def at(self, t, op=0):
        return self.render(self.plan.kernel(t, op))

    def frames(self, steps, op=0):
        """Yield full requested outputs at times 1 through steps."""
        for k in self.plan.kernels(steps, op):
            yield self.render(k)

    def aggregate(self, weights=None):
        """Return one profile for a weighted sum of the selected outputs."""
        coeffs = self.frequency
        if weights is not None:
            coeffs = [0] * len(self.table)
            for i, w in zip(self.ids, integers(weights, len(self.ids))):
                coeffs[i] += w
        return (
            tuple(dot(coeffs, col) for col in zip(*self.table))
            if self.table
            else (0,) * self.plan.q
        )


class Monitor:
    """Online selected outputs. Exactly 1+d*m dynamic scalars for 1 <= m <= h."""

    def __init__(self, plan, f, sites):
        self.plan = plan
        self.sites = tuple(sites)
        m = len(self.sites)
        if (
            not 1 <= m <= plan.h
            or any(type(x) is not int for x in self.sites)
            or len(set(self.sites)) != m
        ):
            raise ValueError("choose 1..h distinct sites, otherwise retain full state")
        f = integers(f, plan.p)
        self.total = sum(f)
        self.rows = [r[:-1] for r in plan.profiles(f, self.sites)]
        self.transitions = []
        for mat in plan.Q:
            # Each last bin equals total minus the other d bins.
            self.transitions.append(
                tuple(
                    tuple(v - col[-1] for v in col[:-1]) + (col[-1],)
                    for col in list(zip(*mat))[:-1]
                )
            )

    def read(self):
        return tuple(r[0] for r in self.rows)

    def step(self, changes=(), op=0):
        """Advance once, then add (site, amount) updates to the state."""
        self.plan._check_op(op)
        changes = tuple(tuple(change) for change in changes)
        if any(
            type(y) is not int or not 0 <= y < self.plan.p or type(v) is not int
            for y, v in changes
        ):
            raise ValueError("expected (site, integer increment) pairs")
        new = []
        for x, r in zip(self.sites, self.rows):
            row = list(apply(self.transitions[op], r + (self.total,)))
            for y, v in changes:
                j = self.plan.bins[x - y]
                if j < self.plan.d:
                    row[j] += v
            new.append(tuple(row))
        self.total = self.total * self.plan.sums[op] + sum(v for y, v in changes)
        self.rows = new
        return self.read()


def best_baseline(w, f, generator, max_groups=None):
    """Minimum Hamming edits to a centered baseline under a cell budget.

    Also considers the constant and full families. Returns cost, budget used,
    center, symmetry order, and one attaining vector. Hashable labels required.
    """
    p = len(w)
    order = _offsets(p, generator)
    if len(f) != p or (
        max_groups is not None and (type(max_groups) is not int or max_groups < 1)
    ):
        raise ValueError("invalid size or group limit")
    limit = p if max_groups is None else min(p, max_groups)
    period = _period([w[x] for x in order])
    h = (p - 1) // period
    if period == 1:
        modes = Counter(f).most_common(limit)
        allowed = dict(modes)
        base = tuple(v if v in allowed else modes[0][0] for v in f)
        return p - sum(allowed.values()), len(modes), None, None, base
    common, freq = Counter(f).most_common(1)[0]
    best = (p - freq, 1, None, None, (common,) * p)
    for s in range(h, 1, -1):
        d = (p - 1) // s
        if h % s or d + 1 > limit:
            continue
        orbits = [order[i::d] for i in range(d)]
        for c in range(p):
            cost = 0
            base = list(f)
            for orbit in orbits:
                indices = [(c + a) % p for a in orbit]
                value, freq = Counter(f[i] for i in indices).most_common(1)[0]
                cost += s - freq
                if cost >= best[0]:
                    break
                for i in indices:
                    base[i] = value
            if cost < best[0]:
                best = cost, d + 1, c, s, tuple(base)
        if best[0] == 0:
            return best
    if limit == p and best[0]:
        return 0, p, None, 1, tuple(f)
    return best
