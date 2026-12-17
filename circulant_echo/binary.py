"""Optional narrow fast path for two nonzero offset classes and binary data."""

from .profiles import Traces, convolution, integers


def counts(plan, f, method):
    p, b = plan.p, plan.bins
    if method == "packed":
        return convolution([int(x == 1) for x in b], f)
    if method != "bits":
        raise ValueError("expected bits or packed")
    # Mask at offset i selects f(x+i) exactly when -i belongs to class 1.
    mask = int("".join("1" if b[-i] == 1 else "0" for i in range(p - 1, -1, -1)), 2)
    bits = int("".join(map(str, f[::-1])), 2)
    doubled = bits | (bits << p)
    return [((doubled >> x) & mask).bit_count() for x in range(p)]


def compile_binary(plan, f, method="auto"):
    """Compile binary traces. Use packed counts when bit rotations grow costly."""
    f = integers(f, plan.p)
    if plan.d != 2 or any(v not in (0, 1) for v in f):
        raise ValueError("requires two nonzero classes and a binary vector")
    if method == "auto":
        method = "bits" if plan.p <= 10000 else "packed"
    k = sum(f)
    a = counts(plan, f, method)
    lo = min(a)
    width = max(a) - lo + 1
    ids = tuple(z - lo + x * width for z, x in zip(a, f))
    u = len(set(ids))
    # An isolated outlier can leave a long unused interval. Evaluate only
    # observed profiles if the dense lookup would exceed four times their count.
    if 2 * width > 4 * u:
        return Traces(plan, [(x, z, k - x - z) for x, z in zip(f, a)])
    return BinaryTable(plan, ids, k, lo, width, u)


class BinaryTable:
    def __init__(self, plan, ids, k, lo, width, u):
        self.plan = plan
        self.ids = ids
        self.k, self.lo, self.width, self.distinct = k, lo, width, u

    def render(self, kernel):
        center, r, n = integers(kernel, 3)
        step = r - n
        base = self.k * n + self.lo * step
        shift = center - n
        if step:
            end = base + self.width * step
            lookup = tuple(range(base, end, step)) + tuple(
                range(base + shift, end + shift, step)
            )
        else:
            lookup = (base,) * self.width + (base + shift,) * self.width
        return tuple(map(lookup.__getitem__, self.ids))

    def frames(self, steps, op=0):
        """Yield full outputs at times 1 through steps."""
        for kernel in self.plan.kernels(steps, op):
            yield self.render(kernel)

    def at(self, t, op=0):
        return self.render(self.plan.kernel(t, op))
