"""Exact comparison on square-offset graphs. Run python -m examples.benchmark.

All three methods process a fresh input with the same prepared plan. Both
baselines use the identical first-neighborhood routine as the binary path.
The grouped recurrence uses only the pair (initial bit, first neighbor count).
"""

from random import Random
from statistics import median
from time import perf_counter_ns

from circulant_echo import Plan, compile_binary
from circulant_echo.binary import counts
from examples.demo import sample


def recurrence(plan, f, steps, group):
    # Undirected Paley graph, p = 1 mod 4. A^2 = cI - A + cJ.
    c = (plan.p - 1) // 4
    total = sum(f)
    next_frame = tuple(counts(plan, f, "bits"))
    if group:
        pairs = {}
        ids = tuple(pairs.setdefault(pair, len(pairs)) for pair in zip(f, next_frame))
        x, y = zip(*pairs)
    else:
        x, y = f, next_frame
    frames = [next_frame]
    for _ in range(1, steps):
        constant = c * total
        x, y = y, tuple(c * a + constant - b for a, b in zip(x, y))
        total *= 2 * c
        frames.append(tuple(map(y.__getitem__, ids)) if group else y)
    return frames


def compare(p, g, label, f, horizons):
    assert p % 4 == 1
    plan = Plan([int(pow(x, (p - 1) // 2, p) == 1) for x in range(p)], g)
    u = compile_binary(plan, f).distinct
    for n in horizons:
        methods = (
            lambda: recurrence(plan, f, n, False),
            lambda: recurrence(plan, f, n, True),
            lambda: list(compile_binary(plan, f).frames(n)),
        )
        if not methods[0]() == methods[1]() == methods[2]():
            raise AssertionError((p, label, n))
        times = [[], [], []]
        for trial in range(9):
            for offset in range(3):
                i = (trial + offset) % 3
                start = perf_counter_ns()
                frames = methods[i]()
                times[i].append((perf_counter_ns() - start) / 1_000_000)
                del frames
        print(p, label, sum(f), u, n, *(f"{median(t):.4f}" for t in times), sep=",")


def comparison():
    print("p,input,marks,distinct,frames,recurrence_ms,grouped_ms,echo_ms")
    compare(1009, 11, "demo", sample()[1], (1, 4, 8, 20, 50, 100, 200))
    rng = Random(538)
    for p, g in ((193, 5), (1009, 11), (2017, 5), (4001, 3)):
        compare(p, g, "fair", tuple(rng.randrange(2) for _ in range(p)), (20, 100))
    w, _ = sample()
    compare(1009, 11, "squares", tuple(w), (20, 100))


if __name__ == "__main__":
    comparison()
