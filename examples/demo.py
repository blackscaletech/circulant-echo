"""Exact comparison on a ring with 1,009 sites. Run python -m examples.demo."""

from circulant_echo import Plan, binary_bounds, compile_binary, refine

# Store the marked positions explicitly to keep the example independent of
# the Python version and the sampling algorithm.
MARKS = frozenset(
    (
        2,
        3,
        19,
        24,
        31,
        42,
        47,
        67,
        136,
        149,
        171,
        184,
        215,
        225,
        227,
        231,
        232,
        237,
        256,
        259,
        264,
        284,
        292,
        298,
        318,
        347,
        371,
        372,
        373,
        375,
        383,
        394,
        405,
        420,
        427,
        438,
        456,
        470,
        505,
        512,
        516,
        529,
        541,
        569,
        605,
        612,
        624,
        625,
        668,
        676,
        679,
        709,
        718,
        723,
        741,
        749,
        762,
        828,
        830,
        833,
        857,
        865,
        897,
        943,
        944,
        956,
        963,
        979,
        984,
        994,
        1000,
        1006,
    )
)


def sample():
    p = 1009
    weights = [int(pow(i, 504, p) == 1) for i in range(p)]
    initial = tuple(int(i in MARKS) for i in range(p))
    return weights, initial


def main():
    weights, initial = sample()
    p = len(weights)
    plan = Plan(weights, 11)
    traces = compile_binary(plan, initial)
    print(
        f"{p:,} sites, {sum(initial)} marked, "
        f"{len(set(refine(weights, initial, 11))):,} equitable cells"
    )
    print(f"{traces.distinct} distinct trajectories, {plan.q} kernel coefficients")
    print(
        f"At most {binary_bounds(plan, sum(initial)).max_distinct} trajectories "
        "for any placement of these marks"
    )
    offsets = [i for i, w in enumerate(weights) if w]
    direct = initial
    for step, frame in enumerate(traces.frames(20), 1):
        direct = tuple(sum(direct[(x + a) % p] for a in offsets) for x in range(p))
        if direct != frame:
            raise AssertionError(f"Mismatch at step {step}")
    print(f"All {20 * p:,} integer outputs matched direct simulation.")


if __name__ == "__main__":
    main()
