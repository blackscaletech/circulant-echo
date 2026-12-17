# Using Circulant Echo

## Which sites can share work?

`refine` finds the coarsest equitable partition respecting a given labeling. Every vector constant on the returned cells stays constant there. The labels are arbitrary identifiers. Compare them for equality.

`Plan.compile` groups sites whose values agree for a **specific starting vector** at every time, including time zero. Changing the input generally requires recompiling it. A static plan can be used again.

An input of length $p$ uses positions $0$ through $p-1$, with indices interpreted modulo $p$. Offset $a$ in row $x$ reads $x+a$. The ring length must be prime and the supplied generator must have multiplicative order $p-1$. The plan rejects floats, booleans and NumPy scalar types. Convert arrays to lists of Python integers first. The structural `refine` function also accepts exact fractions.

## Signed data, selected sites and a sum

```python
from circulant_echo import Plan, dot

w = [0, 1, 1, 0, 1, 0, 0]
f = [2, 0, 1, -3, 0, 4, 1]
plan = Plan(w, generator=3)
selected = plan.compile(f, sites=[0, 3, 5])
print(selected.at(1))    # (1, 6, 4)

coeff = selected.aggregate([2, 1, -1])
for kernel in plan.kernels(5):
    values = selected.render(kernel)
    assert dot(coeff, kernel) == 2*values[0] + values[1] - values[2]
```

Sites keep the requested order and may repeat. Use `at(0)` for the input, `at(t)` for one time or `frames(n)` for times 1 through n. `aggregate()` without weights sums the selected coordinates including repeats. The binary specialization offers the common `distinct`, `at`, `frames` and `render` interface. For aggregates or selected sites, use the general compiler.

## Interventions and known switching rules

```python
from circulant_echo import Plan, Monitor

w = [0, 1, 1, 0, 1, 0, 0]
v = [0, 0, 0, 1, 0, 1, 1]
plan = Plan(w, 3, v)
f = [1, 0, 0, 0, 0, 0, 0]
obs = Monitor(plan, f, sites=[0, 3])
assert obs.step([(0, 2)], op=0) == (2, 1)
obs.step(op=1)

# With no interventions, a common kernel handles an entire schedule.
tape = plan.compile(f)
kernel = plan.unit
for op in (0, 1, 1, 0):
    kernel = plan.advance(kernel, op)
    frame = tape.render(kernel)
```

A monitor applies the operator first and then adds each (site, amount) intervention. Its fixed observations must be distinct and number between one and `plan.h`. Beyond this limit keep the full state. A compiled input for a list of operators distinguishes sites across all switching schedules. A single chosen schedule may have fewer distinct sequences.

## Bounds and fallback

```python
from circulant_echo import Plan, binary_bounds, convolution

w = [int(pow(i, 168, 1009) == 1) for i in range(1009)]
plan = Plan(w, 11)
b = binary_bounds(plan)
print(round(float(b.all_distinct_probability_lower), 3))  # 0.771

# Always available for integer weights, including a large quotient.
f = [1] + [0]*1008
next_frame = convolution([w[-i] for i in range(len(w))], f)
assert next_frame == plan.compile(f).at(1)
```

Use `binary_bounds(plan, marks=k).max_distinct` for a fixed-population cap. Probability fields always assume independent fair bits. See [the proof](collisions.md).

The heuristic compiler chooses sparse updates around a modal value or exact packed convolution. Force `method="sparse"` or `method="packed"` when compiling. For the specialized binary version choose `"bits"` or `"packed"`. Its default switches to packing beyond 10,000 sites. The crossover is machine dependent. The binary compiler uses actual profiles when a long interval would leave many empty lookup entries.

The default `max_q=256` protects against a surprisingly large dense quotient. Set it higher or to `None` only after estimating memory. For a few active offsets, a direct loop over those offsets can win. Exact values can grow by thousands of bits. The library makes no attempt to round or truncate them.

`best_baseline(w, labels, generator, max_groups)` returns the minimum categorical edit count, cell budget used by a minimizing template, center, subgroup order and an attaining labeling. It assumes hashable labels. The search can be quadratic or slower and is unnecessary for ordinary profile compilation.
