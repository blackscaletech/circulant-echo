# Circulant Echo

Circulant Echo finds nodes in a ring network that will stay in sync. It calculates their shared value once per step, reducing repeated work in simulations with many matching nodes.

**Unmaintained · [MIT license](LICENSE) · Python 3.11+ · No runtime dependencies**

This is a one-time research release. No updates, support or pull request reviews are planned. You are welcome to use, adapt and fork the code under the MIT license.

## How it works

Each node applies the same weighted rule to its neighbors. The ring must have a prime number of nodes. The implementation uses integer arithmetic, so a match means exact equality.

For a fixed starting state, the algorithm summarizes the input around each node in a vector called its *profile*. Nodes with identical profiles share a trajectory. At step $t$, the algorithm combines each distinct profile $b_i$ with one response vector $k_t$ shared by the entire ring.

$$
x_i(t) = b_i^\top k_t
$$

The input determines the profiles. The update rule determines the response. You can reuse the response across starting states and compute a distant step without generating every intermediate frame.

## Try it

From a checkout, run the example and tests with Python 3.11 or later.

```sh
python3 -m examples.demo
python3 -m unittest discover
```

To install the package from that checkout, run `python3 -m pip install .`. The following example also works with the release wheel.

```python
from circulant_echo import Plan

# Each node sums the values one, two and four positions ahead.
weights = [0, 1, 1, 0, 1, 0, 0]
initial = [1, 1, 0, 0, 0, 0, 0]
plan = Plan(weights, generator=3)
groups = plan.compile(initial)

print(groups.distinct)  # 5 trajectories across 7 nodes
print(groups.at(2))     # (1, 2, 4, 3, 3, 3, 2)
```

Here 3 is a primitive root modulo 7. The plan checks the supplied generator. The [usage guide](docs/usage.md) covers signed weights, selected nodes, interventions and switching rules.

## When grouping helps

Long runs and repeated queries benefit most when the update rule has strong symmetries and many nodes share a profile. A full output array still takes one write per node. A direct calculation may be faster for short runs or a few active offsets. The default plan limits the size of the dense response matrix to 256 rows.

In the [walk-count example](examples/demo.py), 1,009 nodes produce 46 distinct trajectories. All 20,180 values agree with direct simulation. A recurrence that also groups equivalent nodes performs similarly on this example. See the [benchmark](examples/benchmark.py) and [measurements](docs/validation.md).

## Research notes

- [Equitable partitions](docs/partitions.md) and [trajectory profiles](docs/profiles.md)
- [Binary trace counts](docs/traces.md) and [finite collision bounds](docs/collisions.md)
- [Prior work and scope of the claims](docs/prior-work.md)

The mathematical arguments are provided for independent review. No claim of priority is made. Run `python3 -m tests.exhaustive` for the longer finite checks.
