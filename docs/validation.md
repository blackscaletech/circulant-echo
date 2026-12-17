# What was checked

## Correctness

The test suite uses a direct all-row verifier and dense matrix powers. It checks signed weights, directed rings, both quotient builders, signed integer packing, binary compilation, switching with interventions, weighted sums, observation rank and bad inputs. The bound tests enumerate every binary input for every subgroup index for primes 3, 5, 7 and 11. They compare probabilities with exact fractions.

The longer partition check runs separately.

```sh
python3 -m unittest discover
python3 -m tests.exhaustive
python3 -m examples.demo
python3 -m examples.benchmark
```

The 7-site run compares 639,333 weight and label combinations against iterative color refinement. The 11-site run enumerates 678,570 partitions per proper multiplier subgroup. The 13-site run enumerates 4,213,597 partitions with sites 0 and 1 joined per proper subgroup. [The affine argument](partitions.md) explains the coverage of the restricted 13-site check.

The example examines every position after every step. It compares 20,180 integers against direct neighbor summation. The benchmark also checks equality at each horizon, up to 201,800 values in the longest run. Exact finite checks can falsify a theorem, but they do not prove the general statement.

## Performance

The included benchmark uses three exact methods for the same undirected square-offset ring. The first implements the graph's special recurrence on every site. The second groups sites by the initial value and first neighbor count, then runs the same recurrence once per pair. The third runs the package's binary compiler. They share the same prepared operator and bit-intersection routine. Each timed call starts with the input vector and returns every full frame.

Local arm64 results on CPython 3.12.16. Each entry is the median of nine calls in milliseconds, rotating the order of the methods after an equality check. The fixed example has 1,009 sites, 72 marks and 46 traces.

| Steps | Per-site recurrence | Grouped recurrence | Circulant Echo |
| ---: | ---: | ---: | ---: |
| 1 | 0.155 | 0.202 | 0.241 |
| 4 | 0.270 | 0.249 | 0.286 |
| 8 | 0.468 | 0.306 | 0.348 |
| 20 | 1.116 | 0.501 | 0.541 |
| 50 | 3.029 | 1.007 | 1.097 |
| 100 | 7.708 | 1.884 | 1.927 |
| 200 | 21.411 | 3.899 | 3.781 |

The grouped methods track each other closely. Most of the gain over the first method comes from sharing work. Differences of a few percent may be noise. In the additional 1,009-site test marking every square, the specialized grouped recurrence took 1.56 ms for 100 steps and Echo took 1.92 ms. For 4,001 sites with independent fair starting bits the corresponding figures were 7.91 and 7.44 ms. These workloads intentionally favor strong symmetry of the operator. No comparison with optimized native libraries or other machines is implied.

## Scope

A few local observations, an exact count at a distant time, a switching rule or a signed update may be more useful than a complete sequence of arrays. See the [usage guide](usage.md). The entire vector still costs at least one write per site. Benchmark on representative inputs before choosing a method.
