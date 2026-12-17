# From equitable classes to exact trajectories

This research note uses three different counts. An equitable partition must work for **every** input constant on its cells. A trajectory partition groups sites that agree for **one fixed** input at all times, starting at time zero. The impulse dimension measures the number of coefficients needed to advance a translation kernel. These counts can differ. Here $d$ denotes the index of the multiplier group. The [partition proof](partitions.md) uses $d$ locally for a subgroup order.

## 1. Structural compression

The [equitable partition argument](partitions.md) concerns exact weights. For simulation the implementation uses Python integers. The rationalization in the partition proof may change the dynamics and must never be used to simulate them. Constant labels and uniform off-origin weights are separate cases. For uniform off-origin weights $T=\alpha I+\beta J$ with $J$ the all-ones matrix, every partition works.

### Fragility and nearest baseline

Write $H=\{b\ne0:w_{ba}=w_a\}$, $h=|H|$, $d=(p-1)/h$ and $q=d+1$. For nonconstant labels and nonuniform off-origin weights, compression survives **if and only if** some $b\ne1$ in $H$ preserves the labels under $x\mapsto c+b(x-c)$. The center $c$ is forced by the field mean of any nonempty proper label class, since a nontrivial subgroup sums to zero. For an edit, recompute this mean. The center can move. At that center take the shortest exact tiling period of the paired weight and label word in generator order. Period less than $p-1$ is equivalent to survival. This applies to simultaneous weight and label edits. A single edit need not destroy compression. For instance, on a symmetric five-cycle, marking a second vertex in addition to one mark preserves a reflection about their midpoint.

For a chosen group budget $B$, the exact minimum Hamming distance to a categorical labeling with at most $B$ equitable cells is attained among the following candidates.

1. The best constant and, for $B\ge p$, the original vector.
2. For each center and each $s>1$ dividing $h$ with $1+(p-1)/s\le B$, label each order-$s$ orbit by its most frequent observed label. Its cost is the sum over orbits of size minus modal count.

Every admissible input occurs in one of these families by the classification. Costs add on disjoint orbits, so independent modes attain the minimum. With uniform off-origin weights retain the $B$ most frequent labels and relabel the rest. The implementation takes expected $O(p^2\tau(h))$ operations with hashable labels and $O(p)$ scratch. For survival alone, when every proper nontrivial orbit partition is allowed, testing prime divisors suffices by subgroup containment. Enumerating budgets yields the frontier for cost models monotone in group count and edit count. This does not optimize arbitrary sums of translated atoms, bit costs or wall-clock time.

## 2. The impulse basis

Let $g$ be a primitive root. Use $C_0=\{0\}$, $C_{i+1}=g^iH$ for $0\le i<d$. Write $c(x)$ for the bin index and $r_i$ for a representative of $C_i$. Let

$$
(Tf)(x)=\sum_a w_a f(x+a),\qquad
Q_{ij}=\sum_{a:r_i+a\in C_j}w_a,\qquad k_t=Q^t e_0 .
$$

Every other representative gives the same sum, by multiplying sites and offsets together. Thus $T^t\delta_0(x)=k_t[c(x)]$. For the impulse the orbit partition is coarsest by the forced center argument, including $h=1$. With uniform off-origin weights the initial two cells already work. The scalar case requires only one temporal coefficient even though the impulse partition has two cells.

**Fixed-input formula.** Define a column $b_x$ by

$$
b_x[j]=\sum_{y:c(x-y)=j} f(y).
\qquad (T^t f)(x)=b_x^\top k_t .
$$

Here and below the transpose indicates a dot product with the column of bin sums. The identity follows by expanding $f$ in point masses, translating the same impulse response, and collecting terms once. The sign $x-y$ matters on directed rings. A baseline plus $k$ exceptions is a special case, with one translated kernel for all the exceptions. A dense input works too.

**Exact equality test.** For rational weights with at least one nonzero off-origin weight, these three statements are equivalent.

* Two profile vectors are equal.
* Those sites agree at times $0,\ldots,q-1$.
* Their entire trajectories agree.

Indeed there are exactly $q$ spectral blocks by the [spectral argument](partitions.md#1-isolate-the-step-cosets). The Fourier transform of $\delta_0$ is nonzero on each. A polynomial of degree below $q$ annihilating this vector under $T$ would vanish on $q$ distinct numbers. Hence the first $q$ impulse vectors are independent. All are orbit-constant, so they form a basis there. Taking dot products proves the equivalence. This gives the minimum number $U$ of distinct entire output traces when storage is by equality of outputs. It also gives the minimum common linear temporal basis dimension $q$ for arbitrary inputs, since the impulse itself needs it. Neither count is a lower bound for every nonlinear encoding.

For fixed $f$ the site map and table contain input information. Three evolving coefficients cannot alone store an arbitrary vector of 1,009 integers. If the weights are complex the formula still works, but optimality can fail. For $w_a=\zeta^a$ with $\zeta$ a primitive fifth root the matrix has rank one and just two distinct eigenvalues even though $H$ is trivial. For $T=I$, the impulse Krylov dimension is one. A profile plan for several operators distinguishes trajectories across all permitted words. It can distinguish more sites than a particular schedule needs.

### Faster construction

Building $Q$ by one representative per cell takes $O(p+q^2+q\,\mathrm{nnz}(w))$ operations. The [all-row verifier](../tests/oracle.py) is an independent oracle. To build the usually larger quotient for labels invariant about a different center, translate that center to zero and use the appropriate subgroup of $H$.

A second construction uses the cyclotomic counts

$$
N_{\ell b}=\#\{z\in C_{1+\ell}:z-1\in C_{1+b}\},\qquad W_i=w_{g^i}.
$$

A scan of $z\ne0,1$ fills this table in $O(p+d^2)$. For nonzero row $1+i$ divide the destination by $g^i$. The destination moves to class $1+\ell$ and the step equals $g^i(z-1)$. Thus, with nonzero exponents taken modulo $d$,

$$
Q_{1+i,1+(i+\ell\bmod d)}
=w_0[\,\ell=0\,]+\sum_b N_{\ell b}W_{i+b}.
$$

The border entries are $Q_{00}=w_0$, $Q_{0,1+j}=hW_j$, $Q_{1+i,0}=w_{-g^i}$. This is $d$ cyclic correlations of length $d$. With a suitable fast convolution model the arithmetic cost is $O(p+d^2\log d)$, near the dense output size for large $d$. A suitable exact transform must exist in the coefficient domain. The implementation instead uses signed carry-free packing with $O(d\,M(dL))$ multiplication bit cost plus table construction, linear packing and unpacking per row. Here $M(n)$ is integer multiplication cost and $L$ covers the unsigned coefficient bound in bits. This is not an unconditional linear-time integer algorithm. Sparse representative rows can be faster.

## 3. Online observations, edits and switching

For $f_{t+1}=T_i f_t+u_t$ retain the current profile column $b_x(t)$ for each requested site. Then

$$
b_x(t+1)=Q_i^\top b_x(t)+b_x(u_t),\qquad f_t(x)=b_x(t)[0].
$$

To see this, test against any bin function $v$. Move $T_i$ through the convolution with the lifted $v$. The lifted bin function changes by $Q_i v$. This proves the adjoint update for every test vector. One edit at $y$ adds its amplitude to bin $c(x-y)$ for each observation. Duplicate edits add. To force a site to a specified value after a step, observe that site too and add the difference from its predicted value. A permanently failed site requires repeated correction. A changed edge is a different operator. A known local edge correction can be treated as feedback only if the affected source values are available at the right time.

For any finite list of rational circulants use the intersection of their multiplier groups. The common period is the least common multiple of their separate periods. All operators act on that common orbit space. For a fixed input and no forcing, multiply the kernels by the successive $Q_i$. The order agrees because all these convolutions commute. For online forcing, use the transpose update in chronological order. A single asymmetric operator may make the common space full size.

**Minimum linear memory theorem.** Suppose at least one listed operator has a nonzero off-origin step. For $m\ge1$ distinct observation sites, arbitrary initial data, all times including zero and every switching word, the minimum dimension of a linear encoding of the state sufficient for all future observations is

$$
D(m)=1+d\min(m,h).
$$

For the upper bound keep the shared total and $d$ entries per observation. The missing bin is the total minus their sum. The total advances by the weight sum times its old value plus the total intervention. If $m\ge h$, keep the $p$ site values instead. The prototype supports $m\le h$ and raises above it.

For the lower bound stack the observations after every product of operators, including the identity. A linear summary must have dimension at least this stack's rank. In Fourier coordinates, two nonzero frequencies have equal eigenvalue tuples exactly when their ratio lies in the common subgroup. Frequency zero is separate. Choose a rational linear combination of the operators separating these finitely many tuples by avoiding finitely many proper hyperplanes. Powers of that combination are linear combinations of permitted words. Interpolation therefore isolates each joint frequency block. No word distinguishes frequencies within a block except through the observation rows. The rank is the sum of ranks of the Fourier submatrices on the chosen rows and each frequency block. Every square minor is nonzero by the [prime Fourier minor theorem, see Tao](https://arxiv.org/abs/math/0308286). This yields one for the constant and $\min(m,h)$ for each remaining block. Real and rational ranks agree with the complex rank of the original rational stack. Zero forcing already gives the lower bound. Arbitrary additive forcing preserves the upper bound.

This is a specialization of observability and dynamical sampling. The memory count excludes immutable operators, site indices, current input and arithmetic scratch. Restricted schedules, fixed starting states, nonlinear encodings and finite time windows are different problems. With only scalar operators, retaining the $m$ observations suffices.

## 4. Costs and output choices

For integer inputs let $m$ be requested sites, $k$ deviations from a modal input value, $U$ their distinct profiles, and $s$ edits in a step. Expected costs below assume constant-cost word arithmetic and hashing unless stated.

| Operation | Cost |
| --- | --- |
| Find the weight period and bins | $O(p)$ |
| Static profile construction from exceptions | $O(p+m(q+k))$ |
| Dense profile construction | $d-1$ length-$p$ convolutions plus $O(pq)$ bookkeeping or less |
| Store a compiled trajectory | $O(p+q^2+m+qU)$ including operator for one plan |
| Advance one implicit kernel | $O(q^2)$ |
| Output distinct values, then expand | $O(qU)$ then $O(m)$ |
| Evaluate one precompiled aggregate | $O(q)$ per frame after the kernel |
| Jump to one time with matrix powering | $O(q^3\log(t+1))$ arithmetic plus rendering |
| Advance online monitor | $O(mq^2+ms+s)$, with $1+dm$ persistent state scalars for $m\le h$ |

Dense construction uses $b_x[0]=f_x$ and the total for the final bin. The signed packing routine subtracts operand minima, reserves a byte-aligned digit exceeding $p$ times the two unsigned maxima multiplied together, multiplies, folds the high coefficients and restores the constant cross terms. Each multiplication costs $M(pL)$ bit operations plus packing and linear coefficient work. Actual magnitude matters. For example $\|T^tf\|_\infty\le\|w\|_1^t\|f\|_\infty$. Even a jump to a distant time can have output bit length linear in $t$.

The full array takes at least $p$ writes per step. Returning IDs and shared distinct values defers this cost. A weighted aggregate uses $\sum_x a_x b_x$ once. Static profiles become stale under unmodeled interventions. Rebuilding every site profile for a single new impulse costs $O(p)$ additions before deduplication. For a handful of sensors the online monitor is preferable.
