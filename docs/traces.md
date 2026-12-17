# How many distinct trajectories can binary inputs produce?

**Status.** Proposed theorem and proof for review. The conclusion assembles several established tools. The order at index two uses a known graph diversity theorem. See [earlier work](prior-work.md) before attributing novelty.

## The statement

Fix $d\ge1$. Let $p$ run through primes with $d\mid p-1$. Consider a rational circulant whose nonzero offsets have multiplier group $H$ of index exactly $d$. Exclude scalar matrices. Count time zero as part of every trace. For each binary vector $f$, let $U(f)$ count the different site trajectories, and $k=\sum_x f_x$. By the [impulse basis proof](profiles.md), this is the number of distinct rows

$$
b_x=\left(f_x,\sum_{y:x-y\in C_1} f_y,\ldots,\sum_{y:x-y\in C_d}f_y\right)
$$

where $C_1,\ldots,C_d$ are the nonzero cosets of $H$. The maximum over binary inputs satisfies

| Index | Maximum distinct traces | Additional conclusion |
| --- | --- | --- |
| $d=1$ | $2$ | Only the initial bit matters |
| $d=2$ | $\Theta(p^{2/3})$ | $U^3-U\le12k(p-k)$ for every input |
| Fixed $d\ge3$ | $\Theta_d(p)$ | Independent fair bits give $\mathbb E U=\Omega_d(p)$ |
| Fixed $d\ge4$ | $p-o(p)$ | $\mathbb E(p-U)=O_d(p^{(5-d)/2})$ |
| Fixed $d\ge6$ | $p$ for sufficiently large $p$ | All sites have different traces with probability tending to one |

The last two rows strengthen the third. For $d=1$ the assertion follows from $b_x=(f_x,k-f_x)$. All constants in the estimates for higher index may depend on fixed $d$. These bounds count distinct trajectories. Writing every site still takes linear time. They allow arbitrary arrangements of the marks. No initial symmetry is assumed.

## 1. A finite upper bound

Let $\chi$ be the quadratic character, extended by $\chi(0)=0$. Put $A_{xy}=\chi(x-y)$ and $s=Af$. For distinct $x,z$, the map $y\mapsto(x-y)/(z-y)$ takes $y\ne z$ bijectively onto the field except 1. Hence the row inner product is $-1$. The diagonal is $p-1$. The same holds for columns, so

$$
AA^\top=A^\top A=pI-J,\qquad \sum_x s_x^2=pk-k^2 .
$$

This works both for $\chi(-1)=1$ and $\chi(-1)=-1$, including the directed case. For $d=2$ one has $s_x=b_x[1]-b_x[2]$ and $s_x\equiv k-f_x\pmod 2$. The parity recovers the local bit, then total and difference recover the other two entries. Thus one integer per site identifies the whole profile given $k$.

Choose one of each distinct integer $s_x$. Their sum of squares is at least $U(U^2-1)/12$. For example, order them and use the variance identity as a sum of squared pairwise differences divided by $U$. Each gap is at least the gap between the corresponding consecutive integers. The variance of those consecutive integers about their mean gives the claimed bound. Therefore

$$
U^3-U\le12 k(p-k)\le3p^2 .
$$

At $p=1009$ this caps every binary pattern at 145 traces. For 72 or 73 marks the cap is 93. These are upper bounds, not assertions of attainability. A second cap is $2\min(k,p-k)+1$ by complementing if necessary.

For arbitrary integer-valued $f$, the same identity gives $p\sum f_x^2-(\sum f_x)^2$. Parity no longer recovers $f_x$. If the alphabet has size $L$, each character sum can occur with at most $L$ different local values. Unbounded amplitudes admit $U=p$, for instance $f_x=x$. For general $d$, a useful small-$k$ cap follows by distributing $k$ or $k-1$ marks among $d$ bins. For $1\le k\le p$ this gives $U\le\binom{k+d-1}{d-1}+\binom{k+d-2}{d-1}$.

## 2. A matching lower bound from induced degrees

The directed and undirected cases both follow from [Jenssen, Keevash, Long and Yepremyan, Theorem 1.2](https://people.maths.ox.ac.uk/keevash/papers/distinct-degrees-journal.pdf#page=2). The reduction below explains the role of direction.

Use an ordinary bipartite graph with two copies $L,R$ of the field. Put an edge from $x$ in $L$ to $y$ in $R$ exactly when $\chi(x-y)=1$. For distinct left vertices the two rows have opposite signs at $(p-1)/2$ positions outside their centers by the correlation identity. Their neighborhoods therefore differ on at least that many vertices. On $N=2p$ vertices this gives a fixed positive diversity constant, for example $1/8$. For sufficiently large $p$ the left part contains a diverse set of size $\lceil N^{2/3}\rceil$.

The cited theorem supplies an induced subgraph with $\Omega(N^{2/3})$ distinct degrees. At least one side accounts for half that many. If it is the left side, mark exactly the chosen right vertices. The distinct left degrees are distinct first nonzero bin counts and hence distinct profiles. If it is the right side, mark the chosen left vertices instead. Each right degree counts a single bin because negation sends the squares to one fixed coset. For $p\equiv3\bmod4$ this is the other bin. The argument handles either orientation.

Together with the upper bound this proves the asserted order. The construction places no constraint on the number of marks. The exponent in this lower bound is inherited from earlier work.

## 3. Collision bound at every fixed higher index

The key is that two different centers have many independent opportunities to disagree in each of $d-1$ bin directions. We include the intersection estimate to specify what uniformity is needed.

For any nontrivial multiplicative character $\psi$ extended by zero, the ratio argument from section 1 with conjugation gives autocorrelation $p-1$ at zero and $-1$ elsewhere. Taking an unnormalized discrete Fourier transform gives magnitude $\sqrt p$ at every nonzero frequency. Expand a coset indicator in the $d$ multiplicative characters trivial on $H$. The trivial character, extended by zero, has transform $-1$ at nonzero frequencies. By the triangle inequality every nonzero-frequency coset transform has magnitude at most $\sqrt p$.

Let $h=(p-1)/d$, $R(t)=|C_i\cap(t+C_j)|$. Parseval for the cross-correlation, using the bound on one transform and Parseval on the other, gives

$$
\sum_t |R(t)-h^2/p|^2\le ph .
$$

Since $R(ut)=R(t)$ for every $u\in H$, each nonzero shift has $h$ copies. Thus $|R(t)-h^2/p|\le\sqrt p$ for all $t\ne0$.

Fix distinct $x,z$. For $i=1,\ldots,d-1$ take the disjoint sets of columns

$$
B_i=\{y:x-y\in C_i,\ z-y\in C_d\}.
$$

Each has size at least $h^2/p-\sqrt p=\Omega_d(p)$ for sufficiently large $p$. Give all sites independent fair bits and condition on those outside the union of the $B_i$. Equality of the first $d-1$ nonzero bins requires one specified count of marks on each $B_i$. They are independent binomial counts. The largest atom of a fair binomial of size $n$ is $O(n^{-1/2})$ by the central binomial coefficient bound. Ignoring the local-bit condition only increases our upper bound. Hence

$$
\Pr(b_x=b_z)=O_d(p^{-(d-1)/2}),\qquad
\mathbb E C=O_d(p^{(5-d)/2})
$$

where $C$ counts colliding unordered pairs over all sites. For $d=3$, Cauchy–Schwarz gives $U\ge p^2/(p+2C)$. Taking expectations and using convexity proves $\mathbb E U=\Omega(p)$. For $d\ge4$, $p-U\le C$ gives the stronger estimate. For $d\ge6$ the expectation of $C$ tends to zero, so the probability of any collision tends to zero. The union bound over pairs gives the same conclusion.

A related identity uses Parseval on the $d$ bins and the nontrivial character autocorrelations. For binary input,

$$
\sum_{x}\sum_{j=1}^d
\left(b_x[j]-\frac{k-f_x}{d}\right)^2
=\frac{d-1}{d}k(p-k).
$$

Indeed the centered bin vector drops the trivial character, and each remaining character contributes $k(p-k)$ before division by $d$. This identity alone does not give sublinear compression at $d=3$.

## 4. Computing the distinct values

For $d=2$ and binary input, set $a_x=b_x[1]$. Given a kernel $(v_0,v_1,v_2)$ the output is

$$
k v_2+a_x(v_1-v_2)+f_x(v_0-v_2).
$$

Two arithmetic progressions cover the two local bits. [The binary compiler](../circulant_echo/binary.py) uses them when the interval contains few gaps and switches to the exact list of observed profiles if the dense allocation would exceed $4U$ entries. This keeps work for distinct values $O(U)$ per step. Expanding to a full vector remains $O(p)$. The ordinary compiled representation also allows weighted sums and selected sites.

A single isolated score can make the interval wide. Marking precisely the quadratic residues is an extreme test. The score at the origin has magnitude $(p-1)/2$ while all nonzero sites collapse into two further profiles. A dense interval without the fallback would lose the guarantee.

The bound concerns trace count, not novelty of impulse response, Fourier analysis, strongly regular graph recurrences or integer packing. For computable predictions at specific lengths, see the [finite collision bounds](collisions.md).
