# Predicting collisions before simulation

For a single non-scalar integer plan, let $U$ be the number of distinct trajectories of a binary input and $C$ the number of unordered pairs of sites with identical trajectories, starting at time zero. A trajectory is a sequence of exact output values, including the initial bit. The [profile criterion](profiles.md) identifies these pairs using the initial data alone.

There are two questions with different quantifiers.

* The deterministic upper bound on $U$ holds for **every placement** of $k$ marks. It uses the [character sum bound](traces.md) at index two, and a count of possible bin occupancies at higher index. Complementing all bits preserves equality between profiles.
* The probability estimates assume **independent fair bits** on all sites. The population is random. Passing a mark count changes only the deterministic cap. Sampling exactly that many sites without replacement is a different probability law.

## A finite estimate

Let $d$ be the multiplier index. Nonzero cosets are $C_1,\ldots,C_d$. All pairs have the same collision probability. Indeed the affine change of sites sending a chosen ordered pair to $(0,1)$ permutes the nonzero bins in the same way at both sites, and preserves the fair-bit law. This uses profile equality. It does not assume all affine maps preserve the original weights.

For $i\ne j$, let $m_{ij}=m_{ji}$ count the $z\ne0,1$ for which $z$ and $z-1$ lie in the two classes $i,j$ in either order. Set

$$
t_{ij}=\lfloor d\,m_{ij}/4\rfloor,\qquad
L(t)=4^{-t}\binom{2t}{t},\qquad
B=\frac{1}{2d}\sum_{i=1}^d\ \prod_{j\ne i}L(t_{ij}).
$$

Then the pair collision probability is at most $B$. Empty products are one. With $D=\binom p2 B$,

$$
\mathbb E C\le D,\qquad
\mathbb E U\ge\max\left(1,p-D,\frac{p^2}{p+2D}\right),\qquad
\Pr(U=p)\ge\max(0,1-D).
$$

The last bound can be zero. That gives no information about the existence of an input separating every site.

### Proof

A collision requires the two starting bits to agree, an event of probability $1/2$. Condition on their common value. Their contribution to the vector of nonzero-bin differences is fixed. Each other site $y$ contributes its independent bit times a column $e_i-e_j$, with the two classes read at $1-y$ and $-y$. Columns with $i=j$ vanish. Putting $z=1-y$ gives exactly the multiplicities above.

For a random integer vector, the probability of any specified value is the integral of its characteristic function times a phase over the unit torus. This follows by integrating each integer exponential. Taking absolute values removes the target phase. A fair bit times $e_i-e_j$ has characteristic function of modulus $|\cos(\pi(\theta_i-\theta_j))|$. Thus the conditional collision probability is at most the integral of

$$
F(\theta)=\prod_{i<j}|\cos(\pi(\theta_i-\theta_j))|^{m_{ij}}.
$$

Write $F$ as the geometric mean of $d$ products $S_i$, where $S_i$ contains the edges incident to $i$ with exponent $d\,m_{ij}/2$. Each edge appears twice. The arithmetic mean dominates the geometric mean. In the integral of $S_i$, fix $\theta_i$ and integrate each remaining coordinate independently. Decreasing each exponent to $2t_{ij}$ can only increase the product, with exponent zero interpreted as one. Each remaining integral is $\int_0^1\cos^{2t}(\pi u)\,du=L(t)$ by expanding the even power. Average over centers and multiply by the starting-bit factor $1/2$. This proves the bound on a pair.

Linearity of expectation gives the estimate for $C$. For multiplicities $n_a$ of the trace values, $p-U\le C$, and $\sum_a n_a^2=p+2C$. Cauchy–Schwarz and convexity give the lower bound on $\mathbb E U$. The final claim follows by $\Pr(C\ge1)\le\mathbb E C$.

### Independent check at index two

For $d=2$ set $m=(p-1)/2$. The **exact** pair probability is

$$
\frac12\,2^{-m}\binom m{\lfloor m/2\rfloor}.
$$

Of the non-endpoint columns, exactly $m$ have opposite quadratic signs. Given equal endpoint bits $b$, the signed score difference divided by two is $X-Y-\epsilon b$, with independent fair binomial counts on $(m+\epsilon)/2$ and $(m-\epsilon)/2$ positions, where $\epsilon=(1-\chi(-1))/2$. This follows by summing the character rows, which each sum to zero. Complementing the bits counted by $Y$ turns equality into a central binomial event, for either value of $b$. The formula is an independent check on the conservative estimate. For odd $m$ the rounded bound can be loose.

## Example and cost

With $p=1009$, generator 11 and unit weights precisely on nonzero sixth powers, $d=6$. The formula gives $D$ about 0.22855. Therefore the probability of 1,009 distinct trajectories exceeds 77% under independent fair bits. This example intentionally illustrates when equality compression has little to offer. The kernel still needs only seven entries.

The scan costs $O(p+d^2)$ word operations and $O(d^2)$ count storage after plan construction. The Python routine also evaluates exact binomial coefficients and rational products. Their bit costs grow with the input. The analytic technique belongs to the established family of Fourier anti-concentration arguments. See [Ferber, Jain and Zhao, Theorem 1.11](https://arxiv.org/pdf/1808.07222#page=5) for a rank-partition bound for independent signed sums. The particular estimate here uses the multiplicities at the stars of a complete graph and the elementary arithmetic–geometric mean inequality.
