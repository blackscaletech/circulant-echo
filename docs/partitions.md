# Equitable partitions of prime circulants

This classification concerns all labelings preserved by a weighted update. A single starting vector may admit more compression through [trajectory profiles](profiles.md). The argument below is open for review.

## Setting

For prime $p$, index sites by $\mathbb F_p$. Step $a$ has the same weight $w_a$ from every site, so

$$
(Tf)(x)=\sum_{a\in\mathbb F_p} w_a f(x+a).
$$

A partition is *equitable* if $T$ maps every function constant on its classes to another such function. Testing the indicator of each class gives an equivalent condition. For any two sites in one class, the total weight into each destination class must agree. We allow directed, signed or complex weights. Equalities are exact.

When all nonzero steps have equal weight, every partition works. Otherwise let

$$
H=\{b\in\mathbb F_p^\times : w_{ba}=w_a\text{ for all }a\},\qquad h=|H|.
$$

Then $H$ is a multiplicative subgroup and $h$ is a proper divisor of $p-1$.

## Proposed classification

The one-class and all-singleton partitions always work. Every other equitable partition is obtained by choosing a center $c\in\mathbb F_p$ and a divisor $d>1$ of $h$. Two sites share a label exactly when

$$
(x-c)^d=(y-c)^d \pmod p.
$$

The center is the unique singleton. All remaining classes have size $d$. Thus, counting partitions of fixed sites up to renaming labels, the total is

$$
N=2+p\bigl(\tau(h)-1\bigr),
$$

where $\tau(h)$ counts the positive divisors of $h$. For example, $p=13$ and $h=6$ give 41 partitions. There are 13 choices of center for each of the three divisors 2, 3 and 6, plus the two trivial partitions.

## Proof

### 1. Isolate the step cosets

Fix an equitable partition. We can replace the weights by rational numbers while keeping both their equality pattern and all equalities between class sums. On their finite-dimensional rational span choose a rational linear functional taking distinct values on distinct weights. Each forbidden coincidence excludes one proper hyperplane, and a finite union of such hyperplanes cannot cover a vector space over an infinite field. This step is only for the proof.

Let $\zeta$ be a primitive complex $p$th root of unity. The Fourier eigenvalues of the rational operator are $\lambda_j=\sum_a w_a\zeta^{ja}$. For $j,k\ne0$, these coincide precisely when $j/k\in H$. Reindex the exponents modulo $p$ and subtract. The resulting rational polynomial has degree at most $p-1$, vanishes at $\zeta$ and has constant coefficient zero. It is a multiple of $1+X+\cdots+X^{p-1}$, hence zero. For equality with $\lambda_0$, all nonzero-step coefficients would have to equal some $b$. Comparing the constant term then gives $-(p-1)b=b$, so $b=0$. This extends the unweighted calculation in [Banica, Bichon and Chenevier, Lemma 4.1](https://www.numdam.org/article/AIF_2007__57_3_955_0.pdf#page=11).

For every coset $C$ of $H$, the operator $A_C f(x)=\sum_{a\in C} f(x+a)$ is diagonal in that same basis and its eigenvalues are constant on each frequency coset. Polynomial interpolation on the distinct eigenvalues expresses $A_C$ as a polynomial in $T$. Thus $A_C$ preserves the class functions. In particular, its action on each class indicator gives equal integer counts within each class. This is why we can now pass to the field of characteristic $p$.

### 2. Determine the available degrees

Let $V$ be the space of class functions with values in $\mathbb F_p$. Identify each function with its unique polynomial of degree below $p$. Let $D$ be the set of degrees attained by its nonzero members. By row reduction, $|D|=\dim V$ is the number of classes.

Assume there is more than one class. Constants give $0\in D$. A proper nonempty class $B$ has indicator $\sum_{b\in B}(1-(X-b)^{p-1})$. The leading coefficient is $-|B|\ne0$ modulo $p$, so $p-1\in D$.

Two operations constrain $D$.

- Multiplication adds degrees whenever their sum is at most $p-1$.
- For $j\in D$ with $j\ge h$, apply $A_H-hI$ to a monic member of degree $j$. The highest surviving term has degree $j-h$ and coefficient $h\binom{j}{h}\ne0$ in the field. Indeed $\sum_{a\in H}a^i$ vanishes for $1\le i<h$ and equals $h$ for $i=h$. Thus $j-h\in D$.

Successive subtractions yield $h\in D$ and place the least nonnegative representative of each residue in $D$. Any two such representatives can be added because $2(h-1)\le p-1$. The residues therefore form a subgroup modulo $h$. They are the multiples of a divisor $d$ of $h$, taking $d=h$ for the zero subgroup. Adding $h$ repeatedly fills each residue class up to $p-1$. Hence $D=\{0,d,2d,\ldots,p-1\}$.

### 3. Recover the partition

Choose $F\in V$ of degree $d$ and set $r=(p-1)/d\ge2$. The functions $1,F,\ldots,F^r$ have distinct degrees and form a basis of $V$. If two classes had the same $F$ value, no function in $V$ could distinguish them. Thus $F$ takes exactly $r+1$ values, the minimum possible since each fiber has size at most $d$.

The [prime-field theorem of Carlitz, Lewis, Mills and Straus](https://doi.org/10.1112/S0025579300002230) gives $F(X)=\alpha(X-c)^d+\beta$ with $\alpha\ne0$. For a check using [Borges and Conceição, Theorem 2.1, restating Mills](https://arxiv.org/pdf/1108.1852#page=3), the theorem gives $F-\gamma_0=L^v N^{p^{mk}}$ and $1+vr=p^{mk}$ for positive integers $v,m,k$ and nonconstant $L$. Then $v\le d$, so $p\le p^{mk}\le1+dr=p$. Thus $v=d$, $L$ is linear and $N$ is constant.

Conversely, the fibers of $(X-c)^d$ are the orbits of $x\mapsto c+b(x-c)$ for $b^d=1$. These multipliers belong to $H$, so these maps preserve every step weight. Their orbits form an equitable partition. For $d=1$ this gives singletons. For $d>1$ the center and the nontrivial class size determine the parameters uniquely.

## Algorithm

The input lists weights and starting labels in cyclic order with a primitive root $g$ modulo $p$. The [implementation](../circulant_echo/refinement.py) checks the root by walking its powers. A full cycle of length $p-1$ implies the length is prime.

If the labels are constant or all nonzero-step weights coincide, return the initial partition. In the remaining case, proceed as follows.

1. Choose any starting class $B$ and compute its mean $c=|B|^{-1}\sum_{x\in B}x$ in $\mathbb F_p$.
2. In order $j=0,\ldots,p-2$, read the pairs $(w_{g^j},u(c+g^j))$, where $u$ gives the initial labels. Compute the shortest period $s$ that tiles the entire word using the [prefix function](https://cp-algorithms.com/string/prefix-function.html#compressing-a-string).
3. Give $c$ a separate label. Group $c+g^j$ by $j\bmod s$.

Every nondiscrete equitable refinement has a center. The sum of the elements of a nontrivial multiplicative subgroup is zero, so each orbit has that center as its mean. The same holds for any nonempty proper union of orbits. In particular $B$ forces the center. If the only refinement is discrete, any center will do.

The rotations preserving the word are exactly the multipliers about $c$ preserving both weights and initial labels. The shortest period generates all such rotations. Their orbits are an equitable refinement. Every other admissible refinement splits those orbits or leaves them intact.

The algorithm takes $O(p)$ space and $O(p)$ word operations assuming constant-cost exact comparisons, random access and word-sized modular arithmetic. The bound excludes finding a primitive root, recovering an unknown cyclic ordering, and building a quotient matrix. The [test oracle](../tests/oracle.py) verifies every row of that matrix directly in quadratic time.

## Verification

| Check | Inputs | Comparison |
| --- | ---: | --- |
| Signed weights on seven sites | 639,333 | All 729 vectors on six nonzero steps × 877 initial partitions |
| Structured and random inputs | 1,650 | Direct refinement through 101 sites |
| Eleven sites | 678,570 | Every partition for each proper multiplier subgroup |
| Thirteen sites | 4,213,597 | Every partition with 0 and 1 together for each proper multiplier subgroup |

The first two tests compare the returned grouping with iterative splitting by full weight sums. The final two compare the entire predicted family with direct counts into each class for each step coset. Any nondiscrete partition has a pair in one class. An affine change of coordinates can carry that pair to 0 and 1 while permuting the cosets and preserving the predicted family. This covers the 13-site case up to symmetry. Singletons are immediate.

Run `python3 -m tests.exhaustive` for the partition sweeps. The unit suite checks the generated signed examples. On 1,009 sites with square steps, marking a translated subgroup of order 72 gives one singleton and fourteen groups of 72. The [release example](../examples/demo.py) rearranges those 72 marks and the equitable quotient becomes discrete.

## Prior work and scope

[Sharafdini and Hirasaka, Proposition 3.2](https://arxiv.org/pdf/1309.3725v3#page=6) give a congruence for the number of classes of equitable partitions of prime-order association schemes. Here it requires the class count to be congruent to one modulo $(p-1)/h$. With seven sites and $h=3$ it permits five classes. The proposed classification rules them out.

For ordinary undirected circulants this argument implies the [Godsil property](https://arxiv.org/pdf/1502.01255#page=19). [Kluge](https://link.springer.com/article/10.1007/s00037-024-00255-2) establishes the related Tinhofer property and studies refinement after individualization. The question for review is whether the full classification or the period algorithm has appeared elsewhere.

The claim concerns complete cycles of prime length and exact weighted sums. It does not cover approximate equality, general networks, or composite ring sizes.
