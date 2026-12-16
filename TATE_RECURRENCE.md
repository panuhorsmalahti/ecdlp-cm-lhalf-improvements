# Can the shifted Tate units satisfy a short recurrence?

**Result.** For raw shifted columns with fixed nodal parameters, even the first logarithmic derivatives of the Tate units have generically nonsingular Hankel minors of every size available in the column list. This rules out a short common multiplicative recurrence in the truncated series ring in this setting. The argument uses no random coefficient model. A separate finite experiment examines what survives evaluation and change of characteristic.

This is an obstruction to one route in [the shared scalar analysis](SHARED_SCALAR.md). It does not improve the ECDLP constant or imply a lower bound for ECDLP.

## First-order formula

Use the degeneration in [Zhang v1](https://github.com/kzoacn/math/releases/tag/ec-dlog-sqrt12-v1), `tate.tex`, with a nonsingular short model $`y^2=x^3+ax+b`$ in characteristic $`p>3`$. This includes both ordinary CM families in [the proposed reduction](RANK4_REDUCTION.md). Let $`D\ge2`$ be prime to $`p`$. Take raw columns $`[D^j]P`$ for $`0\le j\le 2m-2`$. For stride $`g`$ in radix $`B`$ take $`D=B^g`$. The base point varies on the curve. Fix all branch values $`u_j=U_j(0)`$ independently of the point, nonzero, different from $`\pm1`$ and distinct up to inversion. Either choice of branch is allowed.

Write $`\xi_j=u_j/(1-u_j)^2`$. At $`t=0`$ the five change-of-coordinate equations give

```math
S'=-1,\qquad z'=5-a,\qquad r'=-2z',\qquad \gamma'=1+6r'.
```

Differentiating $`\xi_j+(x([D^j]P)-\xi_j)S=\gamma^2 X(U_j,t)+r`$ gives

```math
c_j(P)=\frac{U'_j(0)}{U_j(0)}
=\frac{(1-u_j)^3}{u_j(1+u_j)}
\left(\xi_j-x([D^j]P)-2\gamma'\xi_j-r'-u_j-u_j^{-1}+2\right).
```

In particular each entry is affine in a shifted abscissa with a **nonzero** coefficient. The argument below concerns this specific degeneration. It does not cover nodal parameters chosen as functions of the point, arbitrary column regularization, or a different interpolation family.

## Proposition and proof

Every nonempty square minor of $`H=(c_{i+j})_{0\le i,j<m}`$ is a nonzero rational function of $`P`$. For a minor with largest index sum $`L`$, its pole divisor has degree at most

```math
2\sum_{j=0}^L (L-j+1)D^{2j}
\le \frac{2D^{2L}}{(1-D^{-2})^2}.
```

Indeed $`x`$ has a double pole at the identity and no other poles. Multiplication by $`D^j`$ is separable of degree $`D^{2j}`$ because $`p\nmid D`$. Thus $`c_j`$ has a double pole at every point of the geometric kernel. For each index sum $`j`$ there are at most $`L-j+1`$ entries with that sum, by counting the two nonnegative deficits from the maximum row and column. The sum of the pole divisors of all entries bounds the poles of the determinant, even when some kernels overlap.

For nonvanishing, a one-entry minor is nonconstant. For a larger minor the bottom-right entry is the unique occurrence of $`c_L`$. Its cofactor is nonzero by induction, with largest index sum at most $`L-2`$. Its zeros, counted with multiplicity, have total degree at most $`2D^{2L-4}/(1-D^{-2})^2`$. There are

```math
D^{2L}-D^{2L-2} > \frac{2D^{2L-4}}{(1-D^{-2})^2}
```

geometric points killed by $`D^L`$ but not by $`D^{L-1}`$, since $`2<D^4(1-D^{-2})^3`$ already at $`D=2`$. At least one of them avoids the cofactor zeros. All other entries are regular there. Expansion at that point gives a pole in the determinant. This proves the proposition.

Consequently among points where the entries are defined, at most

```math
\left(\binom{2m}{m}-1\right)\frac{2D^{4m-4}}{(1-D^{-2})^2}
```

can have any singular minor, by summing the zero counts. Intersect this exceptional set with the admissible points in a particular finite subgroup before drawing a probability conclusion. The bound can exceed the subgroup size. For example, with $`D=Y`$, $`m\le(1/4-\epsilon)\log_Y p`$ for fixed $`0<\epsilon<1/4`$ and $`\log Y\to\infty`$, it is $`o(p)`$. This gives a small exceptional fraction on a set of $`\Theta(p)`$ admissible points when such a set is available. It gives no guarantee for a particular input.

## What this excludes

Suppose a common multiplicative relation on the sampled sequence holds through any degree $`K\ge1`$,

```math
\prod_{j=0}^{m-1} U_{i+j}(t)^{v_j}
   = A_i \pmod {t^{K+1}},\qquad 0\le i<m,
```

with constant nonzero $`A_i`$ and integer coefficients $`v_j`$. Logarithmic differentiation at zero gives $`Hv=0`$. At a point with nonsingular $`H`$ this forces every $`v_j`$ to be divisible by $`p`$. In particular no monic multiplicative recurrence of order below $`m`$ works. This also applies to powers with a common exponent prime to $`p`$. The unit coefficient in a monic relation matters in positive characteristic.

The same argument reaches a restricted class of node identities. Write $`F_j=[U_j]_K`$ as an ordinary polynomial. If a **single** exponent vector works in the input field on more than $`K\max(\sum_j v_j^+,\sum_j v_j^-)`$ distinct nodes with all required bases nonzero, cross-multiplication and the polynomial root bound give the formal relation. Here $`v^+,v^-`$ are the nonnegative positive and negative parts. This does not cover exponents that vary by node or by auxiliary prime. Reduction of canonical integer representatives to another characteristic need not respect a relation in the input field in either direction.

## Experiments on both CM models

Run `python -B tate_recurrence.py` with assertions enabled. [Recorded output](tate_recurrence_output.txt) includes exact series residuals checked internally, determinant witnesses, and rank counts. The fixtures over $`\mathbb F_{1093}`$ use $`y^2=x^3+7`$ at $`(3,329)`$ and $`y^2=x^3+x`$ at $`(2,292)`$. For the 21 raw columns $`[5^j]P`$ the positive nodal branch starts at $`5^{j+1}`$. The script checks admissibility and verifies the transformed Tate and moving curve equations through degree 24.

| Model | First derivative determinant, stride 1, size 11 | Stride 2, size 6 | Abscissas with any singular minor, size 3 test |
|---|---:|---:|---:|
| j = 0 | 353 | 777 | 5 of 567 |
| j = 1728 | 492 | 698 | 4 of 512 |

The size-three test uses the first five columns and all 19 nonempty minors. It enumerates distinct eligible abscissas on each curve. It is separate from the tests at the two fixed points.

For stride two the script also forms $`[U_{2j}^e]_k`$ for $`e=1,5,25`$ and depths $`k=0,1,6,12,24`$. These powers occur in the digits of a Laurent index $`25l+k'`$. It evaluates at every nonzero field node, discards nodes with any of the 33 bases zero, takes representatives from 0 to 1092, then maps them into each auxiliary prime field. The operation order matters. Taking the power after evaluating a truncated series could change the result. For $`\ell=2039,4079`$ the script computes the logarithm table and ranks modulo the odd prime $`q=(\ell-1)/2`$. A full rank modulo this divisor already excludes a shorter monic recurrence modulo $`\ell-1`$.

At depth 24 there were 1,055 retained nodes for j = 0 and 1,056 for j = 1728. At **every** retained node for each prime, stacking the three six-column Hankel matrices gave rank six. A few individual matrices had rank five. These are small tests of actual curve-derived coefficient slices with denominator exponent zero. The depths are below the source's full degree requirement, the two primes do not constitute a CRT reconstruction, and no complete scalar node or ECDLP computation is claimed.

The next possible escape is to exploit structure that survives without a shared scalar recurrence, or change the degeneration itself. In particular a different choice of abscissa path can change the first derivative, but it must preserve the degree, projection and interpolation bounds.
