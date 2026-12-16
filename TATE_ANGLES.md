# All cyclic angles of a Tate quotient and sums on a scalar sphere

**Local result.** For the [finite rectangular representative](TATE_BLOCKS.md), all $`m`$ angles in a cyclic group can be evaluated together with a logarithmic number of polynomial convolutions of length $`O(m)`$. The algorithm works over prime powers and needs no inverse of a geometric denominator. It also gives an exact sum of several such tables on a scalar sphere when their arguments are affine in the exponent. The cost of this second step depends on the number of distinct partial exponents that survive each cut.

This extends the fixed-angle computation to variable angles. It applies to coherent modular powers, independently of curve family. There is no improved ECDLP constant for either CM family here. In particular $`m`$ is a numerical period, not its bit length.

## All angles with no interpolation divisions

Work modulo $`Q>1`$ with a unit $`g`$ satisfying $`g^m=1`$. Take $`q=g^s`$ and $`Z=g^t`$ for $`0\le t<m`$. The exponents and period are inputs. Repeated angles are allowed. Use $`A,D,F,C,R,T_i`$ from the [fixed-angle derivation](TATE_BLOCKS.md). The coefficient

```math
w_i=(-1)^i q^{T_{i+1}}
```

has period dividing $`2m`$ because $`T_{i+2m+1}-T_{i+1}=m(2i+2m+1)`$. This avoids a parity error for even periods.

### The paired zero row

Each index $`i`$ in $`A`$ adds $`w_i`$ on the Laurent interval starting at $`-bi`$ of length $`b(2i+1)`$. Fold the positions modulo $`m`$. For each representative $`i_0\in[0,2m)`$ count the $`n`$ occurrences $`i_0+2mj\le R`$ with $`j\ge0`$. Write $`b(2i_0+1)=cm+r`$ with $`0\le r<m`$. Their total number of complete cycles is

```math
nc+4b\binom n2.
```

The remainder is the same cyclic interval of length $`r`$ for all occurrences. Add the complete cycles to a shared constant and the remainders to a difference array, splitting at the wrap point. One prefix sum produces all $`m`$ folded coefficients $`a_j`$.

Evaluate them simultaneously by the identity

```math
A(g^t)=g^{-T_t}\sum_{j=0}^{m-1}(a_jg^{-T_j})g^{T_{j+t}}.
```

Reversing the first sequence gives an ordinary convolution. This uses $`T_{j+t}-T_j-T_t=jt`$ over the integers and involves no division by two in the coefficient ring.

### Nonzero rows

On a dyadic band $`d\le r<\min(2d,R+1)`$ the common geometric length is $`L=1+\lfloor K/d\rfloor`$. Build the arrays

```math
H_j=\sum_{\substack{r\ \mathrm{in\ band}\\-sr\equiv j\bmod m}}w_r,\qquad
G_j=\sum_{i=0}^{L-1}(g^j)^i .
```

Compute $`H`$ by counting occurrences modulo $`2m`$ and $`G`$ by binary doubling. The band's contribution to $`F(g^t)`$ is $`\sum_j H_jG_{t-j}`$ with cyclic subscripts. This remains true when $`s`$ is not invertible modulo $`m`$. Sum the bands, then use $`D(Z)=(1-Z)A(Z)`$ to form

```math
C(g^t)=A(g^t)\left[1+(1-g^t)\left(F(g^t)-g^{-t}F(g^{-t})\right)\right].
```

No division is needed even at $`Z=1`$ or when $`1-Z`$ is a zero divisor. Counting, doubling and convolution cost $`O((\mathsf M(m)+m\log(K+2))\log(K+2))`$ modular operations with a length-$`m`$ polynomial multiplication cost $`\mathsf M(m)`$, up to exponent setup. This excludes the bit cost of index arithmetic on $`K,b,m`$ and of modular operations. Live tables take $`O(m)`$ ring elements. For a common node and truncation the entire $`F`$ table is independent of $`b`$.

## Several angles on the same sphere

The implemented sum over $`x\in\mathbb Z^n`$ is

```math
\sum_{\|x\|^2=J}g^{P(x)}
\prod_{a=1}^h C_a\!\left(g^{u_a+\sum_i L_{ai}x_i}\right)\pmod Q
```

for an integer-valued quadratic $`P`$ specified by linear, binomial and mixed coefficients. Tables can be reused. After a prefix $`S`$ with suffix $`T`$, retain the squared cost, the linear effect on future variables from the mixed block $`P_{S,T}`$ and the partial exponents of slots $`I`$ whose nonzero coefficients meet both sides. When the last variable of a slot is consumed, multiply its table entry into the state weight and discard its argument. A constant slot is handled at initialization. The phase accrued within the prefix is already in the modular weight.

For fixed cost, equal states give the same multiplier for each continuation. This proves the merging rule by induction. Before cancellation the number of distinct states is bounded by

```math
(J+1)\left|\operatorname{im}
\begin{pmatrix}P_{S,T}^{\mathsf T}\\L_{I,S}\end{pmatrix}
\bmod m\right|.
```

The implementation tests at most $`2\lfloor\sqrt J\rfloor+1`$ next digits per state and uses polynomial work in the number of variables, slots and coefficient bit lengths per transition. For nearest-neighbor interactions the effect and the crossing linear forms depend only on the last digit, so at most $`(J+1)(2\lfloor\sqrt J\rfloor+1)`$ states suffice. With dense shifted angles the [shared scalar obstruction](SHARED_SCALAR.md) still matters. Total work must include constructing the tables and obtaining all base exponents.

## What is and is not preserved

The finite representative agrees with the Tate quotient times $`\Lambda`$ through formal order $`K`$. Evaluating it at a modular unit includes its higher terms. Coherence means, for example, that a contribution with exponent $`B^i x_j`$ uses the $`B^i`$th power of the same modular base used for $`x_j`$. Truncating powered series separately and reducing their representatives at an auxiliary prime need not preserve this property. The code does not replace that step in [the conditional CM reduction](RANK4_REDUCTION.md). Working directly over the original prime field may require period $`p-1`$ and unknown base logarithms. Neither cost can be assumed small. A full node also contains other factors and interpolation degree constraints.

## Reproduction

Run `python -B tate_angles.py`. [Recorded results](tate_angles_output.txt) include 840 fixed-angle comparisons over five rings or subgroups, 30 mixed sphere comparisons, and two curve-derived tests. In the [previous fixtures](TATE_RECURRENCE.md) over the field of size 1093 we evaluate the raw Tate units at node 2 through depth 24, then form three shifted angles with offsets 0, 2 and 4 and multiplier 25. An additional scalar quadratic is synthetic. Direct enumeration using unit products and the fixed-angle evaluator gives the same sum over all 104 points of each sphere of squared radius 9. The resulting sums are 708 for j = 0 and 1020 for j = 1728. Both calculations assume coherent powers after evaluation.

For the synthetic path with 40 variables, 39 neighboring angle differences, $`J=12`$ and modulus 125, the sphere has 24,147,448,985,920 points. The dynamic program used at most 63 nonzero states and returned 99, checked by a separate last-digit recurrence. The reused table at $`K=10^{60}`$ was checked by reciprocal symmetry. It is not a full curve computation.

A single timing comparison at $`K=10^6`$ took about 0.003 seconds for the table versus 2.61 seconds for 100 separate calls to the earlier polynomial block evaluator. This measures reuse at a small period. It does not compare against every possible fixed-angle algorithm.

```sh
python -B -c "from time import perf_counter as clock; from tate_angles import all_angles,rectangular; t=clock(); a=all_angles(10**6,101,2,7,100,125); u=clock(); b=[rectangular(10**6,101,3,pow(2,i,125),5,3) for i in range(100)]; print(u-t,clock()-u); assert a==b"
```
