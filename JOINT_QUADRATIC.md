# Joint quadratic sums with a signed pair of lifts

**Scope.** This experiment removes the scan over box positions for periodic quadratic phases and for one specific signed inequality between two blocks. It gives no improved ECDLP constant on any curve family. The large example has a small phase modulus. Its box size is unrelated to the size of a solved group.

The input comes from [compressed shells](COMPRESSED_SHELLS.md). The last-slope example is motivated by [Zhang v1](https://github.com/kzoacn/math/releases/tag/ec-dlog-sqrt12-v1). We use the cross-term image idea discussed in [the earlier coupling notes](https://github.com/panuhorsmalahti/ecdlp-lhalf-research-notes/blob/main/C11_COUPLING_PHASE_OPTION.md) at every cut of a variable ordering.

## Periodic part

Take an odd prime $`B>h`$, total squared cost at most $`h`$, and $`h`$ blocks with the signed shell weights from [rotating shells](ROTATING_SHELLS.md). For $`L=(B-1)/2`$, the lift of one block is $`x=\sum_{j=1}^L j u_j`$ and its cost is $`\sum_j u_j^2`$. The evaluator retains a histogram of the phase modulo $`M`$ and the coefficients of external variables. The internal phase has form

```math
\sum_i \left(a_i x_i+d_i\binom{x_i}{2}\right)
+\sum_{i<j} C_{ij}x_ix_j.
```

Use period $`P=2M`$ for individual lifts, since shifting by $`P`$ changes every binomial term by a multiple of $`M`$. A shift by $`M`$ alone can fail for even $`M`$. In the logarithmic derivative recurrence of the compressed shell, each balanced box of multiplier $`m`$ has a cycle of length $`P/\gcd(P,m)`$. Count complete cycles and one remainder, then perform the recurrence in the cyclic polynomial ring over the integers. Each division by the cost is exact because it recovers a coefficient of the original integral generating series.

After processing a prefix $`S`$, keep its cost, accumulated phase and vector $`C_{S,T}^{\mathsf T}x_S\bmod M`$ on every remaining or external coordinate in $`T`$. Equal states give equal contributions for every continuation. Adding a coordinate consumes its entry in this vector and adds its row times its lift to the remaining entries. Sum equal states with multiplicities and apply the shell weights at the end.

For a given order let $`W`$ be the largest cardinality of a cut image over $`\mathbb Z/M\mathbb Z`$. There are at most $`(h+1)MW`$ states per layer. With polynomially many external coordinates the periodic computation takes $`W\,\mathrm{poly}(h,M,\log B)`$ arithmetic operations on reduced inputs. The bound is polynomial in the **value** of the modulus. The optional raw pair filter in the reference evaluator falls outside this bound.

A path in its natural order and the dense example $`C_{ij}=(i+1)(j+1)`$ both have $`W\le M`$. A matching at $`M=4`$ gave 4 distinct effects with adjacent partners and 256 with separated partners, with equal output histograms.

**Obstacle.** For even $`h`$ and a prime $`p>2h`$ dividing $`M`$, use symmetric off-diagonal entries $`1/(i+j+1)\bmod p`$ with zero-based indices. Every balanced cut is invertible modulo $`p`$. A linear dependence would give a sum of simple fractions vanishing at all column indices. Clearing the denominators gives a polynomial of degree below the number of roots, and evaluating at each pole then forces every coefficient to vanish. Thus every order has $`W\ge p^{h/2}`$. For $`B>2p`$ even cost-one lifts per processed block reach all residues modulo $`p`$. This synthetic example limits the explicit state method. It establishes no lower bound for CM phases.

## Exact sign before folding

For one digit level, zero top digits and the illustrative last slope $`1/16`$, take the signed factor and phase

```math
\begin{aligned}
\chi(\nu,k)&=\mathbf1_{16\nu>k}-\mathbf1_{k<0},\\
Q&=\binom{\ell}{2}+\binom{\nu+1}{2}+\nu k
 +(3\ell+k)(2+x)+\tfrac M2(\ell+\nu).
\end{aligned}
```

Here $`M=12`$, $`h=3`$ and $`x`$ remains external. Replacing the lifts by residues before testing the sign changed the answer on every small fixture.

For the first indicator, take two compressed box templates with positive multiplier lists $`a,b`$. Reflect the first set of digits and translate the second to start at zero. Enforce their upper bounds by inclusion-exclusion. For shift indices $`i,j`$ use coefficients of degrees $`i,j`$ in $`\prod_{m\in a}(1-z^m)`$ and its counterpart for $`b`$. The resulting unbounded weighted sums $`u,v`$ satisfy

```math
\nu=X-u,\quad k=Y+v,\quad X=L\sum a-Bi,\quad Y=-L\sum b+Bj,
\qquad 16u+v\le 16X-Y-1.
```

Set $`D=\operatorname{lcm}(P,a_1,\ldots,b_1,\ldots)`$ over all present multipliers. For a list of length $`r>0`$, the number of representations of $`u_0+Dt`$ for fixed $`0\le u_0<D`$ is polynomial in $`t\ge0`$ of degree at most $`r-1`$. Indeed,

```math
\prod_{m\in a}(1-z^m)^{-1}
=\frac{\prod_{m\in a}(1+z^m+\cdots+z^{D-m})}{(1-z^D)^r}.
```

The numerator has degree below $`rD`$. A shift by $`s`$ strides contributes a binomial polynomial $`\binom{t-s+r-1}{r-1}`$ which vanishes for $`0\le t<s`$ because $`s<r`$. The first $`r`$ values therefore suffice. Empty lists are point masses at zero.

For two fixed residues the remaining domain is $`16t+w\le N`$ with nonnegative indices. Sum the second polynomial through $`N-16t`$, multiply by the first, then sum through $`\lfloor N/16\rfloor`$. Both sums use finite differences. For the second indicator count negative second lifts separately and multiply by the unrestricted first histogram. Restore the template factorials by exact division before applying shell weights.

Since the sum of all multipliers is at most $`h`$, $`D\le P2^h`$. There are at most exponentially many templates by comparison with ordered compositions. This gives $`2^{O(h)}\mathrm{poly}(M,h,\log B)`$ work for the signed pair, with no loop of length $`B`$. The same triangle calculation allows a positive integer slope in place of 16. The unit coefficient on the second variable matters.

## Reproduction and next test

Run `python -B joint_quadratic.py` and `python -B joint_cone.py` with Python 3.10+ and assertions enabled. [Recorded output](joint_quadratic_output.txt) includes 30 periodic comparisons, 70 balanced cuts, 56 signed cost-pair comparisons and three complete signed histograms checked against direct enumeration. The two scripts print the same three fixtures. The $`B=2^{61}-1`$ runs are smoke tests only.

The next test is a sign on **multi-digit** lifts. Splitting a lift across a cut can require a carry in addition to the phase vector. Bound the number of reachable carries together with the cut image for actual quotient sums, including external coordinates. Until those bounds and the full modulus and node costs are known, the single-pair result cannot justify a saving over $`\sqrt{6}`$.
