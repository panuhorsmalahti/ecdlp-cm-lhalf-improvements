# Compressing signed digit shells into bounded integer sums

**Result.** For the [full-symmetry shell](ROTATING_SHELLS.md) with odd prime radix $`B=2k+1`$ and h simultaneous residues, one can replace kh variables by a signed sum of at most $`8^h`$ terms with **at most h integer variables per term**. Each new variable is in $`[-k,k]`$. The equality preserves the exact integer lifts, including their multiplicities after cancellation. A direct application of the interval evaluator in [Zhang v1, Sections 6-10](https://github.com/kzoacn/math/releases/tag/ec-dlog-sqrt12-v1) loses the prospective saving. There is no new ECDLP time bound here.

## 1. Single-block compression

Work over integer Laurent polynomials in X with a formal variable q. The markers track the lifted integer and the shell cost respectively. Write

```math
\theta(q,X)=\sum_{u\in\mathbb Z} q^{u^2}X^u,\quad
F(q,X)=\prod_{j=1}^k\theta(q,X^j),\quad
S_m(X)=\sum_{x=-k}^k X^{mx}.
```

Set $`G=q(\partial_q\theta)/\theta=\sum_{t\ge1,m}g_{t,m}q^t X^m`$. Its coefficients are integers because the constant term of theta in q is one. The identity $`\theta G=q\partial_q\theta`$ determines them recursively. They are symmetric under negating m. They vanish when $`|m|>t`$ by induction using $`|u|\le u^2`$. Logarithmic differentiation of the finite product gives

```math
D_t=[q^t]\frac{q\partial_q F}{F}
=k g_{t,0}+\sum_{m=1}^t g_{t,m}(S_m-1).
```

This step replaces a sum over k positions by at most t box symbols and one constant. Let $`A_n=n![q^n]F`$. Then $`A_0=1`$ and

```math
A_n=\sum_{t=1}^n\frac{(n-1)!}{(n-t)!}D_t A_{n-t}.
```

Every monomial is a product of boxes indexed by positive integers whose sum is at most n. With sorted indices the number of possibilities is at most $`2^n`$ by counting compositions of all sizes through n, including the empty one. The storage and arithmetic per term are polynomial in h and the bit length of B. For example, expanding the reciprocal of theta through order t uses at most t factors of its positive-degree part, with at most $`2\sqrt t`$ choices per factor. The recurrence for A has at most $`2^n`$ composition paths, whose factorial ratios telescope to at most $`n!`$. These bounds give polynomial coefficient bit lengths even before cancellation.

## 2. Simultaneous blocks, carries and weights

For h blocks with shell weights $`w_s`$ the full signed Laurent polynomial, cleared by $`h!`$, is

```math
\sum_{n_1+\cdots+n_h\le h}
 w_{\sum_i n_i}\frac{h!}{\prod_i n_i!}\prod_i A_{n_i}(X_i).
```

The factorial ratio is integral by the multinomial identity with a slack variable. The number of choices of the nonnegative orders is $`\binom{2h}{h}\le4^h`$. Expansion gives at most $`8^h`$ terms, each with at most h box variables. Within a term the lifted digit is a linear form $`\sum_j m_j x_j`$ with absolute value at most kh. Negation acts by negating all positions. The Laurent identity holds before reduction modulo B, so each prescribed lift has its original total coefficient. In particular any subsequent test on lifts, including the next carry, can be applied after expansion. A quadratic phase stays quadratic after the linear substitution. An algorithm needing the individual original vector beyond its cost and lift would require another argument.

When $`B>h`$ is prime, the weights themselves can be found without visiting the B residues. Modulo $`X^B-1`$, each $`S_m`$ used is $`U=\sum_{i=0}^{B-1} X^i`$ because $`1\le m\le h`$. Store a pair for the polynomial $`a+bU`$ using $`U^2=BU`$. A product of j positive boxes contributes $`B^{j-1}U`$. Divide the two coefficient counts by $`n!`$ over the integers. This gives the series for zero and any nonzero residue. The triangular solve of the preceding note now uses h+1 rows. One may run the recurrence entirely on pairs to obtain weights in polynomial time in h and log B. The script instead reuses the expanded terms to check that the compression agrees with direct enumeration.

Across levels multiply the clearings. The logarithm of their product is at most $`\sum_i h_i\log(\max(2,h_i))`$. If the field characteristic divides the product, division must retain the extra p-adic digits as in Zhang's lifting argument. Individual terms need not divide exactly. Only the combined expression does.

## 3. Where the proposed speedup fails

Let $`n`$ now denote field bit length, $`d=\Theta(\sqrt{n/\log n})`$, $`g=\Theta(\sqrt{\log n})`$ and $`\log B=\Theta(\sqrt n)`$. Use B for an angle digit radix comparable in size to Zhang's radix. This discussion grants compatible digit and height bounds. It does not require the scalar search radix itself to be prime. There are $`S=\sum_i h_i=O(dg)=O(\sqrt n)`$ digit slots in one separated group. Across levels the term count $`8^S`$ fits the allowed overhead. The compressed dimension does too.

But there is an explicit product of h full boxes at each level. Take order one in every block. Here $`A_1=S_1-1`$ and $`w_h=1`$. The product with one box per block has coefficient one before clearing, and no other order allocation can produce that same formal monomial. It is the usual balanced-digit box. Products over the levels contain the analogous term in S variables. This concerns the displayed expansion, not uniqueness as Laurent polynomials under other identities.

In the literal dyadic schedule of `windows.tex` each extra box of length B generates at least $`1+2\lceil\log_2 B\rceil`$ scale choices. For groups with $`S=\Theta(dg)`$ the corresponding Cartesian schedule has log cost at least $`\Omega(S\log\log B)=\Omega(\sqrt n\log n)`$. The target log cost is only $`O(\sqrt{n\log n})`$. The former exceeds the latter by a growing factor. Missing positive-definite damping cannot rescue this estimate. If needed, a redundant ball containing all position boxes gives positivity and one extra short table per level, but leaves these scale choices in place.

A partial replacement also fails in this accounting on groups with $`\Theta(d)`$ active slots per replaced level. Removing one original low shell saves at most $`O(\log B+\log n)=O(\sqrt n)`$ bits of log frequency cost. The new box scale product adds $`\Omega(d\log n)=\Omega(\sqrt{n\log n})`$ bits. A thin exceptional level may be cheaper but changing only a bounded number of levels cannot lower the leading constant this way.

### A counting obstruction for alternative box expansions

Consider an exact pointwise representation by $`T\le\exp(O(h))`$ branches, each with at most Ch independent integer intervals of lengths at most $`B^C`$ for fixed $`C\ge1`$. Assume all degrees of freedom producing the h residues come from those intervals. Covering all $`B^h`$ labels requires one branch with product of lengths at least $`B^h/T`$. On that branch lengths below $`B^{1/(2C)}`$ contribute at most $`B^{h/2}`$ in total. Therefore at least $`h/(2C)-O(h/\log B)`$ intervals are long. This obstructs just repacking the positions into shorter independent boxes with the same scale-by-scale schedule. It does not cover unrestricted Gaussian variables, alternative evaluation algorithms or extra residue-generating constraints.

## 4. Verification

Run `python -B compressed_shells.py` with assertions enabled. [Recorded results](compressed_shells_output.txt) include the following.

- Direct and compressed counts agree at every integer lift through the chosen cutoffs for B = 5, 17, 41 and 257. Two consecutive levels cover all 625 and 83,521 target pairs for B = 5 and 17 respectively.
- Two coupled quadratic-phase tests compare exact integer sums including all cancellations and check late division modulo 2, 3, 5 and 101. A control at radix 17 gives 4 modulo 101 for the coupled square versus 56 when its cross term is dropped.
- At $`B=2^{61}-1,h=18`$ the script constructs 6,179 one-block terms across orders 0 through 18, solves all 19 weight equations, and evaluates selected linear characters. This smoke test does not enumerate the simultaneous expansion or run the analytic pipeline.

The remaining problem is joint evaluation of coupled signed boxes without paying an independent dyadic-scale loop for each long position. Scalar geometric-series evaluation alone does not address it.
