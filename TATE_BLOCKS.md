# Modular blocks for a fixed Tate quotient

**Local result.** For a fixed unit angle $`Z`$ and unit node $`q`$ modulo a prime power, a finite representative of the Tate quotient numerator through order $`K`$ can be evaluated with square-root blocking on $`O(\sqrt K)`$ indices. With fast polynomial multiplication this costs $`\widetilde O(K^{1/4})`$ modular operations for $`b\le K^{O(1)}`$. There is no expansion into high-degree moments, no discrete logarithm table and no requirement that the geometric denominators be units. The code uses standard Python integer multiplication. The operation bound is parameterized below to distinguish implementation costs from the fast multiplication model.

This applies to a fixed slot of the Tate identity in [Zhang v1](https://github.com/kzoacn/math/releases/tag/ec-dlog-sqrt12-v1), `tate.tex`, independently of curve family. It does **not** sum over the shared scalar sphere, and it gives no improvement of the CM ECDLP constant by itself.

## Rectangles instead of slope comparisons at a fixed angle

Write $`T_i=i(i-1)/2`$, $`G_L(x)=\sum_{j=0}^{L-1}x^j`$ and let $`R`$ be the largest nonnegative index with $`T_{R+1}\le K`$. Define

```math
\begin{aligned}
A(Z)&=\sum_{i=0}^R(-1)^i q^{T_{i+1}} Z^{-bi}G_{b(2i+1)}(Z),\\
D(Z)&=\sum_{i=0}^R(-1)^i q^{T_{i+1}}(Z^{-bi}-Z^{b(i+1)})=(1-Z)A(Z),\\
F(Z)&=\sum_{r=1}^R (-1)^r q^{T_{r+1}} G_{L_r}(Zq^r),\\
L_r&=1+\left\lfloor K/2^{\lfloor\log_2 r\rfloor}\right\rfloor,\\
C(Z)&=A(Z)+D(Z)\bigl(F(Z)-Z^{-1}F(Z^{-1})\bigr).
\end{aligned}
```

As formal polynomials in $`q`$ with Laurent coefficients in $`Z`$,

```math
C(Z)\equiv\Lambda(q)\mathcal H_b(Z,q)\pmod {q^{K+1}}.
```

The paired zero row of the signed quotient gives $`A`$. The other two parts pair $`(\nu,k)=(r,j)`$ and $`(-r,-1-j)`$ for $`r\ge1,j\ge0`$. Their common exponent excluding the theta index is $`T_{r+1}+rj`$, and their signed Laurent contribution is $`(-1)^r(Z^j-Z^{-1-j})`$. The remaining theta terms at $`l=-i,i+1`$ give $`D`$. An omitted term with $`j\ge L_r`$ has $`rj>K`$. Every exponent is nonnegative, so padding within each dyadic rectangle preserves all low coefficients. The representative has degree at most $`4K`$ in $`q`$ for independent $`Z`$.

At an actual unit node the algorithm evaluates **this finite representative**, including terms above $`K`$. It is not evaluating the infinite series there. The distinction matters for interpolation.

## A division-safe block sum

A rectangle starting at $`r_0`$ of length $`n`$ contributes to $`F`$ the factor $`(-1)^{r_0}q^{T_{r_0+1}}`$ times

```math
S(n,a,q,z,L)=\sum_{i=0}^{n-1}a^i q^{T_i} G_L(zq^i),
\qquad a=-q^{r_0+1},\quad z=Zq^{r_0}.
```

Take $`H=\lfloor\sqrt n\rfloor`$ for $`n>0`$. For full blocks index $`i=jH+r`$ and put $`X_j=q^{jH}`$. Removing $`a^{jH}q^{T_{jH}}`$ leaves one polynomial evaluated at $`X_j`$,

```math
B(X)=\sum_{r=0}^{H-1}a^r q^{T_r} X^r G_L(zq^r X).
```

Write $`d_r=1-zq^rX`$, $`d=\prod_r d_r`$ and $`P=\prod_j(X-X_j)`$. Then $`dB=U-X^L V`$ where

```math
U=\sum_r a^r q^{T_r} X^r\prod_{s\ne r}d_s,\qquad
V=\sum_r a^r q^{T_r}(zq^r)^L X^r\prod_{s\ne r}d_s.
```

A product tree combines the two numerators, factoring out the lowest power of $`X`$ on each subrange. No polynomial of degree proportional to $`L`$ is needed. Compute $`X^L\bmod dP`$ by binary powering. Take the remainder $`J=(U-X^LV)\bmod dP`$ and perform **exact polynomial division** $`J/d`$. Indeed $`J=d(B-CP)`$ for some polynomial $`C`$, so the quotient has the desired values modulo $`P`$. Both divisors have unit leading coefficient when $`z,q`$ are units, even over a ring with zero divisors. No inversion of $`d(X_j)`$ occurs. Repeated points are harmless for the remainder tree. Use ordinary binary geometric sums for the final incomplete block.

For $`M=p^k`$ the outer paired sum $`A`$ also needs care. Choose an integer representative $`z`$ of $`Z`$, replacing 1 by $`1+M`$ if necessary. Set $`f=\gcd(1-z,M)`$. Evaluate both halves of $`D`$ using $`S`$ with $`L=1`$ and bases $`-qz^{\pm b}`$ modulo $`Mf`$. Divide its representative by $`f`$ as an integer, then divide by the unit $`(1-z)/f`$ modulo $`M`$. This yields $`A\bmod M`$ because the exact Laurent identity holds modulo $`Mf`$ and $`z`$ is a unit. The lift uses at most twice the modulus bit length.

## Cost and scope

With polynomial multiplication cost $`\mathsf M(h)`$ for length $`h`$, the full-block calculation costs $`\widetilde O(\mathsf M(\lceil\sqrt n\rceil))`$ operations, hiding logarithms of $`n,L`$ and the exponents. Reversed-polynomial Newton inversion gives the divisions because only a unit constant coefficient is needed. The tail has fewer than $`H`$ terms. Summing over geometrically increasing rectangles and the two theta sums gives $`\widetilde O(\mathsf M(1+\lceil K^{1/4}\rceil))`$ work and $`\widetilde O(1+K^{1/4})`$ stored ring elements using ordinary fast product trees. The code packs bounded polynomial coefficients into integers using disjoint bit ranges for the **output** coefficients, including the convolution growth allowance.

The [prime-power Fourier analysis](PRIME_POWER_MODES.md) counts modes for arbitrary scalar tables. The block algorithm takes advantage of the particular index structure and needs neither those tables nor their polynomial weights. For fixed scalar data each quotient slot can be evaluated separately. For free scalar digits the angle depends on the entire scalar assignment. A table of evaluated blocks per assignment could be exponentially large. Also, substituting a degree-$`K`$ angle polynomial into a representative with Laurent exponents of order $`K`$ can cost order $`K^2`$ in degree after denominator clearing. Independent lifting of split powers can destroy the shared ratio used here. Both issues remain open for the full reduction.

## Reproduction

Run `python -B tate_blocks.py` with Python 3.10+ and assertions enabled. [Recorded checks](tate_blocks_output.txt) include 216 block comparisons over prime powers and composite moduli, 192 literal signed-sum comparisons with low-coefficient identity checks, and direct geometric comparisons through $`K=10^8`$. The formal check multiplies back by $`\Theta(Z)`$ and also checks the special value at one. When $`1-Z`$ is a zero divisor, multiplication back alone would not prove equality. The independent enumeration checks the finite representative directly.

The larger tests check $`C(Z)=Z^{b-1}C(Z^{-1})`$. A separate timing run at $`K=10^{12}, b=100003, q=19, Z=43, M=101^3`$ gave 597235 by both methods, about 7.8 seconds by direct geometric sums and 1.9 seconds by blocks on this machine. At $`K=10^6`$ the direct calculation was faster. These are single-run local timings. Reproduce the large comparison with

```sh
python -B -c "from tate_blocks import rectangular,blocks,direct; from time import perf_counter; args=(10**12,100003,19,43,101,3); t=perf_counter(); a=rectangular(*args,method=direct); s=perf_counter(); b=rectangular(*args,method=blocks); print(a,b,s-t,perf_counter()-s); assert a==b==597235"
```
