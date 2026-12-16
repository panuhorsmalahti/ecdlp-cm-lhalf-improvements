# Can smooth digit weights replace exact shell identities?

**Result.** Nearly uniform residue counts alone do not justify rounding at an auxiliary prime. For a fixed split of a multiplicative base, smoothing can converge to an average that loses the intended contribution. Forcing exact carry invariance across all reconstruction primes can in turn restore the large powers that splitting was meant to avoid.

This applies to a proposed replacement for the digit tables of [Zhang v1](https://github.com/kzoacn/math/releases/tag/ec-dlog-sqrt12-v1), `shells.tex`, `lifting.tex` and `arithmetic.tex`. It is an algebraic issue independent of curve family. It does not challenge the source's exact shell argument. The proposed replacement would have targeted the $`Y^4`$ frequency factor in [the conditional CM bound](RANK4_REDUCTION.md). It does not establish a saving.

## The averaging problem

Write $`y=v+Bz`$ with arbitrary integral low lift $`v`$ and compensating top variable $`z`$. At an auxiliary prime $`\ell`$ suppose the split monomial has nonzero bases $`a,c`$ and value $`a^v c^z`$. Brackets denote the representative in $`[0,\ell-1]`$. Negative exponents use inverses. A common shift of exponents can be made without changing these values by adding multiples of $`\ell-1`$ in this single-prime test.

Take a random integer $`V`$ with weights proportional to $`\exp(-v^2/s^2)`$, and let $`s`$ grow. For any fixed modulus its residue distribution tends to uniform, by the Riemann sums on each translated grid with spacing equal to the modulus divided by $`s`$. The same holds for symmetric cutoffs whose ratio to $`s`$ tends to infinity. Thus the normalized residue mass $`B\Pr[V\equiv y\bmod B]`$ tends to one.

Let $`r`$ be the order of $`a^B/c`$ modulo $`\ell`$. On the target residue class write $`v=y+Bn`$. Taking residues modulo $`Br`$ shows that

```math
B\sum_{v\equiv y\bmod B}\Pr[V=v]\,
  [a^v c^{(y-v)/B}]
\longrightarrow
\frac1r\sum_{n=0}^{r-1}[a^y(a^B/c)^n].
```

For $`r>1`$ the integer numerator is divisible by $`\ell`$ by the geometric sum. Even if the limiting rational average were recovered exactly, its field reduction is zero. At $`y=0`$ the intended value is one, while the real average is at least $`(r+1)/2`$ because the representatives are distinct and positive. The usual error allowance of one quarter cannot hold. For the source map $`v+A w`$ with independent Gaussian digits, the same limit holds since adding an independent variable preserves convergence to uniform modulo $`Br`$ when the first digit is asymptotically uniform. Here the low monomial is $`a^{v+Aw}`$.

In contrast, if $`c=a^B`$ at the auxiliary prime, the representative is identically $`[a^y]`$ on that class. A mass error of $`\epsilon`$ then incurs at most $`(\ell-1)\epsilon`$ error for this target. More generally, over $`N`$ contributing targets with digit-independent integer representatives bounded by $`F`$, uniform mass error below $`1/(4NF)`$ suffices for rounding the sum, assuming no additional error. This criterion does not supply finite support, interpolation or a way to make split bases coherent.

## Exact carries across primes

For the linear monomial $`\prod_{i=0}^t a_i^{v_i}`$ representing $`\sum_i B^i v_i`$, all carries preserve its value precisely when

```math
a_i^B=a_{i+1}\qquad(0\le i<t)
```

in the multiplicative group. Necessity follows from the elementary carry $`(B,-1)`$. Sufficiency follows by iterating the equations. This statement concerns unrestricted lifts, or a domain containing the relevant comparisons.

Suppose fixed positive integer representatives $`a_i`$ are used for all auxiliary primes. If the product $`Q`$ of distinct primes exceeds every $`|a_i^B-a_{i+1}|`$, coherence forces equality **over the integers**. In particular $`a_0\ge2`$ implies $`\log_2 a_t\ge B^t`$. Equivalently, if even one defect is nonzero, every coherent auxiliary prime divides their common gcd. This is a restriction on fixed representatives. It need not hold for an algorithm that reconstructs a different object.

For a concrete cost comparison, consider a direct positive integer lift with a last digit at position $`t=2g`$, $`B^g=Y`$, and an integer reconstruction bound covering the single value $`a_0^{B^t}`$. Then $`\log_2 Q\ge Y^2`$. In the schedule that scans all $`\ell-1`$ Fourier frequencies at each auxiliary prime, the total number of frequencies is at least $`Y^{4-o(1)}`$. Indeed, if any prime exceeds $`Y^4`$ the conclusion follows at once. Otherwise at least $`Y^2/(4\log_2 Y)`$ distinct primes are needed, and the sum of their periods grows at least quadratically in their count. Thus this direct repair spends the original frequency exponent again. The estimate assumes this reconstruction size and full scans. It is not a bound for sparse interpolation, prime-dependent lifts, or the cost of ECDLP itself.

## Exact finite checks

Run `python -B carry_smoothing.py` with assertions enabled. [Recorded results](carry_smoothing_output.txt) use rational weights $`((b-1)/b)^{v^2}`$ and symmetric cutoffs. The inequalities are checked with integers or rational numbers before printing rounded values.

Take $`B=5,\ p=17,\ a=2`$. Reducing the high base first gives $`c=2^5\bmod17=15`$. At $`\ell=19`$ the ratio $`32/15`$ has orbit $`1,11,7`$, giving mean $`19/3`$. With two low digits $`v+2w`$ the largest normalized residue mass error was below $`2^{-166}`$ while the zero-target value was within $`10^{-5}`$ of that mean. Keeping the high base 32 instead restores the carry relation in the one-digit control.

For five split levels the representatives are $`2,15,2,15,2`$. Their carry defects have gcd 17, excluding every other prime from simultaneous coherence. A separate enumeration modulo 11 checks all 1,000 nonzero base triples at radix three, of which exactly ten respect both carries.
