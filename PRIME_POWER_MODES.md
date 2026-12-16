# Optimal Fourier lifts for prime-power reconstruction

**Scope.** This is an exact compression of the final scalar character table in [Zhang v1](https://github.com/kzoacn/math/releases/tag/ec-dlog-sqrt12-v1), `arithmetic.tex`. The prime case works with either CM family in [the conditional reduction](RANK4_REDUCTION.md). The prime-power variant below concerns unit bases only. It gives a smaller algebraic representation with polynomial weights, whose evaluation cost remains a separate problem. Neither result lowers the ECDLP constant.

Let $`p`$ denote an **auxiliary** odd prime, $`k\ge1`$, $`Q=p^k`$, $`m=p-1`$ and $`N=mp^{k-1}`$. Choose an integer $`g>1`$ generating the units modulo $`Q`$ and primitive modulo $`p^2`$ as well. In the prime case the latter condition can be arranged by changing the representative by $`p`$ if necessary, by the binomial expansion. Write $`\varphi`$ for Euler's totient.

We want an integer sequence $`F(n)\equiv g^n\bmod Q`$ for every nonnegative integer $`n`$. Ordinary Fourier modes mean complex exponentials with root-of-unity bases. Count conjugate frequencies separately. A mode with a polynomial prefactor of degree $`j`$ costs $`j+1`$ in the weighted count, corresponding to the coefficients of that polynomial. The minima in these models are

| Model | Minimum count |
|---|---:|
| Periodic integer lift, arbitrary period | $`p^{k-1}\varphi(m)`$ |
| Integer lift with polynomial prefactors | $`k\varphi(m)`$ |

The counts concern universal tables. A phase taking only a subset of the possible inputs, a nonperiodic nonpolynomial representation or a joint algorithm for many modes is outside the lower bound.

## Lower bounds

Let $`E`$ shift a sequence forward one place. For a finite sum of distinct root-of-unity exponentials with polynomial coefficients, the minimal monic annihilator is the product over active roots of $`(X-\zeta)`$ raised to one plus the corresponding polynomial degree. Indeed $`E-\zeta`$ takes one finite difference on that root and preserves degree on every other root. Applying all the other factors isolates any given root.

The minimal polynomial is rational because the recurrence equations have integer data and a unique monic solution at minimal degree. A finite full-rank subset suffices to solve for the coefficients. Hence it is a product $`A=\prod_d\Phi_d^{e_d}`$ of cyclotomic polynomials, with integer coefficients. Its degree is the weighted count. In the periodic case all multiplicities are zero or one.

Reducing $`(A(E)F)(0)=0`$ modulo $`Q`$ gives $`A(g)=0\bmod Q`$. The only useful factors satisfy

```math
v_p(\Phi_d(g))=\begin{cases}
1 & d=mp^j,\quad j\ge0,\\
0 & \text{otherwise}.
\end{cases}
```

To see this, $`p\mid g^u-1`$ exactly for $`m\mid u`$. Primitivity modulo $`p^2`$ gives valuation one at $`u=m`$. Raising a unit congruent to one modulo $`p`$ to the $`p`$th power increases that valuation by one, and raising to an exponent prime to $`p`$ leaves it unchanged. Thus at $`u=mv`$ the valuation is $`1+v_p(v)`$. Factoring $`X^u-1`$ over its divisors gives the displayed formula by induction.

We need at least $`k`$ useful factors counted with multiplicity. For periodic lifts the cheapest distinct ones are $`m,mp,\ldots,mp^{k-1}`$ in order of degree. Their degrees sum to $`p^{k-1}\varphi(m)`$. With repeated factors the cheapest choice is $`\Phi_m^k`$, of degree $`k\varphi(m)`$.

## A bounded integer lift attaining the periodic minimum

For every distinct prime $`q\mid m`$ put $`s_q=N/q`$. The normalizer $`C=\prod_{q\mid m}(g^{s_q}-1)`$ is a unit modulo $`Q`$ because $`m\nmid s_q`$. Let $`T(n)`$ be the centered representative of $`C^{-1}g^n\bmod Q`$, extended periodically with period $`N`$. Take

```math
F=\prod_{q\mid m}(E^{s_q}-1)T.
```

Reduction shows $`F(n)\equiv g^n`$. Each difference kills precisely the frequencies with index divisible by $`q`$ on the length-$`N`$ grid. The surviving indices are coprime to $`m`$, exactly $`p^{k-1}\varphi(m)`$ possibilities. The lower bound forces every one to occur. The magnitude is bounded by $`2^{\omega(m)}\lfloor Q/2\rfloor`$ where $`\omega`$ counts distinct prime factors.

For $`k=1`$ this extends the [centered half-period method](https://github.com/panuhorsmalahti/ecdlp-lhalf-research-notes/blob/main/C10_FINITE_MOMENT_FOURIER_OPTION.md) to all distinct prime factors. In the source arithmetic use this signed table in place of the least nonnegative representative, enlarge the absolute sum bound by $`2^{\omega(m)}`$ and round the resulting signed integer before reducing. The Fourier loop can skip every index not coprime to $`m`$. This only changes the final character table. The other integer factors must be kept, and a mod-$`Q`$ variant must lift all factors consistently.

## Attaining the polynomial minimum

Put $`\eta=g^{p^{k-1}}\bmod Q`$ and $`u=g/\eta\bmod Q`$. Then $`\eta`$ has order $`m`$, $`u\equiv1\bmod p`$ and

```math
g^n=\eta^n\sum_{j=0}^{k-1}\binom nj(u-1)^j\pmod Q.
```

Apply the previous difference construction with period $`m`$ to $`\eta^n`$ modulo $`p^{k-j}`$ for each coefficient. Multiply the resulting integer table by $`p^j`$ times a representative of $`((u-1)/p)^j\bmod p^{k-j}`$. Each table has at most $`\varphi(m)`$ modes. Combining the tables gives the required integer-valued lift. The lower bound proves optimality. No division by a factorial in a residue ring is needed.

## Where the savings stop

**Periodic lifts.** Write $`W`$ for the target number of CRT bits in the [carry-preserving repair](CARRY_SMOOTHING.md), with one prime power per distinct prime. Even the optimal periodic counts total at least $`W^{2-o(1)}`$ when $`\sum_p k_p\log_2 p\ge W`$. Indeed $`\varphi(m)\ge m/(1+\log_2 m)`$ since the $`i`$th distinct prime divisor is at least $`i+1`$ and the factors in the reciprocal totient ratio telescope under this bound. If any $`p^{k_p}>W^3`$ its count alone suffices for large $`W`$. Otherwise at least $`W/(3\log_2 W)`$ distinct primes are needed. Summing their prime-case counts gives the bound. For $`W=Y^2`$ this retains the fourth power up to lower-order factors.

**Polynomial lifts.** Even on one prime the weighted count can drop dramatically. But substituting a quadratic exponent $`P(z)`$ introduces weights $`\binom{P(z)}j`$ of degree up to $`2j`$. The unrestricted quadratic Gaussian routine does not provide these moments at unit cost. For the direct schedule that separately materializes every unscaled binomial moment at each primitive frequency, even the one-point input $`P(z)=k`$ has moment magnitudes $`\binom kj`$. For $`k/3\le j\le k/2`$ these require $`\Omega(k)`$ integer bits in fixed-point representation. With one word or more for the small cases this schedule writes $`\Omega(\varphi(p-1)k^2)`$ bits. It is a cost for that explicit intermediate representation, **not** a precision lower bound on algorithms using normalized, batched or modular moments.

For that schedule the total also reaches $`W^{2-o(1)}`$. Unless some prime exceeds $`W^3`$ (already expensive), Cauchy-Schwarz gives

```math
W^2\le
\left(\sum_p k_p^2\varphi(p-1)\right)
\left(\sum_{p\le W^3}\frac{(\log_2 p)^2}{\varphi(p-1)}\right).
```

The second sum is $`O(\log^4 W)`$ by the elementary totient bound and comparison with the harmonic series. An improvement along this route would have to bypass explicit moment materialization, account for the logarithms of all bases modulo prime powers, and pay for converting the original phase to the required exponent. In particular a primitive root table of length $`N`$ would itself erase much of the gain.

## Reproduction

Run `python -B prime_power_modes.py` with SymPy. [Recorded results](prime_power_modes_output.txt) cover 21 prime powers. The script tests support by exact polynomial remainders modulo cyclotomic polynomials, verifies both lifts across two periods and at large exponents, and compares signed quadratic sums with a mixed term and a strict boundary. For $`31^2`$ the period is 930, the optimal periodic lift uses 248 modes and the weighted count is 16. These are representation sizes, not measured speedups.
