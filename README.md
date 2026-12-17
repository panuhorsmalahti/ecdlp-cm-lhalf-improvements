# A proposed CM matrix-gate improvement to Zhang's L[1/2] ECDLP bound

This repository contains a preliminary research proposal and deterministic verification code for a special-family modification of Kaiyi Zhang's December 2026 elliptic-curve discrete-logarithm preprint. The [rank-four reduction](RANK4_REDUCTION.md) is a proposed proof that depends on Zhang's component arguments. Both await independent review.

**Zhang's repository:** [github.com/kzoacn/math](https://github.com/kzoacn/math)  
**Preprint:** [Elliptic Curve Discrete Logarithms in L[1/2] Time](https://github.com/kzoacn/math/tree/main/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026)

## Related work and priority

Raullen Chai and Xinxin Fan [describe the same core CM idea](https://github.com/raullenchai/open-research/blob/main/secp256k1-lhalf/paper/secp256k1_lhalf_short_note.pdf). The [earliest version I found](https://github.com/raullenchai/open-research/blob/48bc2113690b76d8c83e9da44a8091b5ab44fcdf/secp256k1-lhalf/paper/secp256k1_lhalf_short_note.pdf) has a [Git commit timestamp](https://github.com/raullenchai/open-research/commit/48bc2113690b76d8c83e9da44a8091b5ab44fcdf) of **16 December 2026, 04:58:22 UTC**, earlier than [my first repository commit](https://github.com/panuhorsmalahti/ecdlp-cm-lhalf-improvements/commit/d0ed40e) at **15:54:59 UTC** that day. These timestamps document the repository history, not private discovery dates.

Both constructions express Frobenius minus identity using two CM coefficients of size O(√p), apply net covariance on the smooth curve and shorten the quotient chain to target the same √6 constant. **I make no priority claim for that improvement.** The contribution offered for review here is an explicit signed Ward telescope, a rank-four evaluation and regularization argument, and a detailed check of the downstream cost assumptions.

## Relevance to secp256k1

The curve secp256k1, defined by $`y^2=x^3+7`$, belongs to the ordinary $`j=0`$ family studied here. If the proposed reduction holds, it would lower the leading constant in the asymptotic ECDLP time bound for this family from $`\sqrt{12}`$ to $`\sqrt{6}`$.

**This does not establish a practical attack on secp256k1.** The asymptotic bound alone cannot tell us how much work it would take to recover a 256-bit private key.

## What the proposed improvement would mean compared with Pollard rho at 2^128

For a 256-bit elliptic-curve group, Pollard's rho method takes about $`\sqrt r \approx 2^{128}`$ group operations and very little memory. It remains the practical baseline.

Zhang's $`L[1/2]`$ bound is a different kind of statement: a worst-case Turing-machine bound whose bare leading term grows like $`\exp(c\sqrt{\log q \log\log q})`$. At 256 bits the bare leading exponents are approximately:

| Method | Bare leading exponent at 256 bits | Practical meaning |
|---|---:|---|
| Pollard rho | about $`2^{128}`$ group operations | Current generic classical baseline |
| Zhang, $`L[1/2,\sqrt{12}]`$ | about $`2^{151.5}`$ | Asymptotic bound; hidden $`D_*`$ overhead dominates at deployed sizes |
| Proposed Step 1, CM matrix gate $`L[1/2,\sqrt{6}]`$ | about $`2^{107}`$ if the proposed rank-4 bound is proved | Bare exponent would improve by a factor $`1/\sqrt2`$ in the exponent; hidden $`D_*`$ overhead still dominates |

The proposed Step-1 construction would lower the leading constant from $`\sqrt{12}\approx3.464`$ to $`\sqrt{6}\approx2.449`$, if the proposed reduction and upstream estimates hold. At 256 bits that would lower the **bare** leading exponent by about 44 bits (roughly $`2^{151.5}`$ to $`2^{107}`$). This is not a measured operation count and does not mean that a 256-bit key can be recovered. The hidden factor $`D_* = 2^{O(\sqrt n)}`$ is still enormous at 256 bits, so neither Zhang's original bound nor these proposed variants threaten deployed curves. The proposal is asymptotic and applies only to the special curve families below; generic curves remain at the $`\sqrt{12}`$ constant.

As key sizes grow much larger, every $`L[1/2]`$ bound eventually beats Pollard rho. The proposed Step 1 would shift that asymptotic curve downward for CM curves of discriminant $`-3`$ or $`-4`$ under those assumptions (and Step 2 would extend the conditional transfer to curves explicitly isogenous to them); it does not change the practical baseline at 256 bits.

## Proposed steps and dependencies

### Step 1 (proposed) - CM matrix-gate candidate for ordinary j=0 and j=1728 curves

For **ordinary prime-field curves** with complex multiplication by $`\mathbb{Z}[\zeta_3]`$ ($`j=0`$):

```math
E:y^2=x^3+b,\qquad p>3,\quad p\equiv1\pmod{3},\quad b\neq0,
```

and analogously for $`j=1728`$ curves $`E:y^2=x^3+ax`$, $`p\equiv1\pmod{4}`$, $`a\neq0`$, the proposal is to evaluate the elliptic-net gate on rank-4 paired columns

```math
(P,\phi(P),Q,\phi(Q))
```

using the Frobenius matrix annihilator

```math
T=\pi_p-1=(A-1)I+BJ,\qquad |A|,|B|=O(\sqrt{p}).
```

Expanding $`A-1`$ and $`B`$ in base $`Y`$ and telescoping through the generalized Ward identity is intended to reduce the number of quotient/interval factors from $`h_1\le d`$ to

```math
h_1\le \frac{d}{2}+O(1),
```

while preserving simultaneous scalar coverage, the $`n`$-bit entropy, digit dimension, and all $`Y`$-powers, frequencies, nodes, and live memory. Under the proposed rank-4 generalization of Zhang's clock bounds, this would give

```math
T\le D_*\left(Y^{10}+Y^6 n^{d/4}\right)
```

with the intended optimized parameters and proposed leading constant $`\sqrt{6}`$, instead of Zhang's published $`\sqrt{12}`$. The [conditional derivation](RANK4_REDUCTION.md) tracks the fixed-index recurrence, admissibility, coefficient sizes, numerical stages and tape costs. The scripts check selected algebraic identities on finite examples.

See [Section 5.1 of the note](NOTE.md#51-conditional-rank-four-reduction) for the scope of the argument.

### Step 2 (conditional on proposed Step 1) - transfer to isogenous curves

**Conditional improvement.** If the proposed Step-1 bound is proved, it would transfer through an explicit $`\mathbb{F}_p`$-rational isogeny

```math
f:E\longrightarrow E'
```

of degree $`\ell`$ with $`\gcd(\ell,r)=1`$, where $`E`$ is a Step-1 source curve and $`r`$ is the odd prime subgroup order.

- Because $`f`$ is injective on $`E[r]`$ and the dual $`\hat{f}:E'\to E`$ satisfies $`\hat{f}\circ f=[\ell]`$ on $`E`$ and $`f\circ\hat{f}=[\ell]`$ on $`E'`$ with $`\ell`$ invertible modulo $`r`$, discrete logarithms on $`E'`$ reduce to discrete logarithms on the source $`E`$.
- No new covariance formula or gate construction on $`E'`$ is required.
- Transport overhead is $`\mathrm{poly}(\ell,\log p,\log r)`$, absorbed in $`D_*`$ for fixed or small $`\ell`$; the proposed leading constant remains $`\sqrt{6}`$ and $`h_1\le d/2+O(1)`$ would be inherited unchanged.
- The transfer is **conditional on the proposed Step-1 theorem and its rank-four reduction**, on an explicit rational isogeny path of controlled degree, on source admissibility, and on $`\gcd(\ell,r)=1`$.

**Explicit checked examples** (exhaustive finite-field checks over the whole curve):

- $`j=0`$: $`E/\mathbb{F}_{43}:y^2=x^3+2`$ ($`\#E=52=4\cdot13`$) has an explicit degree $`2`$ rational isogeny to $`E':y^2=x^3+32x+1`$, with $`j'=35\notin\{0,8\}`$, dual/isomorphism composition equal to $`[2]`$ on all $`52`$ points, and discrete logs preserved on the order $`13`$ subgroup.
- $`j=1728`$: $`E/\mathbb{F}_{229}:y^2=x^3+7x`$ ($`\#E=234=2\cdot3^2\cdot13`$) has an explicit degree $`3`$ rational isogeny to $`E':y^2=x^3+11x+57`$, with $`j'=38\notin\{0,125\}`$, dual/isomorphism composition equal to $`[3]`$ on all $`234`$ points, and discrete logs preserved on the order $`13`$ subgroup.

Controls check wrong quadratic twists (no rational subgroup/isogeny), kernel collisions when $`\gcd(\ell,r)>1`$, and exact Vélu formulas for $`\ell=2,3,5,7`$.

**Correction recorded by the independent audit.** If $`r\mid\ell`$, then $`[\ell]=0`$ on $`r`$-torsion, so the dual composition cannot return the source logarithm. For prime $`\ell=r`$, the dual kernel on $`E'[r]`$ is the image line $`f(E[r])`$; this is narrower than saying all $`r`$-torsion collapses. Also, finding a general $`\mathbb{F}_p`$-rational kernel requires factoring the $`\ell`$-division polynomial (or an explicit kernel polynomial), not merely computing $`\gcd(x^p-x)`$; kernel data need not consist of individual $`\mathbb{F}_p`$ points.

The addendum containing the conditional transfer lemma, proof, explicit examples, and cost ledger is in [`NOTE.md`](NOTE.md) Section 7. Independent audit details are in [`ISOGENY_TRANSFER_AUDIT.md`](ISOGENY_TRANSFER_AUDIT.md).

### Further follow-ups

Further CM extensions are not part of the proposal's checked claims and are not included here.

## Important scope and caveats

- This is a **special-family proposal only**. Generic curves retain Zhang's $`\sqrt{12}`$ bound.
- The proposed improvement is **conditional on Zhang's preprint**, especially Theorem 1.2 and its elliptic-net/theta/lifting/windows/cost pipeline, which is unreviewed and primarily AI-generated. The rank-four reduction also requires independent review.
- The general fixed-CM extension with an odd-degree $`D_0>1`$ endomorphism remains conditional; the algebraically checked core is the degree-1 automorphism case $`j=0`$ and $`j=1728`$, plus the conditional Step-2 isogeny transfer from those sources.
- **No practical-attack claim follows.** Hidden $`D_*`$ constants remain prohibitive at deployed key sizes; this is at most an asymptotic $`L[1/2]`$ constant proposal.
- No Lean formalization of these variants is included.
- The proposed proof uses the paired-column locus and the fact that $`\pi_p-1`$ is etale at $`O`$ (differential $`-1`$); it does not assert naive simple-zero behavior for arbitrary off-locus deformations or inseparable index directions.
- The orientation of $`\pi_p=A+B\phi`$ must be fixed by $`A+B\beta\equiv0\pmod{p}`$, not by a single point-annihilation test.
- The search stage keeps Zhang's scalar index $`v=(x,0,-1,0)`$ on the rank-4 paired columns; no separate two-coordinate isolation theorem is needed.
- Step 2 requires an explicit $`\mathbb{F}_p`$-rational isogeny of degree coprime to the subgroup order; failure of rationality, kernel control, or admissibility stops the transfer.

See [`NOTE.md`](NOTE.md) for the proposed statements, derivations, corrections, assumptions, and limitations.

## Verification

All scripts use only the Python standard library and are deterministic (runtime lines vary).

```text
python verify_cm_matrix_gate.py     # cost arithmetic + corrected small-curve CM gate checks + mixed-sign regression
python audit_independent.py         # independent adversarial audit (55,302 assertions)
python redteam.py                   # independent rank>=2 net/support red-team
python verify_rank4_reduction.py    # Ward recursion and column changes
python verify_isogeny_transfer.py   # Step-2 explicit isogeny/dual/log/control checks
```

Saved outputs:

- `verify_output.txt` - `ALL TOY ASSERTIONS PASSED`; corrected $`F=4N`$ and full $`P_4`$, including $`C_5`$ regression checks; rank-2 Frobenius orientation corrected to $`\pi=-3-2\phi`$ at $`p=7,\beta=2`$; mixed-sign regression for eq. (3.8) on $`F_{229}`$ ($`0`$ with the explicit sign versus $`186`$ without it).
- `audit_output.txt` - `55,302` assertions passed, `0` failed; independent finite-field checks of CM algebra, orientation, covariance, gate support, Ward signs, costs, and parameter inequalities, with $`F_{229}`$ regressions $`C_5=2`$, $`C_{13}=0`$, $`C_{15}=202`$ after correcting the audit division-polynomial normalization.
- `redteam_output.txt` - `12,569` gate support vectors with `0` failures; `5,000` rank-4 vectors with `0` extra or missed zeros; `8,587` factor-identity checks with `0` failures.
- `isogeny_transfer_output.txt` - `3,593` assertions passed, `0` failed; explicit degree-2 and degree-3 isogenies, duals, kernel injection, subgroup logs, twists, shared-degree collision, and Vélu checks for degrees $`2,3,5,7`$.

## Review response and correction history

An external review of the earlier repository version found the research legitimate but premature to present as a verified breakthrough. It recommended fixing two confirmed errors and publishing the work as a research proposal, which is the framing used here. Its three issues and the responses are:

1. **Audit division-polynomial normalization (confirmed and fixed).** `audit_independent.py` still used the earlier $`F=N`$ normalization rather than $`F=Z^2=4N`$ and half-sized lower coefficients in $`P_4`$, while `verify_cm_matrix_gate.py` and `redteam.py` already used the corrected conventions. On the $`F_{229}`$ fixture the old audit gave $`C_5=13`$, $`C_{13}=214`$, $`C_{15}=108`$; the corrected values are $`C_5=2`$, $`C_{13}=0`$, $`C_{15}=202`$. The audit script now uses $`F=4N`$ and the full degree-6 $`P_4`$ and adds regression assertions for those values; its rerun reports `55,302` assertions passed and `0` failed.
2. **Missing explicit sign in eq. (3.8) (confirmed and fixed).** Equations (3.4), (3.5), and (3.8) now include sgn(<em>d</em><sub><em>h</em></sub>) for every step. The verification code already included the sign; a mixed-sign regression was added to `verify_cm_matrix_gate.py` on $`E/\mathbb{F}_{229}:y^2=x^3+7x`$ with columns $`(P,\phi(P),Q,\phi(Q))`$, $`T=(-3,15)`$, $`Y=5`$, steps $`-3I`$ then $`+15J`$, and $`v=e_1`$. The normalized right side of (3.8) is zero, and the gate is `0` with the explicit sign versus `186` without it.
3. **Rank-four reduction proposed for review.** The original fixed-index precomputation argument explicitly covered rank at most two. The [new argument](RANK4_REDUCTION.md) supplies a bounded parity choice and traces the remaining hypotheses through the cost model. Independent mathematical review remains pending.

Earlier draft corrections also remain recorded: the rank-2 $`p=7`$ example had used the conjugate/Verschiebung orientation rather than the Frobenius; the corrected script uses the true Frobenius $`\pi=-3-2\phi`$ selected by $`A+B\beta\equiv0\pmod{p}`$. The earlier toy division polynomials omitted the factor $`4`$ in $`F=Z^2=4(x^3+Ax+B)`$ and used half-sized lower coefficients in $`P_4`$; the corrected verification script uses the full formulas from Zhang's `nets.tex` and includes explicit $`C_5`$ regression checks.

## Files

- `NOTE.md` - preliminary technical proposal for Step 1 plus the conditional Step-2 addendum, derivation, assumptions, review response, and caveats.
- [RANK4_REDUCTION.md](RANK4_REDUCTION.md) gives the proposed conditional reduction. Run `python verify_rank4_reduction.py` for its finite checks.
- `verify_cm_matrix_gate.py` - corrected Step-1 finite-field and cost-arithmetic verification script, including the mixed-sign regression.
- `audit_independent.py` - independent adversarial finite-field audit script for Step 1.
- `redteam.py` - independent red-team script for Step 1.
- `verify_isogeny_transfer.py` - Step-2 explicit isogeny-transfer verification script.
- `ISOGENY_TRANSFER_AUDIT.md` - independent audit of the Step-2 conditional transfer.
- `verify_output.txt`, `audit_output.txt`, `redteam_output.txt`, `isogeny_transfer_output.txt` - saved outputs.
- `LICENSE` - MIT license.

## Further research

These experiments explore possible improvements beyond the proposed bound. None establishes a smaller leading constant.

- [Subgroup-sensitive gates](SUBGROUP_CLOCK.md) examines a shorter annihilator and a two-level obstruction.
- [Rotating shells](ROTATING_SHELLS.md) and [compressed shells](COMPRESSED_SHELLS.md) study the tradeoff between digit dimension and the number of weights.
- [Smooth digit weights](CARRY_SMOOTHING.md) explains why near-uniform residue counts can give incorrect sums after changing characteristic.
- [Prime-power reconstruction](PRIME_POWER_MODES.md) gives optimal mode counts for two Fourier representations and analyzes the cost of explicit moments.
- [Modular Tate blocks](TATE_BLOCKS.md) evaluates a fixed quotient directly over prime powers, including singular geometric denominators.
- [All cyclic Tate angles](TATE_ANGLES.md) computes a full table by convolution and combines several variable angles on a scalar sphere.
- [Split Tate powers](SPLIT_TATE.md) reconstructs two variable-angle factors through separate power lifts, auxiliary primes and interpolation on small spheres.
- [Scalar sphere batching](LAURENT_SPHERE.md) sums dense quotient products using Laurent coefficients or low-order moments of the angles.
- [Moment updates and rank](MOMENT_RANK.md) reduces the transition count and proves a limit on separating two scalar blocks under explicit assumptions.
- [Joint quadratic sums](JOINT_QUADRATIC.md) and [aligned cone comparisons](ALIGNED_CONES.md) give exact local evaluators and identify their remaining costs.
- [Shared scalar digits](SHARED_SCALAR.md), [Tate recurrences](TATE_RECURRENCE.md) and [changing the interpolation path](JET_PATH.md) examine when mixed terms can be compressed.

## Provenance and status

This preliminary proposal and repository were prepared in an AI-assisted research workflow and include finite-field checks, deterministic scripts, and separate independent audits of the checked subclaims. They have not been peer-reviewed, the full rank-4 asymptotic theorem is not proved here, and nothing has been formally verified in Lean. Comments, corrections, and independent checks are welcome.
