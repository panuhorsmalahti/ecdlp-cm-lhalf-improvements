# Verified CM improvements to Zhang's L[1/2] ECDLP bound

This repository contains a research note and deterministic verification code for special-family modifications of Kaiyi Zhang's December 2026 elliptic-curve discrete-logarithm preprint.

**Zhang's repository:** [github.com/kzoacn/math](https://github.com/kzoacn/math)  
**Preprint:** [Elliptic Curve Discrete Logarithms in L[1/2] Time](https://github.com/kzoacn/math/tree/main/preprints/Elliptic-Curve-Discrete-Logarithms-in-L-half-Time-December-16-2026)

## What these improvements mean compared with Pollard rho at 2^128

For a 256-bit elliptic-curve group, Pollard's rho method takes about $\sqrt r \approx 2^{128}$ group operations and very little memory. It remains the practical baseline.

Zhang's $L[1/2]$ bound is a different kind of statement: a worst-case Turing-machine bound whose bare leading term grows like $\exp(c\sqrt{\log q \log\log q})$. At 256 bits the bare leading exponents are approximately:

| Method | Bare leading exponent at 256 bits | Practical meaning |
|---|---:|---|
| Pollard rho | about $2^{128}$ group operations | Current generic classical baseline |
| Zhang, $L[1/2,\sqrt{12}]$ | about $2^{151.5}$ | Asymptotic bound; hidden $D_*$ overhead dominates at deployed sizes |
| Step 1, CM matrix gate $L[1/2,\sqrt{6}]$ | about $2^{107}$ | Bare exponent improves by a factor $1/\sqrt2$ in the exponent; hidden $D_*$ overhead still dominates |

The Step-1 improvement lowers the leading constant from $\sqrt{12}\approx3.464$ to $\sqrt{6}\approx2.449$, which at 256 bits lowers the **bare** leading exponent by about 44 bits (roughly $2^{151.5}$ to $2^{107}$). This is not a measured operation count and does not mean that a 256-bit key can be recovered. The hidden factor $D_* = 2^{O(\sqrt n)}$ is still enormous at 256 bits, so neither Zhang's original bound nor these variants threaten deployed curves. The improvement is asymptotic and applies only to the special curve families below; generic curves remain at the $\sqrt{12}$ constant.

As key sizes grow much larger, every $L[1/2]$ bound eventually beats Pollard rho. Step 1 shifts that asymptotic curve downward for CM curves of discriminant $-3$ or $-4$ (and Step 2 extends it to curves explicitly isogenous to them); it does not change the practical baseline at 256 bits.

## Verified steps

### Step 1 - CM matrix-gate bound for ordinary j=0 and j=1728 curves

For **ordinary prime-field curves** with complex multiplication by $\mathbb{Z}[\zeta_3]$ ($j=0$):

$$
E:y^2=x^3+b,\qquad p>3,\quad p\equiv1\pmod{3},\quad b\neq0,
$$

and analogously for $j=1728$ curves $E:y^2=x^3+ax$, $p\equiv1\pmod{4}$, $a\neq0$, the elliptic-net gate can be evaluated on rank-4 paired columns

$$
(P,\phi(P),Q,\phi(Q))
$$

using the Frobenius matrix annihilator

$$
T=\pi_p-1=(A-1)I+BJ,\qquad |A|,|B|=O(\sqrt{p}).
$$

Expanding $A-1$ and $B$ in base $Y$ and telescoping through the generalized Ward identity reduces the number of quotient/interval factors from $h_1\le d$ to

$$
h_1\le \frac{d}{2}+O(1),
$$

while preserving simultaneous scalar coverage, the $n$-bit entropy, digit dimension, and all $Y$-powers, frequencies, nodes, and live memory. The resulting bound is

$$
T\le D_*\left(Y^{10}+Y^6 n^{d/4}\right),
$$

optimized at $d\sim\sqrt{24n/\log_2 n}$, giving leading constant

$$
\sqrt{6}
$$

instead of Zhang's published $\sqrt{12}$, within the same $L[1/2]$ class.

For ordinary $j=0$ curves (including secp256k1 as a curve-family promise) and $j=1728$ curves, under the odd-block and admissibility hypotheses in [`NOTE.md`](NOTE.md), this gives

$$
T\le L_q[1/2,\sqrt{6}].
$$

The full proof structure, hypotheses, and corrections are in [`NOTE.md`](NOTE.md).

### Step 2 - Conditional transfer to isogenous curves

**Improvement.** The verified $\sqrt{6}$ bound transfers through an explicit $\mathbb{F}_p$-rational isogeny

$$
f:E\longrightarrow E'
$$

of degree $\ell$ with $\gcd(\ell,r)=1$, where $E$ is a Step-1 source curve and $r$ is the odd prime subgroup order.

- Because $f$ is injective on $E[r]$ and the dual $\hat{f}:E'\to E$ satisfies $\hat{f}\circ f=[\ell]$ on $E$ and $f\circ\hat{f}=[\ell]$ on $E'$ with $\ell$ invertible modulo $r$, discrete logarithms on $E'$ reduce to discrete logarithms on the verified source $E$.
- No new covariance formula or gate construction on $E'$ is required.
- Transport overhead is $\mathrm{poly}(\ell,\log p,\log r)$, absorbed in $D_*$ for fixed or small $\ell$; the leading constant remains $\sqrt{6}$ and $h_1\le d/2+O(1)$ is inherited unchanged.
- The transfer is **conditional on the Step-1 theorem and its hypotheses**, on an explicit rational isogeny path of controlled degree, on source admissibility, and on $\gcd(\ell,r)=1$.

**Explicit verified examples** (exhaustive over the whole curve):

- $j=0$: $E/\mathbb{F}_{43}:y^2=x^3+2$ ($\#E=52=4\cdot13$) has an explicit degree $2$ rational isogeny to $E':y^2=x^3+32x+1$, with $j'=35\notin\{0,8\}$, dual/isomorphism composition equal to $[2]$ on all $52$ points, and discrete logs preserved on the order $13$ subgroup.
- $j=1728$: $E/\mathbb{F}_{229}:y^2=x^3+7x$ ($\#E=234=2\cdot3^2\cdot13$) has an explicit degree $3$ rational isogeny to $E':y^2=x^3+11x+57$, with $j'=38\notin\{0,125\}$, dual/isomorphism composition equal to $[3]$ on all $234$ points, and discrete logs preserved on the order $13$ subgroup.

Controls verify wrong quadratic twists (no rational subgroup/isogeny), kernel collisions when $\gcd(\ell,r)>1$, and exact Velu formulas for $\ell=2,3,5,7$.

**Correction recorded by the independent audit.** If $r\mid\ell$, then $[\ell]=0$ on $r$-torsion, so the dual composition cannot return the source logarithm. For prime $\ell=r$, the dual kernel on $E'[r]$ is the image line $f(E[r])$; this is narrower than saying all $r$-torsion collapses. Also, finding a general $\mathbb{F}_p$-rational kernel requires factoring the $\ell$-division polynomial (or an explicit kernel polynomial), not merely computing $\gcd(x^p-x)$; kernel data need not consist of individual $\mathbb{F}_p$ points.

The addendum containing the lemma, proof, explicit examples, and cost ledger is in [`NOTE.md`](NOTE.md) Section 7. Independent audit details are in [`ISOGENY_TRANSFER_AUDIT.md`](ISOGENY_TRANSFER_AUDIT.md).

### Pending follow-ups (not yet part of the verified repository claims)

Further CM extensions are under independent audit and will be added here after they pass. At present the verified claims in this repository are Step 1 and Step 2 only.

## Important scope and caveats

- This is a **special-family** improvement only. Generic curves retain Zhang's $\sqrt{12}$ bound.
- Both steps are **conditional on Zhang's preprint**, especially Theorem 1.2 and its elliptic-net/theta/lifting/windows/cost pipeline. That work is unreviewed and primarily AI-generated.
- The general fixed-CM extension with an odd-degree $D_0>1$ endomorphism remains conditional; the verified core is the degree-1 automorphism case $j=0$ and $j=1728$, plus the Step-2 isogeny transfer from those sources.
- **No practical-attack claim follows.** Hidden $D_*$ constants remain prohibitive at deployed key sizes; this is an asymptotic $L[1/2]$ constant improvement only.
- No Lean formalization of these variants is included.
- The proof uses the paired-column locus and the fact that $\pi_p-1$ is etale at $O$ (differential $-1$); it does not assert naive simple-zero behavior for arbitrary off-locus deformations or inseparable index directions.
- The orientation of $\pi_p=A+B\phi$ must be fixed by $A+B\beta\equiv0\pmod{p}$, not by a single point-annihilation test.
- The search stage keeps Zhang's scalar index $v=(x,0,-1,0)$ on the rank-4 paired columns; no separate two-coordinate isolation theorem is needed.
- Step 2 requires an explicit $\mathbb{F}_p$-rational isogeny of degree coprime to the subgroup order; failure of rationality, kernel control, or admissibility stops the transfer.

See [`NOTE.md`](NOTE.md) for the full statements, derivations, corrections, and limitations.

## Verification

All scripts use only the Python standard library and are deterministic.

```text
python verify_cm_matrix_gate.py     # cost arithmetic + corrected small-curve CM gate checks
python audit_independent.py         # independent adversarial audit (55,292 assertions)
python redteam.py                   # independent rank>=2 net/support red-team
python verify_isogeny_transfer.py   # Step-2 explicit isogeny/dual/log/control checks
```

Saved outputs:

- `verify_output.txt` - `ALL TOY ASSERTIONS PASSED`; corrected $F=4N$ and full $P_4$, including a $C_5$ regression check; rank-2 Frobenius orientation corrected to $\pi=-3-2\phi$ at $p=7,\beta=2$.
- `audit_output.txt` - `55,292` assertions passed, `0` failed; independent checks of CM algebra, orientation, covariance, gate support, Ward signs, costs, and parameter inequalities.
- `redteam_output.txt` - `12,569` gate support vectors with `0` failures; `5,000` rank-4 vectors with `0` extra or missed zeros; `8,587` factor-identity checks with `0` failures.
- `isogeny_transfer_output.txt` - `3,593` assertions passed, `0` failed; explicit degree-2 and degree-3 isogenies, duals, kernel injection, subgroup logs, twists, shared-degree collision, and Velu checks for degrees $2,3,5,7$.

Two earlier draft errors were caught and fixed in Step 1:

1. The rank-2 $p=7$ example had used the conjugate/Verschiebung orientation rather than the Frobenius; the corrected script uses the true Frobenius $\pi=-3-2\phi$ selected by $A+B\beta\equiv0\pmod{p}$.
2. The earlier toy division polynomials omitted the factor $4$ in $F=Z^2=4(x^3+Ax+B)$ and used half-sized lower coefficients in $P_4$; the corrected script uses the full formulas from Zhang's `nets.tex` and includes explicit $C_5$ regression checks.

Neither issue affected the core theorem; both are corrected and covered by the checked outputs.

## Files

- `NOTE.md` - technical note for Step 1 plus the Step-2 addendum, proof structure, cost analysis, scope, and caveats.
- `verify_cm_matrix_gate.py` - corrected Step-1 verification script.
- `audit_independent.py` - independent adversarial audit script for Step 1.
- `redteam.py` - independent red-team script for Step 1.
- `verify_isogeny_transfer.py` - Step-2 isogeny-transfer verification script.
- `ISOGENY_TRANSFER_AUDIT.md` - independent audit of the Step-2 transfer.
- `verify_output.txt`, `audit_output.txt`, `redteam_output.txt`, `isogeny_transfer_output.txt` - saved outputs.
- `LICENSE` - MIT license.

## Provenance and status

This note and repository were prepared in an AI-assisted research workflow and have been checked by separate independent subagent audits and deterministic scripts. They have not been peer-reviewed or formally verified in Lean. Comments, corrections, and independent checks are welcome.
