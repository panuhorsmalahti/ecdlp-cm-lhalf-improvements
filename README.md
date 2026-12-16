# A CM matrix-gate improvement to Zhang's \(L[1/2]\) ECDLP bound

This repository contains a research note and deterministic verification code for a special-family modification of Kaiyi Zhang's December 2026 elliptic-curve discrete-logarithm preprint.

## Main result

For **ordinary prime-field curves** with complex multiplication by \(\mathbb Z[\zeta_3]\) (\(j=0\)):
\[
E:y^2=x^3+b,\qquad p>3,\quad p\equiv1\pmod3,\quad b\ne0,
\]
and analogously for \(j=1728\) curves \(E:y^2=x^3+ax\), \(p\equiv1\pmod4\), \(a\ne0\), the elliptic-net gate can be evaluated on paired columns
\[
(P,\phi(P),Q,\phi(Q))
\]
using the Frobenius matrix annihilator
\[
T=\pi_p-1=(A-1)I+BJ,\qquad |A|,|B|=O(\sqrt p).
\]
Expanding \(A-1\) and \(B\) in base \(Y\) and telescoping through the generalized Ward identity reduces the number of quotient/interval factors from \(h_1\le d\) to
\[
h_1\le \frac d2+O(1),
\]
while preserving simultaneous scalar coverage, the \(n\)-bit entropy, digit dimension, and all \(Y\)-powers, frequencies, nodes, and live memory. The resulting bound is
\[
T\le D_*\bigl(Y^{10}+Y^6 n^{d/4}\bigr),
\]
optimized at \(d\sim\sqrt{24n/\log_2 n}\), giving leading constant
\[
\sqrt{6}
\]
instead of Zhang's published \(\sqrt{12}\), within the same \(L[1/2]\) class.

For ordinary \(j=0\) curves (including secp256k1 as a curve-family promise), and \(j=1728\) curves, under the odd-block and admissibility hypotheses in `NOTE.md`, this gives
\[
T\le L_q[1/2,\sqrt{6}].
\]

## Important scope and caveats

* This is a **special-family** improvement only. Generic curves retain Zhang's \(\sqrt{12}\) bound.
* It is **conditional on Zhang's preprint**, especially Theorem 1.2 and its elliptic-net/theta/lifting/windows/cost pipeline. That work is unreviewed and primarily AI-generated.
* The general fixed-CM extension with an odd-degree \(D_0>1\) endomorphism remains conditional; the verified core is the degree-1 automorphism case \(j=0\) and \(j=1728\).
* **No practical attack and no \(O(n^{1/3})\) result follow.** Hidden \(D_*\) constants remain prohibitive at deployed key sizes.
* No Lean formalization of this variant is included.
* The proof uses the paired-column locus and the fact that \(\pi_p-1\) is étale at \(O\) (differential \(-1\)); it does not assert naive simple-zero behavior for arbitrary off-locus deformations or inseparable index directions.
* The orientation of \(\pi_p=A+B\phi\) must be fixed by \(A+B\beta\equiv0\pmod p\), not by a single point-annihilation test.
* The search stage keeps Zhang's scalar index \(v=(x,0,-1,0)\) on the rank-4 paired columns; no separate two-coordinate isolation theorem is needed.

See `NOTE.md` for the full statement, derivations, corrections, and limitations.

## Verification

All scripts use only the Python standard library and are deterministic.

```text
python verify_cm_matrix_gate.py     # cost arithmetic + corrected small-curve CM gate checks
python audit_independent.py         # independent adversarial audit (55,292 assertions)
python redteam.py                   # independent rank>=2 net/support red-team
```

Saved outputs are included:

* `verify_output.txt` — `ALL TOY ASSERTIONS PASSED`; corrected \(F=4N\) and full \(P_4\), including a \(C_5\) regression check; rank-2 Frobenius orientation corrected to \(\pi=-3-2\phi\) at \(p=7,\beta=2\).
* `audit_output.txt` — `55,292` assertions passed, `0` failed; independent checks of CM algebra, orientation, covariance, gate support, Ward signs, costs, and parameter inequalities.
* `redteam_output.txt` — `12,569` gate support vectors with `0` failures; `5,000` rank-4 vectors with `0` extra or missed zeros; `8,587` factor-identity checks with `0` failures.

Two earlier draft errors were caught and fixed in this repository:

1. The rank-2 `p=7` example had used the conjugate/Verschiebung orientation rather than the Frobenius; the corrected script uses the true Frobenius \(\pi=-3-2\phi\) selected by \(A+B\beta\equiv0\pmod p\).
2. The earlier toy division polynomials omitted the factor \(4\) in \(F=Z^2=4(x^3+Ax+B)\) and used half-sized lower coefficients in \(P_4\); the corrected script uses the full formulas from Zhang's `nets.tex` and includes explicit \(C_5\) regression checks.

Neither issue affected the core theorem; both are now corrected and covered by the checked outputs.

## Files

* `NOTE.md` — technical note with theorem, proof structure, cost analysis, scope, and caveats.
* `verify_cm_matrix_gate.py` — corrected main verification script.
* `audit_independent.py` — independent adversarial audit script.
* `redteam.py` — independent red-team script.
* `verify_output.txt`, `audit_output.txt`, `redteam_output.txt` — saved outputs.
* `LICENSE` — MIT license.

## Provenance and status

This note and repository were prepared in an AI-assisted research workflow and have been checked by separate independent subagent audits and deterministic scripts. They have not been peer-reviewed or formally verified in Lean. Comments, corrections, and independent checks are welcome.
