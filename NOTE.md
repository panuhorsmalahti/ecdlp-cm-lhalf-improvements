# A proposed CM matrix-gate improvement to Zhang's L[1/2] ECDLP bound

**Author:** Panu Horsmalahti  
**Date:** 16 December 2026  
**Status:** Preliminary research proposal. Finite-field algebra and small-instance checks are included, but the full rank-4 generalization of Zhang's proof and cost bounds remains an open proof obligation (Section 5.1); not peer-reviewed.

## Abstract

Zhang's December 2026 preprint gives a deterministic classical elliptic-curve discrete-logarithm algorithm with worst-case time $`L_q[1/2,\sqrt{12}]`$ in the stated cost model. We propose a modified gate for ordinary prime-field curves with complex multiplication by $`\mathbb Z[\zeta_3]`$ ($`j=0`$) or $`\mathbb Z[i]`$ ($`j=1728`$). Pairing the columns $`(P,\phi(P),Q,\phi(Q))`$ and replacing the scalar annihilator by the Frobenius matrix

```math
T=\pi_p-1=(A-1)I+BJ,\qquad |A|,|B|=O(\sqrt p),
```

reduces the number of quotient/interval factors from $`d`$ to $`d/2+O(1)`$ while preserving scalar coverage, digit dimension, all $`Y`$-powers, frequencies, node counts, and memory.
Under the rank-4 generalization of Zhang's bounds, this would yield

```math
T\le D_*\bigl(Y^{10}+Y^6 n^{d/4}\bigr),
```

optimized at $`d\sim\sqrt{24n/\log_2 n}`$ with leading constant

```math
\min_{\alpha>0}\max\!\left\{\frac{10}{\alpha},\,\frac{6}{\alpha}+\frac{\alpha}{4}\right\}
=\sqrt{6}
```

instead of $`\sqrt{12}`$.

This is a **proposed** candidate improvement: the finite algebra and small-field checks below support the construction, but the complete asymptotic proof still requires establishing the rank-4 generalizations listed in Section 5.1. It applies **only** to the stated ordinary $`j=0`$ / $`j=1728`$ curve families under the odd-block and admissibility hypotheses below, and is conditional on Zhang's Theorem 1.2 framework. It does not improve generic-curve ECDLP, does not give a practical attack, does not give $`O(n^{1/3})`$, and has not been formalized in Lean.

---

## 1. Zhang's baseline and where the constant comes from

We follow Zhang's notation:

```math
n=3+\lceil\log_2 q\rceil,\qquad X_n=\sqrt{n\log_2 n},
```

```math
a=\lceil\sqrt n\rceil,\quad
d=\left\lceil\sqrt{\frac{12n}{\lceil\log_2 n\rceil}}\right\rceil,\quad
g=\lceil a/d\rceil,\quad
A_{\rm rad}=2^{\lceil n/(2a)\rceil},\quad
B=A_{\rm rad}^2+1,\quad
Y=B^g.
```

The parameters satisfy $`B`$ odd, $`B^a>2^n`$, $`Y^d\ge B^a`$, and $`gd\le a+d`$. The published clock bound is

```math
T\le D_*\bigl(Y^{10}+Y^6 n^{d/2}\bigr),\qquad D_*=2^{O(\sqrt n)}.
\tag{1.1}
```

For $`d\sim\alpha\sqrt{n/\log_2 n}`$ one has $`\log_2Y/X_n\to1/\alpha`$, and (1.1) gives the normalized bound

```math
\max\!\left\{\frac{10}{\alpha},\,\frac{6}{\alpha}+\frac{\alpha}{2}\right\},
```

minimized at $`\alpha=\sqrt{12}`$ with value $`\sqrt{12}`$. The outer $`Y^{10}`$ term is strictly inactive at the optimum.

The only origin of the $`n^{d/2}`$ term is the number $`h_1\le d`$ of scalar quotient factors $`C_{b,w}`$ (equivalently interval conditions) in each separated chain term. If a variant preserves all $`Y`$-powers and other parameters but achieves $`h_1\le d/2+O(1)`$, the local interval cost becomes $`n^{d/4}`$, giving

```math
\min_{\alpha>0}\max\!\left\{\frac{10}{\alpha},\,\frac{6}{\alpha}+\frac{\alpha}{4}\right\}
=\sqrt{6}
\quad\text{at}\quad
\alpha=\sqrt{24}.
\tag{1.2}
```

### 1.1 Why naive GLV scalar splitting is not enough

Writing a scalar $`x=u+v\lambda`$ with GLV does not change the $`n`$-bit entropy: two half-size coordinates still contain $`n`$ bits total, require total digit dimension $`a`$, and require a scalar annihilator divisible by the full prime subgroup order $`r`$. Halving the base $`Y`$ chain while keeping $`Y`$ fixed generally loses coverage (asymptotically, for $`d\asymp\alpha\sqrt{n/\log_2n}`$, one has $`Y^{d/2}<2^n`$); restoring coverage doubles $`\log_2Y`$ and returns to $`\sqrt{12}`$. The matrix construction below replaces the scalar annihilator by a non-scalar endomorphism matrix whose coefficients have height $`2^{n/2}`$ while still annihilating every rational column.

---

## 2. CM algebra for j=0 and j=1728

### 2.1 j=0

Let $`p>3`$ be prime with $`p\equiv1\pmod3`$, and let

```math
E:\ y^2=x^3+b,\qquad b\in\mathbb F_p^\times,
```

be an ordinary curve (the supersingular case $`p\equiv2\pmod3`$ is excluded). Then

```math
\operatorname{End}_{\mathbb F_p}(E)=\mathbb Z[\phi],
\qquad
\phi(x,y)=(\beta x,y),
\qquad
\beta^2+\beta+1=0\ \text{in }\mathbb F_p.
```

On index pairs write

```math
J(u,v)=(-v,u-v),\qquad J^2+J+I=0,
```

representing multiplication by $`\phi`$ on the coefficient pair of $`(P,\phi(P))`$.

The $`p`$-power Frobenius satisfies

```math
\pi_p=A+B\phi,\qquad
A^2-AB+B^2=p,\qquad
2A-B=p+1-\#E(\mathbb F_p),
\tag{2.1}
```

with $`|A|,|B|=O(\sqrt p)`$. The orientation is fixed deterministically by the differential condition

```math
A+B\beta\equiv0\pmod p,
\tag{2.2}
```

not by a single point-annihilation test, which can fail to distinguish conjugates when the tested point has order dividing $`p-1`$. Once oriented, $`T=(\pi_p-1)`$ acts on paired columns as the integer matrix

```math
T=(A-1)I+BJ,
\tag{2.3}
```

and its differential is

```math
(A-1)+B\beta=-1.
\tag{2.4}
```

Therefore $`\pi_p-1`$ is separable and etale at $`O`$, of degree $`\#E(\mathbb F_p)`$, and annihilates every $`\mathbb F_p`$-rational point.

### 2.2 j=1728

For $`p>3`$, $`p\equiv1\pmod4`$, and $`E:y^2=x^3+ax`$, $`a\ne0`$, the same construction uses the order-4 automorphism

```math
\phi(x,y)=(-x,iy),\qquad i^2=-1,
```

which preserves $`y^2=x^3+ax`$ and satisfies $`\phi^*\omega=i\,\omega`$ for $`\omega=dx/(2y)`$. Here $`\operatorname{End}_{\mathbb F_p}(E)=\mathbb Z[i]`$, $`J(u,v)=(-v,u)`$, and orientation $`A+Bi\equiv0\pmod p`$. In the notation of Section 3, $`\beta=i`$ in this case. All arguments below are identical.

### 2.3 Order and search indices

For the order stage use paired columns $`(P,\phi(P))`$ and the scalar index

```math
v_i=(i,0).
```

For the search stage use paired columns

```math
R=(P,\phi(P),Q,\phi(Q))
```

and the scalar Zhang search index

```math
v_x=(x,0,-1,0),
\qquad R_{v_x}=[x]P-Q.
\tag{2.5}
```

The index remains a single scalar $`x`$; only the column rank increases from 2 to 4. Thus the original scalar base $`B`$ digit sphere, unique balanced representation, centres, entropy $`n`$ bits, dimension $`k_0\le a`$, and norms $`J\le J^*`$ are retained without needing a separate two-coordinate isolation theorem.

For every $`v`$,

```math
R_{Tv}=(\pi_p-1)(R_v).
\tag{2.6}
```

In particular $`R_{Tv}=O`$ whenever $`R_v`$ is $`\mathbb F_p`$-rational.

---

## 3. The generalized matrix Ward gate

For a net $`W_v`$ on $`s`$ columns $`R_1,\ldots,R_s`$, define

```math
A_j(v)=2v_j^2-v_j\sum_i v_i,\qquad
B_{ij}(v)=v_iv_j,\qquad
D_v=\sum_j A_j(v)+\sum_{i<j}B_{ij}(v).
```

Zhang's change-of-variables formula and the Ward identity extend to any finite sequence of integer matrices

```math
T_0=0,\ T_1,\ldots,T_t=T,\qquad \Delta_h=T_{h+1}-T_h\in\{d_hI,\ d_hJ\},
\tag{3.1}
```

where the $`d_h`$ are nonzero odd integers prime to $`p`$ (we include $`p\nmid Y`$, hence $`p\nmid d_h`$, among the standing hypotheses; exceptional $`p\mid Y`$ inputs use Zhang's $`p`$-primary treatment or an alternative prime-to $`p`$ radix), and the endpoint $`T=(A-1)I+BJ`$ is obtained by expanding $`A-1`$ and $`B`$ in base $`Y`$, splitting each nonzero even digit $`c`$ into $`(c-1)+1`$, and concatenating pure $`I`$ and pure $`J`$ increments. Digits may be negative; the telescope below works for an arbitrary finite ordering of increments.

Let $`e=e_1`$ and

```math
p_h=W_{T_hv+e}^2,\qquad q_h=W_{T_hv+2e}W_{T_hv}.
```

The Ward identity gives

```math
q_{h+1}p_h-q_hp_{h+1}
 =W_{\Delta_hv}\,W_{(T_{h+1}+T_h)v+2e}.
\tag{3.2}
```

Multiplying by the remaining $`p_j`$ and summing over $`h`$ telescopes:

```math
\sum_{h=0}^{t-1} W_{\Delta_hv}W_{(T_{h+1}+T_h)v+2e}
 \prod_{\substack{0\le j\le t\\ j\ne h,h+1}}p_j
 =W_{T_t v+2e}W_{T_t v}\prod_{j=1}^{t-1}p_j.
\tag{3.3}
```

### 3.1 Pure steps and quotient factorization

For a scalar step $`\Delta_h=d_hI`$,

```math
W_{\Delta_hv}=W_{d_hv}=\operatorname{sgn}(d_h)\,W_v\,C_{|d_h|,v}
\tag{3.4}
```

where $`\operatorname{sgn}(d_h)=+1`$ for $`d_h>0`$ and $`-1`$ for $`d_h<0`$. The explicit sign is required for negative increments; equation (3.8) includes it, and `verify_cm_matrix_gate.py` checks a mixed-sign chain both with and without the sign. For a $`J`$-step,

```math
W_{d_hJv}=M_J(d_hv)\,W_{d_hv}
       =\operatorname{sgn}(d_h)\,M_J(d_hv)\,W_v\,C_{|d_h|,v},
\tag{3.5}
```

where

```math
W_{Jw}=M_J(w)W_w
\tag{3.6}
```

follows from the degree-1 automorphism $`\phi`$ and net covariance: $`M_J(w)`$ is a product of fixed nonzero field bases raised to integer quadratic exponents in $`w`$. For rank 4, these are the finite set of fixed $`W`$-values at the small indices supplied by the $`J`$-matrix columns and pairwise sums; for rank 2 the factor is an explicit sign times $`\beta^{1-D_w}`$.

If $`d_h=a_hY^j`$ with $`0<|a_h|<Y`$ odd, Zhang's composition identity gives

```math
C_{|d_h|,v}
 =C_{|a_h|,Y^j v}\prod_{\ell=0}^{j-1} C_{Y,Y^\ell v},
\tag{3.7}
```

which contains at most $`j+1`$ scalar quotient factors $`C_{b,w}`$ with $`b\le Y`$.

Dividing (3.3) by $`W_v`$ in the universal function field yields the regularized gate

```math
\Omega_{\rm CM}(v)
 =\sum_{h=0}^{t-1}\operatorname{sgn}(d_h)\Gamma_h(v)\,
  C_{|d_h|,v}\,
  W_{(T_{h+1}+T_h)v+2e}
  \prod_{\substack{0\le j\le t\\ j\ne h,h+1}}p_j
 =\frac{W_{Tv}}{W_v}\,W_{Tv+2e}\prod_{j=1}^{t-1}p_j,
\tag{3.8}
```

where $`\Gamma_h(v)=1`$ for scalar steps and $`M_J(d_hv)`$ for $`J`$-steps. The factor $`\operatorname{sgn}(d_h)`$ is required for negative increments. Every term on the left has the normal form required by Zhang (4.6): ordinary net factors, scalar quotients $`C_{b,w}`$ with $`b\le Y`$, and external fixed-base quadratic monomials.

### 3.2 Support and admissibility

The following support argument is conditional on the rank-4 admissibility and regularization obligations stated in Section 5.1. Assume the standard Zhang odd-block and admissibility hypotheses: the $`2`$- and $`p`$-primary components have been removed; $`P,Q`$ lie in the remaining odd block; $`P`$ has large odd order with $`2P\ne O`$ (for example prime order $`r`$); the columns $`P,\phi(P),Q,\phi(Q)`$ have distinct admissible $`x`$-coordinates and nonzero ordinates, and the finitely many fixed small-index net bases occurring in (3.5) are nonzero.

Under these hypotheses:

* Since $`T=\pi_p-1`$ annihilates every $`\mathbb F_p`$-rational column, $`R_{Tv}=O`$ for every rational column tuple, so $`W_{Tv}=0`$ identically in the rational specialization. If $`R_v\ne O`$, admissibility gives $`W_v\ne0`$; hence $`W_{Tv}/W_v=0`$ and the right side of (3.8) is zero, so $`\Omega_{\rm CM}(v)=0`$.
* If $`R_v=O`$, then $`W_v=0`$ as well, and the value of $`W_{Tv}/W_v`$ is defined by regularization on the paired-column locus. There $`\alpha_0=\pi_p-1`$ has differential

```math
  (A-1)+B\beta=-1
```

  and is therefore etale at $`O`$. It preserves the local zero multiplicity, so the quotient

```math
  \frac{W_{Tv}}{W_v}
```

  has a finite nonzero limit. Since $`P`$ has odd order $`>2`$, $`R_{Tv+2e}=2P\ne O`$, and all intermediate $`p_j\ne0`$. Therefore the right side of (3.8) is nonzero and $`\Omega_{\rm CM}(v)\ne0`$.

At $`v=0`$, $`W_v=0`$ identically and (3.8) is read by polynomial continuation; the endpoint quotient $`W_{Tv}/W_v`$ at $`v=0`$ equals $`(A-1)+B\beta=-1`$. The proof uses the paired-column locus; it does not assert that $`W_v`$ and $`W_{Tv}`$ vanish simply in arbitrary off-locus deformations or in all inseparable index directions in characteristic $`p`$. The etale property of $`\alpha_0`$ at $`O`$ is the correct replacement for a naive "simple zero" argument.

### 3.3 Number of quotient factors

Let $`m`$ be the number of base $`Y`$ places needed for the coefficients $`A-1,B`$, whose absolute values are $`O(\sqrt p)=2^{n/2+O(1)}`$. More precisely, $`p<2^{n-3}`$ and asymptotically $`\max(|A-1|,|B|)<2^{(n-1)/2}`$; since $`Y^d\ge B^a>2^n`$, we have $`\log_2Y>n/d`$, and hence

```math
m=\left\lceil\frac{\log_2\max(|A-1|,|B|)}{\log_2Y}\right\rceil
 \le \left\lceil\frac{(n-1)d}{2n}\right\rceil
 \le \left\lceil\frac d2\right\rceil
 =\frac d2+O(1).
```

(If a representation uses a digit at the top place $`m`$, the resulting $`+1`$ is already covered by the $`O(1)`$.) Thus every step has place $`j\le m-1`$ in the canonical expansion, and (3.7) gives

```math
h_1\le m=\left\lceil\frac d2\right\rceil\le \frac d2+1.
\tag{3.9}
```

The total number of steps is $`O(m)=O(d)`$, so Zhang's bound $`h_0=O(d)`$ is preserved if the rank-4 term-list and height bounds carry over. The rank increases from 2 to 4, the gate is a sum of $`O(d)`$ terms, and the $`M_J`$ factors introduce $`O(1)`$ fixed external bases per term; conditional on the polynomial-time fixed-index evaluation and coefficient-height obligations in Section 5.1, all of these are absorbed in $`D_*=2^{O(\sqrt n)}`$, as are polynomial-time computations of $`A,B`$, the fixed net bases, and the column changes.

---

## 4. Cost and parameter optimization

For the $`j=0`$ and $`j=1728`$ families, assuming the rank-4 generalizations of Zhang's evaluation, admissibility, height, frequency, and complete cost bounds listed in Section 5.1, the query expression (3.8) has the same normal form and the same bounds on all quantities used by Zhang's clock as the published scalar gate, except

```math
h_1\le \frac d2+O(1)\qquad\text{instead of}\qquad h_1\le d.
```

Zhang's frequency bound $`N_f\le D_*Y^4`$, node count $`D_*Y^2`$, outer record work $`D_*Y^8`$, live memory $`D_*Y^2`$ bits, and window per-tuple cost

```math
(\log L)^{h_1}n^{O(1)}
```

remain unchanged in their $`Y`$-powers and $`D_*`$ factors. Consequently

```math
L_0\le D_*Y^4 n^{d/4},\qquad
T\le D_*\bigl(Y^{10}+Y^6 n^{d/4}\bigr),\qquad
S_{\rm live}\le D_*Y^2\ \text{bits}.
\tag{4.1}
```

Choose Zhang's parameters with

```math
d=\left\lceil\sqrt{\frac{24n}{\lceil\log_2 n\rceil}}\right\rceil
\tag{4.2}
```

in place of $`12`$, keeping $`a=\lceil\sqrt n\rceil`$, $`g=\lceil a/d\rceil`$, $`A_{\rm rad}`$, $`B`$, $`Y=B^g`$. The inequalities $`B^a>2^n`$, $`Y^d\ge B^a`$, and $`gd\le a+d`$ continue to hold. For $`d\sim\alpha\sqrt{n/\log_2 n}`$, $`\log_2Y/X_n\to1/\alpha`$, and (4.1) gives

```math
\limsup_{q\to\infty}\frac{\log_2T}{X_n}
\le \max\!\left\{\frac{10}{\alpha},\,\frac{6}{\alpha}+\frac{\alpha}{4}\right\}.
```

At $`\alpha=\sqrt{24}`$,

```math
\frac{6}{\sqrt{24}}+\frac{\sqrt{24}}4=\sqrt{6},
\qquad
\frac{10}{\sqrt{24}}=\frac{5}{\sqrt6}\approx2.04124<\sqrt6\approx2.44949.
```

Thus, conditional on the rank-4 proof obligations in Section 5.1, the proposed leading constant is $`\sqrt{6}`$:

```math
T\le L_q[1/2,\sqrt{6}]
```

for ordinary prime-field curves with $`j=0`$ (respectively $`j=1728`$), under the stated hypotheses. Until those obligations are discharged, this is a conditional candidate bound rather than an established theorem.

---

## 5. Scope, limitations, and non-claims

* **Curve families:** ordinary prime-field curves $`y^2=x^3+b`$, $`p>3`$, $`p\equiv1\pmod3`$, $`b\ne0`$, and $`y^2=x^3+ax`$, $`p>3`$, $`p\equiv1\pmod4`$, $`a\ne0`$. Standard curves with $`j=0`$, such as secp256k1, belong to the first family as an asymptotic curve-family statement; no numerical claim for secp256k1 follows.
* **Odd block/admissibility:** the $`2`$- and $`p`$-primary components are removed as in Zhang's reduction; in addition we assume $`p\nmid Y`$ for the base $`Y`$ step expansion (exceptional cases use the $`p`$-primary treatment/alternative radix). The columns $`P,\phi(P),Q,\phi(Q)`$ must be admissible and the finitely many fixed small-index net bases nonzero. These conditions are checked by finite tests: if a failed fixed-base/collision test produces a small relation with nonzero coefficient on $`Q`$, the logarithm is directly determined; otherwise the input falls under Zhang's finite exceptional/fallback handling.
* **Conditional on Zhang's framework:** the proof uses Zhang's elliptic-net/theta/lifting/windows/cost pipeline, in particular Theorem 1.2 of the December 2026 preprint, which is an unreviewed, primarily AI-generated mathematical proof. This note changes only the gate/annihilator construction and its interval count; it does not independently verify the rest of Zhang's analytic machinery.
* **General fixed CM:** we have not independently verified the extension to all fixed CM discriminants with an explicit $`\mathbb F_p`$-rational odd-degree endomorphism $`\phi`$ of degree $`D_0=O(1)`$; it is plausible via constant-degree covariance factors, but remains conditional. The algebraically checked core is the degree-1 automorphism case $`j=0,1728`$.
* **No generic-curve improvement:** curves without the stated CM structure retain Zhang's published $`\sqrt{12}`$ bound.
* **No practical attack, no $`O(n^{1/3})`$:** the constants hidden in $`D_*`$ remain astronomical at deployed key sizes; this is an asymptotic $`L[1/2]`$ constant improvement only.
* **No Lean formalization:** the verification here consists of exact algebra and finite-field computational audits, not a machine-checked proof.

---

### 5.1 Open proof obligations for the proposed rank-4 generalization

The finite identities, small-field gate checks, and independent audits in this repository validate the algebraic construction on small instances. They do not prove that Zhang's full asymptotically analyzed pipeline, whose precomputation statements are formulated for nets of rank at most two, extends to the rank-4 paired-column construction at the same cost. The following obligations remain open and are the reason this note is labeled a proposal rather than a verified theorem:

1. **Polynomial-time fixed-index net evaluation at rank four.** Zhang's rank-at-most-two evaluation uses Ward recursion, memoization, and fixed base cases; a complete rank-4 analogue must be stated and proved, bounding all memoized states, degrees, and bit lengths for the fixed rank-4 columns and every required small fixed index (including the paired columns and the fixed bases appearing in $`M_J`$). The toy checks verify selected rank-4 values but do not establish a general polynomial-time rank-4 evaluator.
2. **Admissible column transformations at rank four.** One must prove that the rank-4 change-of-variables formulas, the generalized paired-column Ward telescope, the exact nonvanishing hypotheses on all fixed small-index net bases, the collision/negation shift procedure, and the exceptional-input handling hold for every admissible input in the claimed range. The regularization on the paired-column locus must be shown to give the stated regular identity without hidden moving denominators.
3. **Index-height and normal-form bounds.** One must prove that the external fixed-base monomials $`M_J(d_hv)`$ fit Zhang's allowed quadratic-exponent normal form with explicit coefficient bounds, that the rank-4 term list satisfies the claimed bounds on $`h_0`$, $`h_1`$, column count, coefficient heights, and total number of summands, and that the column changes preserve those bounds for all inputs in the reduction.
4. **Frequency, memory, and node bounds.** The proofs of the frequency bound, shell/period tables, node count $`D_*Y^2`$, outer work $`D_*Y^8`$, live memory $`D_*Y^2`$ bits, lifting degree, CRT bounds, and sharp window bounds must be checked after the rank increase and after adding the external fixed-base factors. In particular, one must verify that no hidden factor changes the $`Y`$-powers or the number of interval conditions.
5. **Complete computational cost model.** Finally, the rank-4 construction must be integrated into an end-to-end analysis of the single-tape algorithm, including preprocessing, all auxiliary primes, interpolation, lifting, lattice/Gaussian evaluation, windows, verification, and fallbacks, yielding explicitly $`T\le D_*(Y^{10}+Y^6 n^{d/4})`$ with leading constant $`\sqrt{6}`$. Until this is done, the bound in this note is a conditional candidate.

Step 2 (the isogeny transfer in Section 7) is a standard duality reduction conditional on the proposed Step-1 construction; it inherits these same open proof obligations from the source curve.

---

## 6. Verification and reproducibility

The repository contains four standard-library Python scripts:

* `verify_cm_matrix_gate.py` - corrected cost arithmetic and small-curve rank-2/rank-4 CM gate checks, including orientation $`A+B\beta\equiv0\pmod p`$, the scalar search index, a $`C_5`$ regression test for the corrected division polynomials, and a mixed-sign regression for eq. (3.8) ($`F_{229}`$, $`j=1728`$, $`Y=5`$, $`v=e_1`$: `0` with the explicit sign versus `186` without it).
* `audit_independent.py` - independent adversarial audit of the finite-field statements: CM algebra, differential orientation, rank/annihilation checks, exhaustive covariance/support checks on small $`j=0`$ and $`j=1728`$ curves, cost inequalities, and checks of the corrected verify script. It reports `55,302` assertions passed, `0` failed, including corrected division-polynomial regressions on $`F_{229}`$ ($`C_5=2`$, $`C_{13}=0`$, $`C_{15}=202`$) after switching to $`F=4N`$ and the full degree-6 $`P_4`$.
* `redteam.py` - independent red-team audit of the rank $`\ge2`$ net zero-set property and the generalized gate support, including 5,000 rank-4 vectors and quotient/J-covariance/sign checks. It reports `12,569` gate support vectors with `0` failures, `5,000` rank-4 vectors with `0` extra/missed zeros, and `8,587` factor-identity checks with `0` failures.
* `verify_isogeny_transfer.py` - Step-2 explicit isogeny, dual, discrete-log, twist, collision, and Velu checks. It reports `3,593` assertions passed, `0` failed.

Run:
```text
python verify_cm_matrix_gate.py
python audit_independent.py
python redteam.py
python verify_isogeny_transfer.py
```
Saved outputs are in `verify_output.txt`, `audit_output.txt`, `redteam_output.txt`, and `isogeny_transfer_output.txt`.

---

## References

1. K. Zhang, "Elliptic Curve Discrete Logarithms in $`L[1/2]`$ Time", December 16, 2026, preprint and Lean supplements, `github.com/kzoacn/math`.
2. K. E. Stange, *Elliptic nets and elliptic curves*, Algebra & Number Theory 5(2) (2011), 197-229.
3. R. Chai and X. Fan, "Elliptic Curve Discrete Logarithms in $`L[1/2,\sqrt6]`$ Time - and Why Bitcoin Is Still 100% Safe", MachineFi Labs note, December 16, 2026 (the note that motivated the search for a CM matrix-gate proof; its own covariance-only argument is not used as the proof here).
4. D. J. Bernstein and T. Lange, *Computing small discrete logarithms faster*, INDOCRYPT 2012 (background on excluded preprocessing models).

---

## 7. Addendum (Step 2): conditional transfer to isogenous curves

### 7.1 Transfer lemma

Let $`E,E'/\mathbb F_p`$ be elliptic curves and let $`f:E\to E'`$ be a separable $`\mathbb F_p`$-rational isogeny of degree $`\ell`$. Let $`r\ne p`$ be prime with $`\gcd(\ell,r)=1`$. Then:

1. $`f|_{E[r]}:E[r]\to E'[r]`$ is a group isomorphism. Indeed, if $`R\in E[r]\cap\ker f`$, then $`\operatorname{ord}(R)\mid\gcd(r,\ell)=1`$, so $`R=O`$; both groups have order $`r^2`$.
2. For $`P\in E[r]\setminus\{O\}`$ and $`Q=[x]P`$, the images satisfy $`f(P)\ne O`$ and $`f(Q)=[x]f(P)`$. Thus the discrete logarithm $`x`$ is preserved under the forward map.
3. The dual isogeny $`\hat f:E'\to E`$ is $`\mathbb F_p`$-rational of degree $`\ell`$, satisfies

```math
   \hat f\circ f=[\ell]_E,\qquad f\circ\hat f=[\ell]_{E'},
```

   and is injective on $`E'[r]`$. Since $`[\ell]`$ is invertible on $`r`$-torsion, $`\hat f`$ recovers the source instance up to the known scalar $`\ell`$ (or exactly after multiplying by $`\ell^{-1}\bmod r`$).

Consequently, given an instance $`(P',Q')`$ on $`E'`$ of prime order $`r`$ with $`\gcd(\ell,r)=1`$, one may map by $`\hat f`$ to $`E`$, verify the Step-1 hypotheses there, run the published source algorithm, and recover the same $`x`$ (adjusting by the known $`\ell^{-1}`$ normalization). Conversely, mapping a source instance by $`f`$ produces an equivalent instance on $`E'`$.

### 7.2 Conditional corollary

Suppose the proposed Step-1 construction applies to $`E`$ (ordinary prime-field curve with $`j=0`$ or $`j=1728`$, odd-block and admissibility conditions, conditional on Zhang's framework and on discharging the open rank-4 proof obligations in Section 5.1). Suppose $`E'/\mathbb F_p`$ is equipped with an explicit $`\mathbb F_p`$-rational isogeny $`f:E\to E'`$ of degree $`\ell=\operatorname{poly}(\log p)`$ with $`\gcd(\ell,r)=1`$, or with a charged explicit chain of such isogenies whose composite degree is coprime to $`r`$. Then the conditional candidate bound

```math
T\le D_*\left(Y^{10}+Y^6 n^{d/4}\right)
```

and leading constant $`\sqrt6`$ transfer to the discrete-logarithm problem on order $`r`$ subgroups of $`E'`$.

The transport overhead is $`\operatorname{poly}(\ell,\log p,\log r)`$: evaluating $`f,\hat f`$, checking kernels/degrees, and verifying the mapped generators. For fixed or small $`\ell`$ this is absorbed in $`D_*=2^{O(\sqrt n)}`$. No new covariance formula or gate construction on $`E'`$ is needed; source preprocessing is unchanged.

### 7.3 Explicit checked examples

* **Transfer from $`j=0`$:** $`E/\mathbb F_{43}:y^2=x^3+2`$, $`\#E=52=4\cdot13`$, $`j(E)=0`$, with $`\beta=6`$ and $`\phi(x,y)=(6x,y)`$. A degree-2 rational isogeny with kernel $`\{O,(9,0)\}`$ maps to

```math
  E':y^2=x^3+32x+1,\qquad j'=35\notin\{0,8\}.
```

  The dual/isomorphism composition equals $`[2]`$ on all 52 points. For the order-13 subgroup generated by $`P=(4,18)`$ and $`Q=[2]P=(32,2)`$, the images $`f(P),f(Q)`$ preserve and return the logarithm.
* **Transfer from $`j=1728`$:** $`E/\mathbb F_{229}:y^2=x^3+7x`$, $`\#E=234=2\cdot3^2\cdot13`$, $`j(E)=1728\bmod229=125`$, with $`i=107`$ and $`\phi(x,y)=(-x,107y)`$. A degree-3 rational isogeny with kernel $`\{O,(14,95),(14,134)\}`$ maps to

```math
  E':y^2=x^3+11x+57,\qquad j'=38\notin\{0,125\}.
```

  The dual/isomorphism composition equals $`[3]`$ on all 234 points, and discrete logs on the order-13 subgroup are preserved and returned.

Controls check wrong quadratic twists (no rational order-13 subgroup/isogeny), shared-degree kernel collisions when $`\gcd(\ell,r)>1`$, and exact Vélu formulas for $`\ell=2,3,5,7`$.

### 7.4 Required hypotheses and corrections

* The isogeny must be defined over $`\mathbb F_p`$ and explicitly supplied or constructed in $`\operatorname{poly}(\ell,\log p)`$; a general rational kernel is obtained by factoring the $`\ell`$-division polynomial or an explicit Frobenius-stable kernel polynomial, not merely by $`\gcd(x^p-x)`$. Kernel data need not consist of individual $`\mathbb F_p`$-points.
* Source admissibility and the mapped source hypotheses must be checked. If a required check fails, stop the transfer or use the source fallback; no $`\sqrt6`$ claim applies to that transported input.
* The degree condition $`\gcd(\ell,r)=1`$ is essential. If $`r\mid\ell`$, then $`[\ell]=0`$ on $`r`$-torsion, so

```math
  \hat f\circ f=0\ \text{on }E[r],\qquad f\circ\hat f=0\ \text{on }E'[r],
```

  and the dual composition cannot return the logarithm. For prime $`\ell=r`$, the dual kernel on $`E'[r]`$ is the image line $`f(E[r])`$; this is narrower than saying all $`r`$-torsion collapses.
* If no explicit rational path of controlled degree exists, or the kernel is non-rational/uncontrolled, or the target is a wrong twist, the transfer stops; no generic-curve or all-CM claim is made.

### 7.5 Audit and scope

The independent audit `ISOGENY_TRANSFER_AUDIT.md` reports $`3{,}593/0`$ assertions on rerun and $`294/294`$ fresh checks covering both examples, duals, nets, twists, shared-degree collisions, and Vélu formulas for $`\ell=2,3,5,7`$. The transfer remains conditional on Zhang's framework and the proposed Step-1 construction (including the open Section 5.1 obligations), and gives no practical-attack or generic-curve claim.

---

## 8. External review response and correction history

An external review of the earlier repository version identified two confirmed technical/presentation errors and one major proof obligation. The review characterized the work as legitimate research but premature to present as a verified breakthrough, and recommended fixing the two confirmed errors and publishing it as a research proposal. That framing is adopted here.

1. **Division-polynomial normalization in `audit_independent.py` (confirmed and fixed).** The independent audit script still used the earlier normalization $`F=N`$ instead of $`F=Z^2=4N`$ and half-sized lower coefficients in $`P_4`$, while `verify_cm_matrix_gate.py` and `redteam.py` already used the corrected conventions. On the $`F_{229}`$ fixture the old audit values were $`C_5=13`$, $`C_{13}=214`$, $`C_{15}=108`$; the corrected values are $`C_5=2`$, $`C_{13}=0`$, $`C_{15}=202`$. `audit_independent.py` now uses $`F=4N`$ and the full degree-6 $`P_4`$ and includes explicit regression assertions for those three values. Its rerun reports `55,302` assertions passed and `0` failed.
2. **Missing explicit sign in eq. (3.8) (confirmed and fixed).** Equations (3.4), (3.5), and (3.8) now include the factor $`\operatorname{sgn}(d_h)`$ for every step, with $`\operatorname{sgn}(d_h)=+1`$ for $`d_h>0`$ and $`-1`$ for $`d_h<0`$. The verification code already included this sign; a mixed-sign regression has been added to `verify_cm_matrix_gate.py`. On $`E/\mathbb F_{229}:y^2=x^3+7x`$, columns $`(P,\phi(P),Q,\phi(Q))`$, $`T=(-3,15)`$, $`Y=5`$, steps $`-3I`$ then $`+15J`$, and $`v=e_1`$, the normalized right side of (3.8) is zero and the gate is `0` with the explicit sign versus `186` without it.
3. **Open rank-4 proof obligations (not resolved; claims downgraded).** Zhang's precomputation and analytic pipeline are formulated for elliptic nets of rank at most two, whereas the proposed construction uses rank four. A complete proof must establish polynomial-time fixed-index rank-4 net evaluation, admissible rank-4 column transformations and regularization, explicit index-height and normal-form bounds, frequency/memory/node bounds, and the full end-to-end computational cost model. These obligations are listed in Section 5.1 and are not discharged by the finite-field checks, small-instance audits, or independent scripts. Accordingly, the title, abstract, scope, and README now present Step 1 as a preliminary proposed candidate rather than a verified theorem, and Step 2 is explicitly conditional on the proposed Step 1 and inherits the same obligations.

Earlier draft corrections remain in force: the rank-2 $`p=7`$ Frobenius orientation is selected by $`A+B\beta\equiv0\pmod p`$ (giving $`\pi=-3-2\phi`$), and the toy division polynomials use $`F=4N`$ with the full $`P_4`$ and explicit $`C_5`$ regression checks.
