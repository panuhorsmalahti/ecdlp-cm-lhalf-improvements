# Shared scalar digits and shifted quotient phases

**Finding.** Shift symmetry alone does not ensure a small state space for the [aligned comparison evaluator](ALIGNED_CONES.md). In a model with independent uniform coefficients along distinct anti-diagonals, every variable order typically has a large cut, even at composite phase modulus. This is a result about an explicit summation method. The randomness assumption is **unproved for interpolation nodes** on either CM family. No ECDLP lower bound or improved leading constant follows.

## Which part of the node is modeled?

Use the shifted arguments from [the rank-four reduction](RANK4_REDUCTION.md), [Zhang v1](https://github.com/kzoacn/math/releases/tag/ec-dlog-sqrt12-v1) (`tate.tex` and `lifting.tex`), and the [earlier single-cut analysis](https://github.com/panuhorsmalahti/ecdlp-lhalf-research-notes/blob/main/C11_COUPLING_PHASE_OPTION.md). In one column direction take scalar digits at positions $`i_0+gi`$ and quotient slots with arguments shifted by $`gj`$, for $`0\le i,j<m`$. This requires sufficiently many scalar digits and consecutive slots. Take the units digit of the geometric index in each slot. Write these variables as $`x_i,y_j`$.

In the Laurent term $`(Z_v^*)^{bl+k}`$ the mixed exponent from this digit pair is $`x_i y_j`$ on the base in column $`t=i_0+g(i+j)`$, up to a common sign convention. If column regularization adds $`a_t e_1`$ to column $`t`$, the compensating coordinate contributes $`-a_t x_i y_j`$ on the first base. Before lifting the effective base is $`U_t U_1^{-a_t}`$. A fixed center changes linear terms. If equal coefficient factors are treated consistently across occurrences, the resulting phase block has the form

```math
H_{ij}=c_{i+j}\pmod M,\qquad
Q(x,y)=Q_x(x)+\sum_{i,j}H_{ij}x_i y_j+\sum_j Q_j(y_j).
```

This is a Hankel matrix. Other digits are held fixed in this restriction. Distinct slots have no direct Laurent angle products. The scalar part can have arbitrary quadratic interactions. Under separate lifting of bases the coefficient must be computed from the actual lifted powers, since lift, truncation, evaluation and changing characteristic need not preserve the original power relation. The test uses artificial field values for the effective bases. It does not construct an elliptic curve, a scalar sphere or a full interpolation node.

## Every order in the uniform model

Suppose $`M\ge2`$ and the $`2m-1`$ coefficients $`c_t`$ are independent and uniform modulo $`M`$. Let $`\tau(M)`$ count the positive divisors. For any $`0<\delta<1`$ put

```math
L=\binom{2m}{m}\tau(M)/\delta.
```

With probability at least $`1-\delta`$, **simultaneously for all orders**, after half the selected variables have been processed, the cross-term image on the remaining selected variables has size at least $`M^m/L^2`$. More generally any set of $`N`$ distinct processed residue tuples gives at least $`N/L^2`$ effects at that cut. This counts effects before cancellation.

### One minor

Take any square submatrix $`A=H_{I,J}`$ of dimension $`r>0`$. For a fixed input $`z`$ put $`d=\gcd(M,z_1,\ldots,z_r)`$ and $`q=M/d`$. Then

```math
\Pr[Az=0]=q^{-r}.
```

Indeed divide the congruence by $`d`$ and work modulo each prime power dividing $`q`$. Choose the largest column index $`j_0`$ for which the corresponding entry of $`z/d`$ is nonzero modulo the prime. In the equations on the independent coefficients, select columns indexed by $`i+j_0`$ for $`i\in I`$ in increasing order. The coefficient matrix modulo the prime is lower triangular with nonzero diagonal, since larger offsets have zero coefficient. Its determinant remains a unit modulo the prime power. Thus the output is uniform there. CRT gives the stated probability, including the trivial $`q=1`$ case.

At most $`q^r`$ vectors correspond to a given divisor $`q`$. Summing gives $`\mathbb E|\ker A|\le\tau(M)`$. The empty minor has kernel size one. There are $`\sum_r\binom mr^2=\binom{2m}m`$ minors, so Markov's inequality and a union bound give kernel size at most $`L`$ for every minor at once. Independence between minors is unnecessary.

### Interleaving cannot avoid the cut in this model

Let the processed variables be scalars $`I`$ and slots $`J^c`$. At the midpoint $`|I|=|J|`$. In the order of future slots $`J`$ followed by future scalars $`I^c`$, the cut matrix with processed rows is

```math
C=\begin{pmatrix}
H_{I,J}&S\\
0&H_{I^c,J^c}^{\mathsf T}
\end{pmatrix}.
```

Given its transposed output, the first block leaves at most $`L`$ choices for the processed scalars. Each leaves at most $`L`$ choices for the processed slots. Transposition preserves kernel size for square matrices by Smith normal form. This proves both bounds for arbitrary $`S`$. Additional unselected coordinates can be fixed in the input and projected away in the output when those assignments are available. Constraints can reduce the available set and need their own analysis.

For example, on an independent digit box with $`b\le M`$ consecutive choices per variable, $`N=b^m`$. Grouping by processed scalar squared norm for digits bounded by $`b`$ leaves some norm class of size at least $`b^m/(1+mb^2)`$. This is an existence count, with no promise that a specified query uses that class. For fixed failure probability, $`\log_2 L=O(m+\log M)`$ by the elementary divisor bound. If $`m=\Theta(\sqrt{n/\log n})`$ and both $`\log b,\log M=\Theta(\sqrt n)`$, the resulting effect count has log of order $`n/\sqrt{\log n}`$, above the target log scale $`\sqrt{n\log n}`$. This calculation depends on the uniform model and the available digit sets.

## When the same test is cheap

A monic order-$`r`$ linear recurrence modulo $`M`$ for $`c_t`$ expresses all Hankel columns through the first $`r`$ by induction, even for composite $`M`$. Eliminating the selected slots first then needs at most $`M^r`$ mixed effects on these scalars. A geometric progression has $`r=1`$. A useful next test would extract the actual coefficients after auxiliary reduction and measure their recurrence orders across **all** relevant Laurent digits and column directions. A single low-rank slice cannot certify the full computation.

## Reproduction

Run `python -B shared_scalar.py` with SymPy and assertions enabled. [Recorded results](shared_scalar_output.txt) include exhaustive two-by-two expectation checks for four composite moduli. The script also extracts mixed differences from formal regularized Laurent products at artificial nonzero values in $`\mathbb F_{1009}`$, checks every balanced cut by exact Smith form and compares a geometric control. At six variables per side the smallest full image across 924 cuts was 28,455,140,560,896. Those sizes are computed algebraically, without materializing the images.
