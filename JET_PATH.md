# Changing the abscissa path

**Finding.** We can prescribe any finite initial segment of the Tate units by changing the interpolation polynomials. For polynomial paths of low degree there is an obstruction to keeping a short multiplicative identity all the way through truncation. It applies to both CM families and more generally to nonsingular short models in characteristic greater than three, with the endpoint and unit hypotheses below. This gives no improvement to the running-time constant.

## Prescribing coefficients

Use the curve family and coordinate change of [Zhang v1](https://github.com/kzoacn/math/releases/tag/ec-dlog-sqrt12-v1), `tate.tex`, with $`S(t)=-t+O(t^2)`$. Keep the curve family fixed. For any prescribed unit $`V_j(t)`$ through degree $`h`$ with admissible nodal value, write $`\gamma^2 X(V_j,t)+r`$ through degree $`h`$ in powers of $`S`$, obtaining $`A_j(S)`$. This triangular change of basis is invertible. For endpoint abscissa $`x_j`$ use

```math
X_j(S)=A_j(S)+(x_j-A_j(1))S^{h+1}.
```

The unit derivative of the Tate abscissa at the nodal value gives $`U_j=V_j\bmod t^{h+1}`$ on the chosen branch. Opposite branches invert the units. Distinct nodal and endpoint abscissas and nonvanishing ordinate differences at both ends preserve the projection hypotheses. The degree bound in the projection step now scales with the maximum substitution degree. Choosing $`h`$ equal to the old truncation order does not justify using that old order again.

## A degree obstruction for an arbitrary polynomial path

Let $`s`$ be the number of columns in a proposed relation, $`v\ne0`$ its integral exponent vector, $`H=\|v\|_1`$, and $`d\ge2`$ a degree bound on the abscissa and curve coefficient polynomials. Assume the nodal and endpoint conditions above and

```math
\sum_i [\epsilon_i v_i]P_i\ne O
\quad\text{for every choice of signs } \epsilon_i\in\{1,-1\}
```

at the smooth endpoint. If on one branch $`\prod_i U_i^{v_i}=1\bmod t^{h+1}`$ then, using the net degree and Tate identities in `nets.tex` and `tate.tex`,

```math
h+1\le 24\,d\,s^2 H^2\,2^s.
```

Indeed the theta factor of the net vanishes through degree $`h`$ since $`\Theta(1,t)=0`$. All its other factors are units. Clear the net by the source denominator to power $`H^2`$. The resulting polynomial in the free ordinate algebra has weighted degree at most $`24s^2 H^2`$. Multiply all $`2^s`$ ordinate conjugates and reduce to the free basis. Conjugation preserves the weighted degree bound and reduction cannot increase it. The product is invariant and hence in the base ring, as can also be seen by successively taking the quadratic norm in each ordinate. After substitution its degree in $`S`$ is at most the right side. At $`S=1`$ every factor is nonzero by the endpoint condition and the net zero criterion. At zero its order is at least $`h+1`$ since one factor has that order and the others are regular. Changing the local parameter does not alter this order.

In particular for the [conditional clock](RANK4_REDUCTION.md), if $`s=O(\sqrt n)`$ and $`d,H\le 2^{O(\sqrt n)}`$, this bound is $`2^{O(\sqrt n)}`$, below the required $`K\ge4Y^2`$ with $`\log Y=\Theta(\sqrt{n\log n})`$. The conclusion requires a relation with right side one and no signed endpoint zero. It does not exclude arbitrary constants other than one, node-dependent relations, or high-height exponents. A recurrence with a constant multiplier shared across consecutive shifts can be divided by its next shift to get a relation with right side one, subject to checking the new endpoint condition.

## A sharper check for three columns

Test $`U_0U_2=U_1^2`$ using the short-model path with the square completed in the ordinate. Write $`F(x)=x^3+c x^2+a_4x+a_6`$ with $`c=(1-S)^2/4`$, $`F_i=F(X_i)`$ and $`\Delta=(X_0-X_2)^2`$. Define

```math
\begin{aligned}
N &=4F_1(F_0+F_2+(2X_1-X_0-X_2)\Delta)-F'(X_1)^2\Delta,\\
R &=N^2-64F_1^2 F_0 F_2 .
\end{aligned}
```

Here the prime denotes the derivative in $`x`$. The polynomial has degree at most $`12d`$. For completed ordinates $`y_i`$ the chord and tangent formulas give

```math
4F_1\Delta\bigl(x(P_0+P_2)-x(2P_1)\bigr)=N-8F_1 y_0 y_2.
```

The opposite sign gives the second factor of $`R`$. The denominators are nodal units. The net polarization identity with indices $`e_0+e_2,2e_1`$ shows that the abscissa difference vanishes through degree $`h`$ when the Tate relation holds, since the two denominator nets are units. Thus $`h+1\le12d`$ whenever $`R(1)\ne0`$. For shifted endpoints $`P,[D]P,[D^2]P`$ it suffices to check that no signed combination with coefficients $`1,2D,D^2`$ kills $`P`$.

## Experiment

Run `python -B jet_path.py` with SymPy and assertions enabled. [Recorded output](jet_path_output.txt) uses the [two previous fixtures](TATE_RECURRENCE.md) with eleven columns, $`D=5`$ and constant prescribed units $`5^{j+1}`$ over the field of size 1093. The lifted units are solved back from the polynomial paths. For both curves and all six choices $`h=0,1,3,7,15,23`$, the relation first fails at order $`h+1`$, exactly matching the measured order of $`R`$. The first unconstrained normalized coefficients already give a six-by-six matrix of full rank.

There is also a separate arithmetic obstacle. Even the prescribed constants alone produce a full-rank six-by-six matrix after taking canonical integer representatives and auxiliary logarithms modulo 1019 in the field of size 2039. The original geometric progression wraps in the input field. Thus enforcing it formally would still require addressing the change of characteristic. The node counts use degree 24 only and do not test a full interpolation or a complete ECDLP instance.
