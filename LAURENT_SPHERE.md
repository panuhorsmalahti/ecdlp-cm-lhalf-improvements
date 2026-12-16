# Batching scalar assignments for products of Tate quotients

Two exact methods sum a dense product of variable-angle quotient numerators over an entire scalar sphere. Neither requires evaluating the quotient at every scalar assignment. Both work **before** interpolation, in the truncated series ring. The first is useful with few quotient factors. The second requires a small set of initial angles and is most useful at low truncation order.

These are results for a slice of the computation in [Zhang v1](https://github.com/kzoacn/math/releases/tag/ec-dlog-sqrt12-v1), `tate.tex` and `search.tex`. They apply to both CM families in [the conditional reduction](RANK4_REDUCTION.md). The full reduction has additional scalar-dependent factors and needs much higher truncation orders. Neither method establishes a smaller leading constant.

## Target and Laurent coefficients

Work in $`A=\mathbb F_p[t]/(t^{K+1})`$. Given arbitrary units $`U_{ji}\in A`$, set $`Z_j(x)=\prod_i U_{ji}^{x_i}`$ and compute

```math
\sum_{\substack{x\in\mathbb Z^n\\\sum x_i^2=J}}
\prod_{j=0}^{h-1} C_{b_j}(Z_j(x)),\qquad
C_b(Z)=\Lambda(t)\Theta(Z^b,t)/\Theta(Z,t).
```

This includes angles equal to one. The quotient is regular there. Use the Laurent polynomial identity $`\Theta(Z)C_b(Z)=\Lambda\Theta(Z^b)`$. At each order subtract all positive-order denominator terms times the already known rows. The remaining equation is multiplication by $`1-Z`$. Prefix summation solves it exactly, and the final prefix must be zero. Divisibility follows from the Tate product formula, which gives

```math
C_b(Z)=\Lambda(t)G_b(Z)\prod_{a\ge1}
\frac{(1-t^a Z^b)(1-t^a Z^{-b})}{(1-t^a Z)(1-t^a Z^{-1})},
\quad G_b(Z)=\sum_{r=0}^{b-1}Z^r.
```

Thus no inverse of a specialized $`1-Z_j(x)`$ is required. Write the answer for one factor as $`\sum_w c_{b,w}(t)Z^w`$. Through order $`K`$ the denominator expansions contribute at most $`K`$ to either direction of the exponent. Selecting $`r`$ positive numerator powers costs at least $`r(r+1)/2`$ in order, and likewise on the negative side. Hence $`|w|\le K+b(1+\sqrt{2K})`$. This also bounds the width needed in the row recursion up to constant factors.

## Method 1. Sum the scalar coordinates independently

For one exponent tuple $`w`$ combine the units as $`V_i=\prod_j U_{ji}^{w_j}`$. Its exact contribution is

```math
\left(\prod_j c_{b_j,w_j}\right)
[X^J]\prod_{i=0}^{n-1}
\left(1+\sum_{d=1}^{\lfloor\sqrt J\rfloor}
(V_i^d+V_i^{-d})X^{d^2}\right).
```

The identity follows by distributivity, with one term per signed coordinate choice. The only coupling left is the coefficient of $`X^J`$. Skip tuples for which the sum of the coefficient orders exceeds $`K`$. Arbitrary units and both signs are allowed. A product of univariate coordinate weights can be inserted directly by weighting each choice. General interactions between different scalar coordinates do not separate by this argument.

For $`L_j`$ nonzero Laurent columns the implementation visits $`\prod_j L_j`$ tuples including those skipped. It precomputes the unit powers. Each surviving tuple needs $`O(n(h+(J+1)^{3/2}))`$ operations in $`A`$ by ordinary coefficient updates. Each ring multiplication in the test costs $`O((K+1)^2)`$ field operations. The two-factor large fixture has 81 candidate tuples and 61 survive. Its 1,327,461,600 sphere points are never listed.

## Method 2. Store low-order moments of the angles

Suppose the constant units are $`U_{ji}(0)=g^{i+j+1}`$ as on the chosen positive branches of [the curve fixtures](TATE_RECURRENCE.md). Store the current squared norm and two **integer** labels $`u=\sum_i x_i`$ and $`v=\sum_i(i+1)x_i`$. The constant angle in slot $`j`$ is $`z_j=g^{v+ju}`$. For a different shift spacing replace $`j`$ in this expression by its column offset. The absolute label bounds are $`\sqrt{nJ}`$ and $`\sqrt{J\sum_{i=1}^n i^2}`$ by Cauchy-Schwarz, so this part has polynomial size in $`n,J`$. A different branch pattern may require additional labels.

For each label store the sums of $`\prod_j D_j^{\alpha_j}`$ over its assignments, where $`D_j=Z_j/z_j-1`$. Since each $`D_j\in tA`$, only $`|\alpha|\le K`$ can contribute. There are exactly $`\binom{K+h}{h}`$ such indices. Adding digit $`x_i=d`$ gives $`D'_j=W_j D_j+(W_j-1)`$ with $`W_j=(U_{ji}/U_{ji}(0))^d`$. The update on moments is therefore

```math
M'_\alpha\mathrel{+}=\sum_{\beta\le\alpha} M_\beta
\prod_j\binom{\alpha_j}{\beta_j}
 W_j^{\beta_j}(W_j-1)^{\alpha_j-\beta_j}.
```

There are $`\binom{K+2h}{2h}`$ index pairs per digit transition by counting $`(\beta,\alpha-\beta)`$. The code caches the transition coefficients for each digit in one layer. Each source label tries at most $`2\lfloor\sqrt J\rfloor+1`$ digits.

At the end compute the coefficients of $`C_b(z(1+X))`$ through degree $`K`$ in $`X`$ by summing $`c_{b,w}z^w\binom wd`$ at each degree $`d`$. For negative $`w`$ use the integer identity $`\binom wd=(-1)^d\binom{d-w-1}d`$. Multiply the selected coefficients across slots and contract with the moments. No formal logarithm or factorial inversion is required. In particular this approach handles arbitrary higher coefficients of the units even when their first derivatives have [full Hankel rank](TATE_RECURRENCE.md).

## Verification

Run `python -B laurent_sphere.py` and `python -B angle_moments.py` with assertions enabled and SymPy installed. See the [Laurent results](laurent_sphere_output.txt) and [moment results](angle_moments_output.txt). The included series helper supports depths through 24. The following comparisons use both curve fixtures over the field of size 1093.

- At $`K=6,b=3,J=2`$ the two-factor calculation reproduces all seven coefficients of [the split-power reconstruction](SPLIT_TATE.md) and direct formal division. Constant unit angles separately test the singular specialization.
- At $`K=2,b=3,J=12`$ and 20 coordinates, the two-factor Laurent calculation gives $`(92,1026,936)`$ for j = 0 and $`(92,91,1062)`$ for j = 1728. An independent check groups by initial angles and tracks the first two logarithmic coefficients and the three quadratic moments of the first coefficients. It evaluates the Tate product through degree two, independently of Laurent division.
- For six factors with 16 coordinates and $`K=2,J=4`$ there are 531,441 raw Laurent tuples. Method 2 uses 28 moments per label and 514 labels at peak. Direct enumeration of 29,152 points checks all three coefficients by the Tate product. The tuple and moment counts measure different operations and are not a timing ratio.

## Scaling limit

For the proposed clock, $`K`$ can be on the scale of $`Y^2`$ times a subleading factor while $`h`$ can grow proportionally to $`d`$. Even the constant term $`G_b`$ supplies $`b`$ columns with order zero, so a product of $`h`$ slots with $`b=Y`$ already has $`Y^h`$ surviving tuples. Method 2 stores at least $`(K/h)^h`$ moments per label in its dense implementation. Neither enumeration fits the intended bound in that regime. The remaining issue is summing many factors at high order, including interactions from the ordinary net factors, without either large index set.
