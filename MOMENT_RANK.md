# Faster moment updates and a rank limit on separating scalar blocks

The [angle moment calculation](LAURENT_SPHERE.md) can apply each digit transition one angle at a time. This reduces the number of coefficient pairs per transition without changing the state labels. A separate result below gives a lower bound for methods that represent a dense quotient product as a sum of products on two disjoint scalar blocks. It includes a fixed-sphere restriction.

The result covers a quotient slice on both CM fixtures under explicit derivative and initial-angle assumptions. It is not a lower bound for the full ECDLP problem or for algorithms evaluating just the final sum.

## Coordinate sweeps

For $`h`$ angles and truncation order $`K`$ the moment indices are $`\alpha\in\mathbb N^h`$ with $`|\alpha|\le K`$. A digit update substitutes $`D_j\mapsto W_jD_j+(W_j-1)`$ independently in each coordinate. These substitutions commute, and each intermediate index is componentwise bounded by the destination index. A total-degree cutoff therefore loses no terms during the sweeps.

For one axis and destination exponent $`a>0`$ there are $`a+1`$ source entries at exponents zero through $`a`$. Visit destinations in decreasing order, so the smaller exponents still have their old values. Skip exponent zero. By summing $`a`$ and the indicator of $`a>0`$ over the simplex, the full counts are

```math
N_{\rm dense}=\binom{K+2h}{2h},\qquad
N_{\rm sweep}=h\left(\binom{K+h}{h+1}+\binom{K+h-1}h\right).
```

[The implementation](angle_moments.py) chooses the smaller count by default and bypasses both for a zero digit. The counts omit setup, copying, merging labels and zero skips. They are not timing ratios. The dense moment vector still has $`\binom{K+h}h`$ entries.

## A rank certificate at finite precision

Let $`C_b(Z)=\Lambda\Theta(Z^b)/\Theta(Z)`$ be the regular Laurent series from the previous note. Its constant row is $`G_b(Z)=\sum_{w=0}^{b-1}Z^w`$. Work over a prime field with

```math
1\le L<b,\qquad p>b+L,\qquad K\ge2L.
```

Use two disjoint blocks of scalar directions with angle multipliers $`U_{ji},V_{ji}\in1+t\mathbb F_p[[t]]`$ for $`1\le i,j\le h`$. Assume the first coefficient matrices $`A=[t]U`$ and $`B=[t]V`$ are both invertible. Here $`B`$ denotes a matrix, unrelated to a digit radix. Define

```math
F(x,y)=\prod_{j=1}^h C_b\left(\prod_i U_{ji}^{x_i}V_{ji}^{y_i}\right)
\bmod t^{K+1}.
```

Take $`x,y`$ independently in the simplex of nonnegative integer vectors of sum at most $`L`$. Any representation $`F(x,y)=\sum_{\ell=1}^r f_\ell(x)g_\ell(y)`$ over the truncated series ring on this grid requires

```math
r\ge N=\binom{L+h}{h}.
```

### Proof

Apply forward differences of multiorders $`\alpha,\beta`$ to rows and columns at the origin, for all simplex indices. Only points in the grid occur. In a Laurent term of exponent vector $`w`$, differencing supplies factors $`(\prod_j U_{ji}^{w_j}-1)^{\alpha_i}`$ and their right-block counterparts. Thus the entry vanishes below order $`|\alpha|+|\beta|`$. At that order only constant Laurent coefficients contribute. The matrix of these leading entries is

```math
H_{\alpha,\beta}
=\sum_{w\in\{0,\ldots,b-1\}^h}
(A^{\mathsf T}w)^\alpha (B^{\mathsf T}w)^\beta.
```

The two invertible linear substitutions are changes of basis on polynomials of total degree at most $`L`$. It remains to show nondegeneracy of the ordinary grid pairing in this space. This needs an argument in finite characteristic.

Write $`(x)_{\underline j}`$ for the falling factorial. The monic polynomials

```math
P_j(x)=\frac{j!}{(2j)!}\Delta^j
\left((x)_{\underline j}(x-b)_{\underline j}\right)
```

are orthogonal to lower degrees on $`0,\ldots,b-1`$. Indeed the undifferenced product vanishes at the first $`j`$ grid positions and at $`b,\ldots,b+j-1`$. Shifting the summation indices transfers the differences onto a test polynomial as signed backward differences. For a monic degree-$`j`$ test the result is $`(-1)^j j!`$ times the sum of the undifferenced product, before normalization. Using the binomial convolution
$`\sum_{x=0}^{b-1}\binom{x}{j}\binom{b+j-1-x}{j}=\binom{b+j}{2j+1}`$ gives

```math
\sum_{x=0}^{b-1}P_j(x)^2=
\frac{(j!)^4}{(2j)!}\binom{b+j}{2j+1}\ne0
\qquad(0\le j\le L).
```

All factorials involved are below the characteristic. Tensor products of these polynomials of total degree at most $`L`$ give the required orthogonal basis. Hence $`H`$ is invertible.

Finally, lift any proposed separated factors arbitrarily to power series and multiply them there. Differencing preserves their separation. Divide row $`\alpha`$ by $`t^{|\alpha|}`$ and column $`\beta`$ by $`t^{|\beta|}`$ over the Laurent series field. The resulting **matrix entries** are integral and reduce to $`H`$ since all required coefficients have order at most $`2L`$. Its rank is $`N`$, so the original number of factors was at least $`N`$. This lifting argument avoids inferring rank from a determinant that could vanish after truncation.

## Shifted columns and the sphere constraint

For raw shifted columns take adjacent directions within each sampled block of the form $`e_i-2e_{i+1}+e_{i+2}`$. Take left starting indices $`0,\ldots,h-1`$ and right starting indices $`h+2,\ldots,2h+1`$. With geometric nodal values each direction preserves both initial-angle labels of the previous note. The multipliers are second differences multiplicatively. Their first coefficients are second differences of the [logarithmic derivative sequence](TATE_RECURRENCE.md). Both matrices must be checked, since the rank of the original sequence alone would not suffice.

For the raw family sampled at powers of a fixed integer $`D\ge2`$ prime to $`p`$, these two determinants are generically nonzero as rational functions of the starting point. In the previous pole proof each entry now has three terms at indices $`i+j+c,i+j+c+1,i+j+c+2`$ for a fixed offset $`c`$. The largest index $`T`$ still occurs once with coefficient one. In the cofactor the maximum drops by at least two. Counting all three terms increases the old pole-degree upper bound by at most $`1+D^{-2}+D^{-4}`$. The required strict inequality still holds since $`2(1+D^{-2}+D^{-4})<D^4(1-D^{-2})^3`$ for $`D\ge2`$. As before this does not certify any particular rational point, other branch patterns or regularized columns.

A vector of coefficients from the simplex produces a digit block of squared norm at most $`6L^2`$ by the triangle inequality. Partition rows and columns by these norms. Extending a separated representation of a block by zero outside that block preserves its length. Hence **some** pair of fixed half norms, and therefore some single sphere, requires at least $`N/(6L^2+1)^2`$ separated terms. This does not claim that every sphere has high rank. One also needs the indicated coordinates and norm budget in any proposed application.

For example, conditionally on these hypotheses, take a scalar radix $`R`$ with $`\log R=\Theta(\sqrt n)`$, $`h=\Theta(\sqrt{n/\log n})`$, $`L=\lfloor R/8\rfloor`$ and $`b\ge R`$. Then $`N\ge(L/h)^h`$ and even after the norm partition the log of the bound is $`\Omega(n/\sqrt{\log n})`$. This rules out simply writing the kernel on those blocks as a short separated sum. It does not cover cancellation specific to a final sum, a different variable partition, or the complete gate with extra factors.

## Checks

Run `python -B moment_rank.py` with assertions enabled and SymPy installed. [Recorded results](moment_rank_output.txt) compare differences of the actual truncated products to the grid formula on both positive-branch fixtures over the field of size 1093. The $`h=3,L=3,b=5`$ matrix has rank 20 on both. Restricting to squared norm 14 on each side gives a five-by-five coefficient matrix of rank five at degree six. The control $`h=3,L=b=2`$ violates the strict size condition and has leading rank seven out of ten. Both update schedules give identical results on all eight comparisons, including $`K=6,h=4`$ with 3,003 dense pairs versus 1,512 sweep pairs.
