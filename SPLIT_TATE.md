# Reconstructing split Tate powers without a common angle

**Local result.** For a fixed scalar assignment, a quotient numerator can be evaluated after truncating and lifting each digit power separately. The geometric index is summed by a digit recurrence, even when the resulting bases are unrelated or zero. This removes the common-power assumption in [the cyclic table calculation](TATE_ANGLES.md) for a single assignment. It keeps both the interpolation degree and the integer reconstruction height within the original size allowances for the quotient slice. It gives up the cyclic table's sharing across assignments.

The calculation applies to the signed Tate identity of [Zhang v1](https://github.com/kzoacn/math/releases/tag/ec-dlog-sqrt12-v1), including both ordinary CM families in [the conditional reduction](RANK4_REDUCTION.md). The tests reconstruct products of two quotient numerators on a small scalar sphere. No improvement of the end-to-end leading constant is established.

## Digit sums after changing characteristic

Take radix $`B\ge2`$, $`K\ge1`$, $`b\ge2`$ and use the [rectangular representative](TATE_BLOCKS.md), with $`R`$ maximal such that $`T_{R+1}\le K`$. All index words use ordinary nonnegative digits. Given arbitrary ring elements $`c_0,\dots,c_{w-1}`$ write

```math
W_c(j)=\prod_{a=0}^{w-1} c_a^{j_a},
\qquad j=\sum_a B^a j_a,\qquad
S_c(L)=\sum_{0\le j<L} W_c(j).
```

This definition includes $`0^0=1`$. Initialize $`F=1,S=0`$. For $`L<B^w`$ read its digits $`d_a`$ from low to high, updating simultaneously by

```math
S\gets G_{d_a}(c_a)F+c_a^{d_a}S,\qquad
F\gets G_B(c_a)F,\qquad G_d(c)=\sum_{i=0}^{d-1} c^i.
```

The first term covers all smaller choices of the new digit with unrestricted lower digits. The second keeps the new digit equal and restricts the lower digits. Thus $`F`$ counts the full weighted box and $`S`$ counts the current prefix. At $`L=B^w`$ return the full box. Binary doubling of geometric sums takes $`O(w\log B)`$ ring operations with no inversions. In particular this works without $`c_{a+1}=c_a^B`$.

## How to apply the split

Let the formal angle be $`Z=\prod_i U_i(t)^{x_i}`$ for unit series $`U_i`$ and an integer scalar assignment $`x`$. For each sign $`\sigma`$ and multiplier $`d\in\{1,b\}`$ prepare the polynomial representatives

```math
[U_i^{\pm d B^a}]_{\le K}.
```

At an input-field node $`t=\lambda`$ evaluate the polynomials, choose the standard nonnegative integer representatives, and then reduce at the auxiliary prime. For a given digit position multiply their powers $`|x_i|`$ using the sign $`\sigma\operatorname{sgn}(x_i)`$, omitting zero coordinates. Write the resulting vector as $`c_{\sigma,d}`$. Its word on $`j`$ represents $`Z^{\sigma d j}`$ through order $`K`$ **before evaluation**. No inverse of an evaluated power is used. This specialization by scalar signs is a choice of polynomial representative for this slice.

In the notation of the rectangular formula, use the following replacements.

- The paired zero row uses $`W_{c_{-,b}}(i)S_{c_{+,1}}(b(2i+1))`$.
- The theta difference uses $`W_{c_{-,b}}(i)-W_{c_{+,b}}(i+1)`$.
- For row $`r\ge1`$ with digits $`r_a`$, let $`u_{a+c}`$ be the integer representative of $`\lambda^{B^{a+c}}`$ in the input field, reduced at the auxiliary prime. Multiply each position $`c`$ of both $`c_{\pm,1}`$ by $`\prod_a u_{a+c}^{r_a}`$ to get two new vectors. Take the positive prefix minus the negative prefix times the **original** position-zero base of $`c_{-,1}`$. This accounts for $`Z^{-1-j}`$ while the node contributes only $`\lambda^{rj}`$.

Each row also has its original sign and triangular power. Split the latter after the node is fixed by the integer identity

```math
T_{i+1}=\sum_a\left(i_a T_{B^a+1}+\binom{i_a}{2}B^{2a}\right)
+\sum_{a<c}i_ai_c B^{a+c}.
```

Compute the large constant powers of $`\lambda`$ in the input field before taking representatives. Use only the small digit products as exponents afterwards. The same choice is made for all occurrences of each split. The post-node integer target is defined by this expansion. It need not agree with an unsplit integer lift. Exact CRT restores the chosen integer target, and reduction back to the input field restores the polynomial evaluation at that node. Only after interpolation do the low-order formal identities apply.

## Degree, height and work

Let $`h`$ be the digit length of $`R+1`$ and $`w`$ that of $`\max(K,b(2R+1)-1)`$. For one slot set

```math
\begin{aligned}
H&=\|x\|_1\big((h+w)(B-1)+1\big),\\
E&=h\left(B-1+\binom{B-1}{2}\right)
  +\left(\binom h2+hw\right)(B-1)^2,\\
T&=b(R+1)^2+4(R+1)R(K+1).
\end{aligned}
```

A monomial uses at most $`H`$ angle factors counting powers, including the extra negative position-zero factor. Its explicit node power has degree at most $`4K`$ by the rectangular support. The polynomial degree per slot is at most $`KH+4K`$. For the integer lift, the triangular power in **each** of the two multiplied rows costs at most $`E-hw(B-1)^2`$ small powers, and the mixed term costs at most $`hw(B-1)^2`$. Accordingly a conservative integer magnitude bound for one slot over input prime $`p`$ is

```math
T(p-1)^{H+2E-hw(B-1)^2}.
```

Here $`T`$ bounds the number of expanded signed terms. Multiply bounds for slots and sum over assignments. The code uses a uniform worst-case bound. In the conditional clock $`h,w=O(1+g)`$ and the scalar one-norm and radix are at most $`D_*`$. Thus the quotient slice has degree at most $`D_*Y^2`$ and integer reconstruction bit length at most $`D_*`$ for the indicated number of slots and assignments. This bounds sizes only.

After base preparation the row loop costs $`O((R+1)(h^2+hw+w)\log B)`$ modular operations per slot per assignment at one auxiliary prime. It includes every $`r`$ but never scans the inner geometric index. Unlike the faster fixed coherent block evaluator, its largest loop is of order $`\sqrt K`$. There is no bound here that makes enumeration of the whole scalar sphere affordable. Batching these independent power vectors without an exponential number of joint states is the outstanding problem.

## Reproduction

Run `python -B split_tate.py` with SymPy and assertions enabled. [Recorded output](split_tate_output.txt) checks 160 prefix comparisons, including composite rings, and two full interpolation tests for a restricted slice using [the curve fixtures](TATE_RECURRENCE.md). They use $`p=1093,K=6,B=2,b=3`$ and all 12 points of $`x_0^2+x_1^2+x_2^2=2`$. Each assignment contributes the product of two $`\Lambda\mathcal H_b`$ factors with angles $`\prod_{i=0}^2 U_{i+j}^{x_i}`$ for $`j=0,1`$.

The oracle forms $`\Lambda\Theta(Z^b)/\Theta(Z)`$ directly in the truncated series ring. The denominator is checked to be a unit on these fixtures. The split calculation interpolates 265 nodes and checks every signed CRT reconstruction against the input-field value. On three nodes it additionally compares the integer result against explicit geometric-index enumeration modulo the entire CRT product. The first positive squared base differed from the square of the first evaluated base on 264 of 265 nodes for j = 0 and all 265 for j = 1728. Both recovered coefficient vectors matched the oracle.

The depth is for testing the slice only. The full gate, ordinary nets, branch projection, scalar search and complete degree requirement of the source theorem are outside this experiment.
