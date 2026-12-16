# Pointwise shells from signed digit rotations

**Result.** For an odd prime digit radix $`B`$ and $`h`$ simultaneous residues there is an exact integer-weight identity with cutoff $`H=h`$. This cutoff is optimal for the blockwise sum-of-squares digit model below. It costs $`(B-1)/2`$ variables per residue. A smaller rotation group gives useful finite examples at fixed width, but neither result establishes a leading constant below $`\sqrt6`$.

The question comes from [Zhang v1, Sections 6, 8 and 9](https://github.com/kzoacn/math/releases/tag/ec-dlog-sqrt12-v1), and the [previous two-level experiment](SUBGROUP_CLOCK.md). Only the shell layer is considered here. B is a digit radix, distinct from the elliptic curve field size.

## Pointwise identity

Give each scalar digit its own block of $`k`$ integers. Fix lifts $`c_1,\ldots,c_k`$ with $`c_1=1`$. For $`h`$ blocks write

```math
L(x_i)=\sum_{j=1}^k c_j x_{ij},\quad
R(x)=\sum_{i,j} x_{ij}^2,\quad
M_{z,t}=\#\{x:R(x)=t,\ L(x_i)\equiv z_i\pmod B\ \forall i\}.
```

We require $`\sum_{t=0}^H M_{z,t} w_t=1`$ for every z. This condition permits carries. For fixed integer targets y, process the least significant level first and pass $`(y_i-L(x_i))/B`$ to the next level. Given each lower lift, the next weight sum is one by the same identity. After the last level allow the remaining high integers as in Zhang's top ball. Enlarging its bounds to account for the chosen lifts costs at most a polynomial in B, k, h and H since $`|L(x_i)|\le B\sqrt{kH}`$ for the lifts here. Negating the digits preserves the weights. There is no shared unit choice.

### Full symmetry

Set $`k=(B-1)/2`$ and take $`c_j=j`$. Each unit modulo B acts on this list by a signed permutation. Thus the one-block generating polynomial for counts through degree h depends only on whether the residue is zero. Call the two polynomials U and V. We have

```math
U=1+O(X^2),\qquad V=X+O(X^2).
```

Indeed the norm-one vectors are the signed basis vectors, mapping bijectively to the nonzero residues. A row with exactly m nonzero coordinates has polynomial $`U^{h-m}V^m`$ modulo $`X^{h+1}`$. Its first nonzero coefficient is one at m. Solving in descending order of m gives unique integer weights through h. Explicitly put $`w_h=1`$ and subtract the contributions of all higher degrees from one at each preceding step. The truncated counts are bounded by $`(1+2\lfloor\sqrt h\rfloor)^{kh}`$ and triangular substitution takes at most h rounds, so the weights have polynomial bit length in B and h.

A target with all h residues nonzero needs at least one nonzero entry per block, hence $`H\ge h`$. Moreover equality forces every nonzero scalar residue to occur at norm one. There are only $`2k`$ such vectors per block. Therefore $`2k\ge B-1`$ is **necessary** at the optimal cutoff, even without any symmetry hypothesis. This argument only covers separate blocks and this norm.

### Fixed-width rotations

For prime $`B\equiv1\bmod 2k`$ and k a power of two, choose an element a of order $`2k`$ and lifts of $`1,a,\ldots,a^{k-1}`$ modulo B. Multiplication by a rotates the block with one sign flip. There are at most $`1+(B-1)/(2k)`$ different one-block rows. Convolve the truncated rows for each multiset of h classes. Identical truncated rows are safe to merge. This enumerates every possible target row, including zeros. The number of rows alone does not bound the first degree at which their span contains the required functional.

[The verifier](rotating_shells.py) checks matching upper and lower certificates over the integers. At the reported cutoff the matrix times the cleared weights is a nonzero constant. With the last column removed it constructs a left null vector whose entries sum to a nonzero integer. This rules out any smaller cutoff for that specific digit map over the rationals. Coefficients and denominator bit lengths depend on the solution selected.

| B | h | Minimum H, k=2 | k=4 | k=8 |
|---:|---:|---:|---:|---:|
| 17 | 2 | 10 | 5 | 2 |
| 17 | 3 | 31 | 9 | 3 |
| 17 | 4 | 47 | 14 | 4 |
| 41 | 2 | 42 | 20 | |
| 73 | 2 | 128 | 54 | |
| 89 | 2 | 196 | 77 | |
| 257 | 2 | | | 152 |

Blank cells were not tested. For the k=2 comparisons, a squares to minus one modulo B. Only the B=17 row uses the literal radix $`a^2+1`$ among the displayed k=2 rows. These are matched comparisons of digit maps, not new choices for Zhang's scalar search radix.

At $`B=17,k=4,h=2`$ the lifts are $`(1,2,4,8)`$. One weight vector is $`(-4,7,0,3,0,1)/12`$. The independent two-level test retains the actual lower lift and enumerates all $`17^4=83,521`$ targets modulo $`17^2`$ in two coordinates. Every cleared sum is 144. The earlier shared-unit obstruction used a different map.

## Cost audit

At one level the table length is $`H+1`$, but the lattice dimension contributed by that level is $`kh`$. At B=17 and h=3, replacing k=2 by k=4 cuts the table from 32 to 10 entries while increasing dimension from 6 to 12. At B=257 and h=12 the full-symmetry example needs 1,536 variables for just one level.

In the proposed CM clock, $`\log_2 B=\Theta(\sqrt n)`$ and $`g=\Theta(\sqrt{\log n})`$. Full symmetry already requires exponentially many variables in $`\sqrt n`$ in a single nonempty block. Substituting that dimension in the source Gaussian cost guarantee loses the desired bound. Choosing a much smaller radix cannot fix the direct implementation. To represent a range of size Y, each active angle needs at least $`\log Y/\log B`$ levels up to rounding. Since $`(B-1)/\log B`$ is bounded below for odd B, this costs at least order $`\log Y`$ variables per such angle. For order d angles of that size this is order n or more, outside the $`O(\sqrt n)`$ dimension budget. This is a limitation of the cost guarantee, not a time lower bound for all implementations.

For fixed k the dimension remains acceptable. To obtain the proposed $`Y^3`$ frequency target by a uniform table bound over $`2g`$ levels, a sufficient goal is $`H+1\le B^{3/2+o(1)}`$ uniformly over the growing number of coordinates, with the other costs preserved. The finite certificates do not establish this scaling. For example $`B=17,k=4,h=16`$ already needs H=146. A factor-of-two reduction in each table only saves $`2^{2g}`$ overall, absorbed in the existing overhead.

A second obstacle applies to any **integral positive-definite lattice symmetry** implementing scalar multiplication on a nonzero linear residue map modulo a prime B. If its scalar has multiplicative order m, the rank k must satisfy $`k\ge\varphi(m)`$. Indeed the integral isometry has finite order (each column has bounded norm and only finitely many choices), so its rational characteristic polynomial factors into cyclotomic polynomials. The residue map is a left eigenvector modulo B. Some factor of index t thus vanishes on the scalar, implying $`m\mid t`$ since that factor divides $`X^t-1`$. Hence $`k\ge\varphi(t)\ge\varphi(m)`$. In particular $`m\le 2k^2`$ by the prime-power product formula for the totient. This limits gains based solely on growing a scalar orbit at fixed dimension. It leaves open alternative identities with cancellations across shells.

## Reproduce

Run `python -B rotating_shells.py --extended` with Python 3.10+ and SymPy. Omitting `--extended` skips the slow h=16, k=4 certificate. See [the recorded run](rotating_shells_output.txt). Tests use finite enumeration and exact linear algebra. They do not execute the full ECDLP evaluator.
