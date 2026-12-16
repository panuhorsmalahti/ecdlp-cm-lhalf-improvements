# Two carries for aligned quotient slopes

This extends [joint quadratic sums](JOINT_QUADRATIC.md) to multi-digit signed comparisons. The change is to use unique balanced digits and to choose the slope grid independently of the precise truncation order. The result is a local evaluator for arbitrary digitwise quadratic phases with a cost depending on their cross terms. No curve hypothesis is needed for this counting result. **There is no established improvement to the ECDLP constant on either CM family.**

## Align the slope grid

Use the quotient notation of [Zhang v1](https://github.com/kzoacn/math/releases/tag/ec-dlog-sqrt12-v1), in particular `tate.tex` and `shells.tex`. Let $`K\ge1`$ be the desired integral truncation order and $`B\ge3`$ an odd radix. Choose $`G`$ minimal with $`B^{2G}\ge4K`$ and write $`U=B^G`$. Thus $`2\sqrt K\le U<2B\sqrt K`$. For the [conditional CM parameters](RANK4_REDUCTION.md), $`K\le D_*Y^2`$ and $`B\le D_*`$, so $`U\le D_*Y`$. This changes only the slope grid. Keep the original truncation order.

Between $`H_0=\mathbf1_{\nu\ge0}`$ and $`H_\infty=\mathbf1_{k<0}`$ insert

```math
F_j=\mathbf1_{2\nu\ge B^{2j-2G}(2k+1)}
   =\mathbf1_{B^{2(G-j)}\nu>k},\qquad 0\le j\le G.
```

The strict comparison includes the half-unit offset exactly. Differences telescope to the original signed factor. For fixed $`k`$ they all have the same weak sign. On nonzero support with $`\nu\ne0`$ the exponent obeys

```math
K\ge T_l+T_{\nu+1}+\nu k
=T_l+\nu^2/2+\nu(k+1/2)\ge |\nu|\,|k+1/2|.
```

* On $`H_0-F_0`$ a nonzero $`\nu`$ would imply $`\nu^2\le K/U^2\le1/4`$. Retain the original pairing for $`\nu=0`$. Its surviving indices are $`l=-a,\ a\ge0,\ 0\le k<b(2a+1)`$. The evaluator below leaves this separate part to the source procedure.
* For $`F_j-F_{j+1}`$ the ratio $`|\nu|/|k+1/2|`$ lies between $`B^{2j}/U^2`$ and $`B^{2j+2}/U^2`$. Hence $`|\nu|\le B^{j+1}/2`$ and $`|k+1/2|\le B^{2G-j}/2`$.
* For $`F_G-H_\infty`$ the ratio is at least one, so $`|k+1/2|\le\sqrt K`$ and $`|\nu|\le\sqrt{2K}`$.

Consequently $`u=j+1`$ balanced digits for $`\nu`$ and $`v=2G-j+1`$ for $`k`$ suffice in every middle or last band, including negative endpoints. Use the same rectangular box on both sides of each difference. Points outside its signed support then cancel. Within the box $`|\nu k|\le B^2U^2/4`$ and $`\nu^2\le B^2U^2/4`$. These are degree bounds before any claim about evaluating an entire node.

## Transfer across digits

For shift $`s=2(G-j)`$ compare $`B^s\nu-k-1\ge0`$. Pad missing digits by zero. Read aligned digit pairs $`(x,y)`$ from low to high starting at $`c=-1`$ and replace

```math
c\gets\left\lfloor(c+x-y)/B\right\rfloor.
```

This is the floor of the processed difference, including the initial offset, divided by the next place value. Since $`|x-y|\le B-1`$, only $`-1,0`$ occur. Accept exactly zero. For $`H_\infty`$ suppress the first digit in the comparison while retaining it in the phase.

Use period $`P=2M`$ for phase modulus $`M`$, retaining the phase and the vector of linear effects on pending and external variables as in the previous note. This permits independent mixed coefficients on different digit pairs. In `lifting.tex` large coefficient powers are absorbed into separate bases. Assuming that all of them still act as powers of one base after auxiliary reduction would need separate justification.

For each residue pair the allowed digits are $`x=a+iP,\ y=b+jP`$ for zero-based indices of lengths $`n,m`$. A missing digit is a singleton. The number of transitions to zero is

```math
\sum_{i=0}^{n-1}\min(m,\max(0,t+i)),\qquad
t=1+\lfloor(a-b+c)/P\rfloor.
```

Subtract the positive ramp starting at $`t-m`$ from the one starting at $`t`$. Each ramp is a difference of triangular numbers. The other transition gets the complement. This removes any explicit scan of the radix, though the residue loop can still be expensive for large $`M`$.

With maximum cut image size $`W`$ the natural order has at most $`2MW`$ states per layer. Each state visits $`O(M^2)`$ transitions. Vector updates and integer counting cost polynomial factors in the digit count, external dimension and input bit lengths. The bound is for one comparison. No shell tables are needed for these unique digits.

## Changing the order

For equal-length unshifted strict comparisons one can process paired positions in any order. Keep the signed index (one-based) of the highest unequal position seen, or zero for a tie. Lower digits cannot reverse a difference at a higher position. Split equality out of the nonnegative transition by counting identical digits with the prescribed residues. The comparison now has at most $`2u+1`$ states.

Consider the synthetic mixed phase $`\sum_{i+j=2m-1}\nu_i k_j`$ on two strings of length $`2m`$. Its coefficients depend only on the sum of positions. For $`B\ge M`$ the first $`m`$ natural pairs reach every one of $`M^{2m}`$ effects, since each digit has a distinct future partner. Processing positions $`0,2m-1,1,2m-2,\ldots`$ closes both interactions after each pair of positions. At most $`M^2`$ effects remain. This is a special coefficient pattern, with no assertion that a particular auxiliary prime produces it.

## Evidence and remaining cost

Run `python -B aligned_cones.py` with Python 3.10+ and assertions enabled. [Recorded output](aligned_cones_output.txt) includes 176 direct comparisons, nine signed bands, 2,351 support samples and three large-radix checks by central symmetry. At eight digits per coordinate the reordered anti-diagonal test reduced the peak from 6,561 effects to nine with identical output. These counts exclude the comparison state and accumulated phase.

For the conditional CM clock, polynomial dependence on $`M\le D_*`$ is acceptable for one slot. A cut exposing many independent external scalar effects could still have width $`M^{\Theta(G)}`$ or larger, and multiple slots share scalar variables. The next question is whether the actual absorbed coefficient arrays admit a small joint image or another way to sum those external effects. Replacing the source low tables in the full bound requires controlling this cost together with the scalar sphere, the paired first part, all other slots, interpolation and storage. The tests do not establish that replacement.
