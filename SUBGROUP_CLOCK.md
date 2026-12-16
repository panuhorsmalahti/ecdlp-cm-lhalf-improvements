# Can the CM clock beat sqrt(6)?

Research draft based on [the conditional rank-four reduction](RANK4_REDUCTION.md), [Zhang v1](https://github.com/kzoacn/math/releases/tag/ec-dlog-sqrt12-v1), and the [earlier Chai and Fan construction](https://github.com/raullenchai/open-research/blob/48bc2113690b76d8c83e9da44a8091b5ab44fcdf/secp256k1-lhalf/paper/secp256k1_lhalf_short_note.pdf). The field has prime size p. Write r for subgroup order. These are asymptotic upper-bound calculations. Neither the work estimates nor the conditional reduction have been independently validated.

## A shorter annihilator for a promised subgroup

Assume one of the ordinary prime-field families with j equal to 0 or 1728. Suppose a prime $`r>3`$ distinct from p is supplied, $`r\mid\#E(\mathbb F_p)`$ and $`r^2\nmid\#E(\mathbb F_p)`$. Require P of order r. Reject Q outside the r-torsion using one multiplication by r. The rational r-torsion is then cyclic of order r by the group order hypothesis. No factorization of the cofactor is needed.

In the Eisenstein or Gaussian ring of Section 2 of the note, compute

```math
\gamma=\gcd(r,\pi_p-1)=u+v\phi .
```

Both rings admit Euclidean division by rounding the two coefficients of the quotient independently. The norm of the rounding error is at most 3/4 or 1/2 respectively, so this takes polynomial bit time. The kernel of the gcd on geometric points is exactly the intersection of the two kernels. One inclusion follows by divisibility and the other by Bezout. That intersection is the rational r-torsion. Since the gcd divides r it is separable, hence its degree and CM norm equal r. In particular

```math
u^2-euv+v^2=r,\qquad
\sqrt{r/(2+e)}\le \max(|u|,|v|)\le\sqrt{2r},
```

where e is one for Eisenstein and zero for Gaussian. The upper bound follows from the minimum eigenvalue of the norm form. The gcd may be multiplied by a unit.

Replace the endpoint by $`uI+vJ`$. All four columns are killed because the subgroup is stable under the rational automorphism. At a hit the local parameter ratio now has value $`u+v\beta\ne0`$ by separability. At the identically zero index the signed telescope gives $`(u+v\beta)W_{2e_1}`$. Prefixes are still endomorphisms applied to the same sum point. The support argument therefore carries over. If the full rational r-torsion has rank two the gcd has norm $`r^2`$ instead, and this saving need not hold.

## Two normalizations

Suppose $`r=p^{\delta+o(1)}`$ for fixed $`0<\delta\le1`$. Keep Zhang's field parameter $`n=3+\lceil\log_2 p\rceil`$. With $`d\sim\alpha\sqrt{n/\log_2 n}`$ and the same radix construction, the quotient count per term is at most $`(\delta/2+o(1))d+O(1)`$. All height and dimension estimates still hold. Use the original searchable digit length, with centers determined by r. The order is already given. Conditional on the reduction, the two normalized clock terms are

```math
\max\left(\frac{10}{\alpha},\frac6\alpha+\frac{\delta\alpha}4\right).
```

At $`\alpha=\sqrt{24/\delta}`$ the second term is minimal and dominates. Equivalently one can choose d by the integer rule of Section 4 with the numerator multiplied by the ratio of field to subgroup bit lengths. This gives

```math
L_p[1/2,\sqrt{6\delta}]=L_r[1/2,\sqrt6]
```

at the level of leading constants. For example $`\delta=1/2`$ gives $`\sqrt3`$ in the field normalization. This is a promise on a family, with no assertion of its density. The subgroup-normalized constant is unchanged. For secp256k1-sized full-order families the saving disappears.

## Why changing the annihilator alone stalls

Any nonzero CM element killing P has norm divisible by r, since composition with its conjugate acts by the norm. This lower bound does not require the exact-divisibility hypothesis. For a signed pure-step chain of t steps, let h be the maximum number of positive scalar factors of size at most Y in any step, counting repetitions and ignoring signs. Each coefficient of the endpoint has magnitude at most $`tY^h`$. Thus

```math
h\log Y\ge \tfrac12\log r-\log t-\tfrac12\log(2+e).
```

For $`t=p^{o(1)}`$ and $`r=p^{1+o(1)}`$ this forces at least $`(1/2-o(1))d`$ factors in some term of this representation. This constrains shortening via unit rotations, reordered steps or alternate CM endpoints. It is not a time lower bound or a restriction on algorithms that combine or cancel terms.

## Trying to reduce the frequency exponent

If frequency work per node were $`D_*Y^f`$ and all other costs were unchanged, the full-size clock would be

```math
\min_{\alpha>0}\max\left(\frac{10}{\alpha},\frac{2+f}{\alpha}+\frac{\alpha}{4}\right).
```

The minimizer has $`\alpha^2=\max(4(2+f),4(8-f))`$. At f=3 this gives $`\sqrt5`$. At f=2 the outer scan term becomes active and the constant is $`10/\sqrt{24}`$. These are targets only.

The [previous orbit study](https://github.com/panuhorsmalahti/ecdlp-lhalf-research-notes/blob/main/C11_ORBIT_SHELL_OPTION.md) tried a unit average to shorten each radial table. Independent unit enumeration can consume the saving. A different possibility is sharing one unit across two consecutive levels with the carry included. At radix R an orbit table of length roughly R and one common unit per two levels would cost roughly $`R^3`$ per pair instead of $`R^4`$ before accounting for any joint-weight implementation. Over g pairs this suggests f=3.

### Exact two-level test

Take $`R=17`$, three coordinates and digit vectors $`x=v+4w`$ with cost $`j=\|v\|^2+\|w\|^2\le H`$. At both H=12 and H=27 a single-level sum over units 1 through 16 admits weights depending only on j that assign weight one to every residue. For two levels, for each target $`y\bmod 17^2`$ in three coordinates, count all representations

```math
y\equiv u(x+17z)\pmod{17^2},\qquad 1\le u\le16.
```

Here z is a second digit vector of cost k. Fix the displayed integer representatives for u. Let the row $`M_y(j,k)`$ count representations with those costs. For $`y=a+17b`$ the test first enumerates x with $`ux\equiv a\bmod17`$ and uses
$`z\equiv u^{-1}(b-(ux-a)/17)\bmod17`$.
Thus the low digit's carry is retained.

The test allows an arbitrary common rational weight per pair of costs. A normalized left null vector with $`\lambda^TM=0`$ and $`\lambda^T\mathbf1=1`$ rules out even these weights for the selected targets. At H=12 the test finds a contradiction supported on 105 targets among 153 selected rows. At the full orbit cutoff H=3(17+1)/2=27, 680 targets among 744 selected rows suffice for a contradiction with all 784 joint coefficients allowed. Modular elimination only chooses rows. The contradiction is verified exactly over the rationals. A finite counterexample applies to this identity and these parameters, not to all radix choices, unit lifts or asymptotic approaches.

## Reproduction

- Run `python verify_subgroup_clock.py` with assertions enabled. Trial point enumeration and point selection are fixture generation only. The test visits both families for primes 17 through 401 with the indicated models and eligible prime divisors from 13 through 99. At toy radix 3 it compares chain depths and exercises the shortened gates. The depth comparison is illustrative and depends on unit choices. The two fixtures use y^2=x^3+x and y^2=x^3+7. Of 35 eligible pairs, 27 had shorter chains and all 189 checks on those pairs passed.
- Run `python verify_shared_unit.py` with NumPy and SymPy. The script constructs the one-level weights and checks the exact two-level obstruction. For the larger run add `--cutoff 27` and install `python-flint` (tested with 0.9.0) for the rational solve.
