"""Exact rational checks for Gaussian smoothing across a radix carry."""
from fractions import Fraction
from math import gcd
from itertools import product


def masses(cutoff,base):
    # q^(v^2), q=(base-1)/base. Multiply through by base^(cutoff^2).
    # Starting at the endpoint, step toward the origin by odd differences.
    w = [0]*(cutoff+1)
    w[cutoff] = (base-1)**(cutoff*cutoff)
    for i in range(cutoff,0,-1):
        a,b = divmod(w[i],(base-1)**(2*i-1))
        assert not b
        w[i-1] = a*base**(2*i-1)
    return w


def check_smoothing():
    B,p,a = 5,17,2
    ell = 19
    split = pow(a,B,p)
    ratio = pow(a,B,ell)*pow(split,-1,ell)%ell
    assert split==15 and ratio==11 and pow(ratio,3,ell)==1
    print("cutoff base residue bits (lower bound) coherent split")
    for N,b in ((36,36),(60,72),(90,144),(120,216)):
        w = masses(N,b)
        total = w[0]+2*sum(w[1:])
        buckets = [0]*B
        sums = [[0]*B for _ in range(2)]
        for v in range(-N,N+1):
            y = v%B
            z = (y-v)//B
            buckets[y] += w[abs(v)]
            for j,A in enumerate((a**B,split)):
                sums[j][y] += w[abs(v)]*(pow(a,v,ell)*pow(A,z,ell)%ell)
        gap = max(abs(B*t-total) for t in buckets)
        bits = (total//gap).bit_length()-1
        assert bits>=12
        vals = [[Fraction(B*t,total) for t in row] for row in sums]
        for y in range(B):
            assert abs(vals[0][y]-pow(a,y,ell)) < Fraction(1,4)
        assert abs(vals[1][0]-1)>Fraction(1,4)
        print(N,b,bits,*(round(float(row[0]),8) for row in vals))
    assert abs(vals[1][0]-Fraction(19,3)) < Fraction(1,100)
    print("limiting orbit:",[pow(ratio,i,ell) for i in range(3)])


def check_two_digits():
    # The source digit map v+2w modulo 5. Convolve by residue and orbit power.
    B,ell = 5,19
    w = masses(90,144)
    bins = [0]*15
    for v in range(-90,91):
        bins[v%15] += w[abs(v)]
    total = sum(bins)**2
    mass,split = [0]*B,[0]*B
    for v,a in enumerate(bins):
        for u,b in enumerate(bins):
            y = (v+2*u)%B
            z = (y-v-2*u)//B
            mass[y] += a*b
            split[y] += a*b*(pow(2,v+2*u,ell)*pow(15,z,ell)%ell)
    gap = max(abs(B*t-total) for t in mass)
    bits = (total//gap).bit_length()-1
    assert bits>=100
    value = Fraction(B*split[0],total)
    assert abs(value-Fraction(19,3)) < Fraction(1,100000)
    print("two digits: residue bits, split value",bits,round(float(value),10))


def check_carries():
    # Exhaust residues for one input base and two more digit levels.
    B,ell = 3,11
    counts = []
    for a in range(1,ell):
        answers = []
        for b,c in product(range(1,ell),repeat=2):
            def value(v):
                return pow(a,v[0],ell)*pow(b,v[1],ell)*pow(c,v[2],ell)%ell
            coherent = all(value(v)==value((0,0,0)) for v in [(B,-1,0),(0,B,-1)])
            if coherent:
                answers.append((b,c))
                for v in product(range(-2,3),repeat=3):
                    assert value(v)==pow(a,v[0]+B*v[1]+B*B*v[2],ell)
        assert answers==[(pow(a,B,ell),pow(a,B*B,ell))]
        counts.append(len(answers))
    print("coherent triples / all:",sum(counts),"/",(ell-1)**3)
    # A joint CRT modulus large enough for each difference cannot hide a defect.
    u = [pow(2,5**i,17) for i in range(5)]
    differences = [a**5-b for a,b in zip(u,u[1:])]
    assert all(v%17==0 for v in differences)
    common = 0
    for v in differences:
        common = gcd(common,v)
    assert common==17
    print("split bases, gcd of carry defects:",u,common)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_smoothing()
    check_two_digits()
    check_carries()
