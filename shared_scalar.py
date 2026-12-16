"""Balanced cuts of the shifted mixed phase. Synthetic auxiliary bases only."""
from itertools import combinations, product
from math import comb, gcd, prod
from random import Random

from sympy import Matrix, ZZ
from sympy.matrices.normalforms import smith_normal_form


def kernel(A,M):
    if not A:
        return 1
    D = smith_normal_form(Matrix(A),domain=ZZ)
    return prod(gcd(int(t),M) for t in D.diagonal())


def minors(c,m,M):
    """Cache every square submatrix kernel, including the empty determinant."""
    out = {}
    for r in range(m+1):
        for I in combinations(range(m),r):
            for J in combinations(range(m),r):
                out[I,J] = kernel([[c[i+j] for j in J] for i in I],M)
    return out


def bounds(c,m,M,rng):
    ker = minors(c,m,M)
    scalar = [[0]*m for _ in range(m)]
    for i in range(m):
        for j in range(i):
            scalar[i][j] = scalar[j][i] = rng.randrange(M)
    smallest = M**m
    for (I,J),k in ker.items():
        Ic = tuple(i for i in range(m) if i not in I)
        Jc = tuple(j for j in range(m) if j not in J)
        # Processed scalars I, processed slots Jc. Future slots J, scalars Ic.
        cut = [[c[i+j] for j in J]+[scalar[i][t] for t in Ic] for i in I]
        cut += [[0]*len(J)+[c[t+j] for t in Ic] for j in Jc]
        full = kernel(cut,M)
        assert full <= k*ker[Ic,Jc]
        smallest = min(smallest,M**m//full)
    assert len(ker) == comb(2*m,m)
    return len(ker),max(ker.values()),smallest


def check_expectation():
    for M in (4,6,9,12):
        # Exhaust the three independent anti-diagonals for a 2 by 2 matrix.
        total = 0
        for a,b,c in product(range(M),repeat=3):
            total += sum((a*x+b*y)%M==0 and (b*x+c*y)%M==0
                         for x,y in product(range(M),repeat=2))
        expected = 0
        for x,y in product(range(M),repeat=2):
            expected += M*gcd(x,y,M)**2
        assert total == expected
        print("M, total kernel size, arrays:",M,total,M**3)


def generator(p):
    for g in range(2,p):
        if len({pow(g,i,p) for i in range(p-1)}) == p-1:
            return g
    raise ValueError("no generator")


def extract(m,g,p,rng):
    """Finite differences of the formal Laurent factor at artificial field values."""
    root = generator(p)
    logs = {pow(root,i,p):i for i in range(p-1)}
    base = [rng.randrange(1,p) for _ in range(g*(2*m-2)+1)]
    correction = [rng.randrange(2*t+2) for t in range(len(base))]
    U = rng.randrange(1,p)
    def value(x,k):
        result = 1
        for j,y in enumerate(k):
            arg = 1
            for i,z in enumerate(x):
                t = g*(i+j)
                arg = arg*pow(base[t],z,p)*pow(U,-z*correction[t],p)%p
            result = result*pow(arg,y,p)%p
        return result
    c = [logs[base[t]*pow(U,-correction[t],p)%p] for t in range(0,len(base),g)]
    for _ in range(4):
        x,k = [[rng.randrange(-5,6) for _ in range(m)] for _ in range(2)]
        for i,j in product(range(m),repeat=2):
            a,b = x.copy(),k.copy()
            a[i] += 1
            b[j] += 1
            ratio = value(a,b)*value(x,k)*pow(value(a,k)*value(x,b),-1,p)%p
            assert logs[ratio] == c[i+j]
    return c


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    check_expectation()
    rng = Random(2317)
    p = 1009
    M = p-1
    print("m, cuts, largest minor kernel, minimum full image, ambient")
    for m in range(2,7):
        c = extract(m,3,p,rng)
        print(m,*bounds(c,m,M,rng),M**m)
    # A geometric sequence has rank one, even over this composite ring.
    m = 5
    geom = [pow(5,i,M) for i in range(2*m-1)]
    result = bounds(geom,m,M,rng)
    assert result[2] == M
    print("Geometric control:",m,*result,M**m)


if __name__ == "__main__":
    main()
