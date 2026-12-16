"""Two consecutive levels, one shared unit. Requires NumPy and SymPy."""
from itertools import product
import argparse
from functools import lru_cache
from math import isqrt
import sympy as sp
from random import Random
import numpy as np

A, B = 4, 17
H = 12
if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--cutoff', type=int, choices=[12, 27], default=12)
    H = parser.parse_args().cutoff
D = H+1
P = 65537
tuples = list(product(range(B), repeat=3))
index = {x:i for i,x in enumerate(tuples)}
shell = np.zeros((len(tuples), D), dtype=np.int64)
first = [[] for _ in tuples]


def fill(prefix=(), weight=0):
    if len(prefix) == 3:
        i = index[tuple(x % B for x in prefix)]
        first[i].append((prefix, weight))
        shell[i, weight] += 1
        return
    r = isqrt(H-weight)
    for v in range(-r, r+1):
        for w in range(-r, r+1):
            t = weight+v*v+w*w
            if t <= H:
                fill(prefix+(v+A*w,), t)


@lru_cache(None)
def kernels(low):
    # y = low+B*high = unit*(x+B*z) mod B^2, so the carry is exact.
    for_unit = []
    for u in range(1, B):
        inv = pow(u, -1, B)
        key = tuple(a*inv % B for a in low)
        for x, j in first[index[key]]:
            carry = tuple((u*t-a)//B for t,a in zip(x, low))
            for_unit.append((inv, carry, j))
    return for_unit


def row(low, high):
    m = np.zeros((D, D), dtype=np.int64)
    for inv, carry, j in kernels(low):
        key = tuple((a-c)*inv % B for a,c in zip(high, carry))
        m[j] += shell[index[key]]
    return m.ravel()


def modular_pivots(mat):
    a = mat.copy() % P
    i = 0
    pivots=[]
    for j in range(a.shape[1]):
        nz = np.flatnonzero(a[i:, j])
        if not len(nz):
            continue
        a[[i, i+nz[0]]] = a[[i+nz[0], i]]
        pivot = a[i, j:] * pow(int(a[i,j]), -1, P) % P
        sub = a[i+1:, j:]
        sub[:] = (sub - sub[:, :1]*pivot) % P
        pivots.append(j)
        i += 1
    return pivots


def main():
    fill()
    orbit = sum(shell[[index[tuple(u*t % B for t in x)] for x in tuples]]
                for u in range(1, B))
    distinct = sp.Matrix(np.unique(orbit, axis=0).tolist())
    weights, free = distinct.gauss_jordan_solve(sp.ones(distinct.rows, 1))
    w = weights.subs({v:0 for v in free})
    assert distinct*w == sp.ones(distinct.rows, 1)
    print('Single-level weights for unit sum:', list(w))
    rng = Random(4581)
    pairs = [((0,0,0) if i<40 else rng.choice(tuples),rng.choice(tuples)) for i in range(1200 if H == 12 else 1600)]
    rows = np.array([row(lo, hi) for lo,hi in pairs])
    aug = np.column_stack((rows, np.ones(len(rows), dtype=np.int64)))
    chosen = modular_pivots(aug.T)
    sample = sp.Matrix(rows[chosen].tolist())
    print('Rows selected by modular elimination:', len(chosen))
    if H == 27:
        # Project onto a square nonsingular minor for faster exact solving.
        # Verify the witness against every column of the original matrix.
        from flint import fmpz_mat
        m = aug[chosen]
        cols = modular_pivots(m)
        assert cols[-1] == D**2 and len(cols) == len(chosen)
        square = fmpz_mat(m[:, cols].T.tolist())
        rhs = fmpz_mat([[0]]*(len(cols)-1)+[[1]])
        solution = square.solve(rhs)
        candidates = [sp.Matrix([sp.Rational(str(solution[i,0])) for i in range(len(cols))])]
    else:
        candidates = sample.T.nullspace()
    for dual in candidates:
        if sum(dual):
            dual = dual / sum(dual)
            assert dual.T * sample == sp.zeros(1, D**2) and sum(dual) == 1
            print('Exact rational contradiction, supporting rows:', sum(x!=0 for x in dual))
            return
    raise AssertionError('no certificate')


if __name__ == '__main__':
    main()
