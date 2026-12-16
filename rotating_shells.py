"""Exact pointwise shell certificates. Python 3.10+, SymPy."""
from itertools import combinations_with_replacement, product
from math import isqrt, comb
from sympy import Matrix, ZZ
from sympy.polys.matrices import DomainMatrix


def digit_rows(B, k, H):
    # Multiplication by a is a signed cyclic permutation of the k digits.
    a = next(x for x in range(2, B) if pow(x, k, B) == B-1)
    assert k >= 2 and k & (k-1) == 0
    assert sum(pow(a, 2*i, B) for i in range(k)) % B == 0
    rows = [[0]*(H+1) for _ in range(B)]
    rows[0][0] = 1
    for i in range(k):
        out = [[0]*(H+1) for _ in range(B)]
        r = isqrt(H)
        for t in range(-r, r+1):
            delta, start = t*pow(a, i, B), t*t
            for z, row in enumerate(rows):
                target = out[(z+delta) % B]
                for j in range(H+1-start):
                    target[start+j] += row[j]
        rows = out
    assert all(rows[z] == rows[a*z % B] for z in range(B))
    if B == 17 and k <= 4 and H <= 12:
        direct = [[0]*(H+1) for _ in range(B)]
        for x in product(range(-isqrt(H), isqrt(H)+1), repeat=k):
            j = sum(t*t for t in x)
            if j <= H:
                direct[sum(t*a**i for i,t in enumerate(x)) % B][j] += 1
        assert rows == direct
    return a, sorted(set(map(tuple, rows)))


def times(x, y, H):
    result = [0]*(H+1)
    for i, t in enumerate(x):
        if t:
            for j in range(H-i+1):
                result[i+j] += t*y[j]
    return result


def echelon(A):
    return DomainMatrix.from_Matrix(A).convert_to(ZZ).to_dense().rref_den()


def certificate(B, k, h, H):
    a, digits = digit_rows(B, k, H)
    rows = []
    for factors in combinations_with_replacement(digits, h):
        row = factors[0]
        for factor in factors[1:]:
            row = times(row, factor, H)
        rows.append(row)
    M = Matrix(rows)
    ones = Matrix.ones(M.rows, 1)
    reduced, den, pivots = echelon(M.row_join(ones))
    if M.cols in pivots:
        return None
    w = Matrix.zeros(M.cols, 1)
    R = reduced.to_Matrix()
    for i, col in enumerate(pivots):
        w[col] = R[i,-1]
    assert M*w == ones*int(den)
    cutoff = max(j for j in pivots if w[j])
    # Certify impossibility at cutoff-1 using a normalized left witness.
    constraints = M[:, :cutoff].row_join(ones).T
    target = Matrix.eye(cutoff+1)[:, -1]
    reduced, divisor, pivots = echelon(constraints.row_join(target))
    assert constraints.cols not in pivots
    dual = Matrix.zeros(M.rows, 1)
    R = reduced.to_Matrix()
    for i, col in enumerate(pivots):
        dual[col] = R[i,-1]
    assert constraints*dual == target*int(divisor)
    return a, M.rows, cutoff, sum(bool(x) for x in w), int(den).bit_length(), list(map(int, w[:cutoff+1])), int(den)


def test(B, k, h):
    H = max(8, comb((B-1)//(2*k)+h, h))
    while H <= 300:
        result = certificate(B, k, h, H)
        if result is not None:
            print(B, k, h, *result[:5], flush=True)
            return result
        H *= 2
    raise ValueError((B, k, h, H))


def carry_check():
    """Independent two-level enumeration including the signed carry."""
    from collections import Counter
    B, k, h = 17, 4, 2
    a, _, H, _, _, w, den = test(B, k, h)
    weights = Counter()

    def visit(prefix, cost):
        if len(prefix) == k*h:
            digit = tuple(sum(prefix[i*k+j]*a**j for j in range(k)) for i in range(h))
            weights[digit] += w[cost]
            return
        r = isqrt(H-cost)
        for t in range(-r, r+1):
            visit(prefix+(t,), cost+t*t)

    visit((), 0)
    upper = Counter()
    for (x,y), v in weights.items():
        upper[x%B, y%B] += v
    assert len(upper) == B**2 and set(upper.values()) == {den}
    # Enumerate upper digit residues, retaining the actual lower lift.
    combined = Counter()
    for (x,y), v in weights.items():
        for (u,t), c in upper.items():
            combined[(x+B*u) % (B*B), (y+B*t) % (B*B)] += v*c
    assert len(combined) == B**4 and set(combined.values()) == {den**2}
    print('Two levels:', len(combined), 'targets, cleared total per target:', den**2)
    print('Weights at H=5:', w, '/', den)


def full_orbit(B, h):
    """Check the triangular argument with all signed nonzero residue pairs."""
    # The canonical lifts 1,...,(B-1)/2 avoid a primitive-root search.
    rows = [[0]*(h+1) for _ in range(B)]
    rows[0][0] = 1
    for a in range(1, (B+1)//2):
        out = [[0]*(h+1) for _ in range(B)]
        for t in range(-isqrt(h), isqrt(h)+1):
            for z, row in enumerate(rows):
                for i in range(h+1-t*t):
                    out[(z+a*t)%B][i+t*t] += row[i]
        rows = out
    assert all(r == rows[1] for r in rows[1:])
    w = [0]*(h+1)
    for count in reversed(range(h+1)):
        f = [1]+[0]*h
        for i in range(h):
            f = times(f, rows[int(i<count)], h)
        assert not any(f[:count]) and f[count] == 1
        w[count] = 1-sum(x*y for x,y in zip(f,w))
        assert sum(x*y for x,y in zip(f,w)) == 1
    print('Transitive shell: B, k, h, H, maximum weight bits:',
          B, B//2, h, h, max(abs(x).bit_length() for x in w))


if __name__ == '__main__':
    from sys import argv
    if not __debug__:
        raise RuntimeError('Enable assertions')
    print('B k h root rows minimum_H nonzero_weights denominator_bits')
    carry_check()
    for B in (17, 41, 73, 89):
        test(B, 2, 2)
        if B != 17:
            test(B, 4, 2)
        if B <= 73:
            test(B, 4, 3)
    for B in (17, 97, 193, 241, 257):
        test(B, 8, 2)
    for k,h in [(2,3),(2,4),(4,4),(4,8),(8,3),(8,4),(8,8),(8,16)]:
        test(17, k, h)
    if '--extended' in argv:
        test(17, 4, 16)
    for B in (17, 41, 97, 257):
        full_orbit(B, 12)
