"""Exact CM subgroup annihilator and finite gate tests. Python 3.9+."""
from math import isqrt, sqrt
from audit_independent import (Curve, affine_points, build_steps, cm_coeffs_j0,
                               cm_coeffs_j1728, ec_mul, gate, make_MJ)


def norm(z, e):
    x, y = z
    return x*x - e*x*y + y*y


def mul(z, w, e):
    x, y = z
    u, v = w
    return x*u - y*v, x*v + y*u - e*y*v


def cm_gcd(z, w, e):
    """e=0 for Gaussian and e=1 for Eisenstein integers."""
    while w != (0, 0):
        x, y = w
        n = norm(w, e)
        a, b = mul(z, (x-e*y, -y), e)
        q = ((2*a+n)//(2*n), (2*b+n)//(2*n))
        u, v = mul(q, w, e)
        z, w = w, (z[0]-u, z[1]-v)
        assert 4*norm(w, e) <= 3*n
    # Unit rotations leave the kernel unchanged.
    orbit = [z]
    for _ in range(5 if e else 3):
        orbit.append(mul(orbit[-1], (0, 1), e))
    return min(orbit, key=lambda t: max(map(abs, t)))


def prime(x):
    return x > 1 and all(x % d for d in range(2, isqrt(x)+1))


def depth(z, radix):
    steps, _ = build_steps(*z, radix)
    return max(j + 1 for _, _, j in steps)


def test_field(p, e):
    a, b = (0, 7) if e else (1, 0)
    curve = Curve(p, a, b, 'j0' if e else 'j1728')
    points = affine_points(p, a, b)
    order = len(points)+1
    cm = cm_coeffs_j0 if e else cm_coeffs_j1728
    A, B = cm(p, p+1-order, curve.diff)
    full = (A-1, B)
    assert norm(full, e) == order
    for r in range(13, min(p, 100)):
        if not prime(r) or order % r or order % (r*r) == 0:
            continue
        small = cm_gcd((r, 0), full, e)
        assert norm(small, e) == r
        assert (small[0]+small[1]*curve.diff) % p
        assert depth(small, 3) <= depth(full, 3)
        if depth(small, 3) == depth(full, 3):
            yield 1, 0, 0
            continue
        P = next(T for T in points if ec_mul(r, T, p, a) is None)
        for k in range(2, r):
            Q = ec_mul(k, P, p, a)
            curve.pts = [P, curve.phi(P), Q, curve.phi(Q)]
            if len({T[0] for T in curve.pts}) == 4:
                break
        else:
            raise AssertionError("no admissible target")
        curve.Wcache.clear()
        assert all(curve.pointR(curve.Tvec(small, v)) is None
                   for v in [(1,0,0,0), (0,1,0,0), (0,0,1,0), (0,0,0,1)])
        M, *_ = make_MJ(curve)
        steps, prefs = build_steps(*small, 3)
        # Keep the determinant oracle bounded. Each test includes a hit.
        for i in range(-2, k+3):
            value = gate(curve, steps, prefs, M, (i,0,-1,0), 3)[0]
            assert bool(value) == ((i-k) % r == 0)
        yield 1, 1, k+5


def main():
    for e in (0, 1):
        stats = [row for p in range(17, 402) if prime(p) and p % (3 if e else 4) == 1
                 for row in test_field(p, e)]
        counts = tuple(map(sum, zip(*stats)))
        assert counts[1] > 0
        print('j', 0 if e else 1728, 'eligible, shorter radix-3 chains, gate checks:', counts)
    # Exact negative control: a rational full 7-torsion group at p=43.
    pts = affine_points(43, 0, 3)
    assert len(pts) == 48 and all(ec_mul(7, T, 43, 0) is None for T in pts)
    assert norm(cm_gcd((7, 0), (-7, -7), 1), 1) == 49
    for f in (4, 3.5, 3, 2):
        alpha = sqrt(max(4*(2+f), 4*(8-f)))
        c = max(10/alpha, (2+f)/alpha+alpha/4)
        print(f'frequency exponent {f:g}, conditional full-size constant {c:.6f}')


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError("Enable assertions")
    main()
