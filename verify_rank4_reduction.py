"""Finite checks for RANK4_REDUCTION.md. Run with standard Python 3."""
from itertools import product
from audit_independent import Curve, C_regular, ec_mul


def shift(v, k):
    return (v[0] + k,) + v[1:]


def ward_evaluator(curve):
    """Fixed-rank evaluation, with an explicit stack for long indices."""
    cache = {}
    choices = {}
    p = curve.p

    def evaluate(index):
        stack = [index]
        while stack:
            v = stack.pop()
            if v in cache:
                continue
            if max(map(abs, v)) <= 6:
                cache[v] = curve.W(v)
                continue
            c = tuple(x % 2 for x in v)
            if c not in choices:
                b = c if curve.W(c) else shift(c, 2)
                choices[c] = b, pow(curve.W(b), -1, p)
            b, inverse = choices[c]
            u = tuple((x + y) // 2 for x, y in zip(v, b))
            w = tuple((x - y) // 2 for x, y in zip(v, b))
            children = shift(u, 1), shift(u, -1), w, shift(w, 1), shift(w, -1), u
            missing = [x for x in children if x not in cache]
            if missing:
                stack.append(v)
                stack.extend(missing)
                continue
            a, b1, c1, d, f, g = (cache[x] for x in children)
            cache[v] = (a*b1*c1**2 - d*f*g**2) * inverse % p
        return cache[index]

    return evaluate, choices


def check_family(p, a, b, kind, P):
    source = Curve(p, a, b, kind)
    Q = ec_mul(2, P, p, a)
    source.pts = [P, source.phi(P), Q, source.phi(Q)]
    assert len({point[0] for point in source.pts}) == 4
    W, choices = ward_evaluator(source)
    for parity in product(range(2), repeat=4):
        for k in (-16, 16):
            v = shift(parity, k)
            assert W(v) == source.W(v), v
    fallback = [c for c, (v, _) in choices.items() if any(c) and v != c]
    if p == 229:
        assert (0, 1, 1, 1) in fallback
    # Compare zero sets independently for indices beyond determinant scale.
    for i in range(13):
        v = (2**80 + i, -3**27, -1, 7)
        assert (W(v) == 0) == (source.pointR(v) is None)

    # Deliberately include a duplicate and a zero column.
    cols, pts, offsets = [], [], []
    raw = [(1,0,0,0), (1,0,0,0), (0,0,0,0), (0,0,1,0), (0,0,0,1)]
    for j, t in enumerate(raw, 1):
        for k in range(2*j):
            u = shift(t, k)
            point = source.pointR(u)
            if point and all(point[0] != prev[0] for prev in pts):
                cols.append(u)
                pts.append(point)
                offsets.append(k)
                break
        else:
            raise AssertionError("no shift")
    target = Curve(p, a, b, kind)
    target.pts = pts
    bases = [W(t) for t in cols]
    pairs = {(i,j): W(source.addv(cols[i], cols[j]))
             for j in range(len(cols)) for i in range(j)}
    assert all(bases) and all(pairs.values())
    def combine(columns, digits):
        return tuple(sum(t*v for t,v in zip(row,digits)) for row in zip(*columns))

    hits = 0
    for x in product((-1, 0, 1), repeat=len(raw)):
        z = shift(x, -sum(k*v for k,v in zip(offsets, x)))
        v = combine(raw, x)
        assert v == combine(cols, z)
        factor = 1
        for base, t in zip(bases, z):
            factor = factor * pow(base, 2*t*t - t*sum(z), p) % p
        for (i,j), base in pairs.items():
            factor = factor * pow(base, z[i]*z[j], p) % p
        assert W(v) == factor * target.W(z) % p
        for m in (3, 5):
            assert C_regular(m, v, source) == (
                pow(factor, m*m-1, p) * C_regular(m, z, target) % p)
        hits += source.pointR(v) is None
    assert 1 < hits < 243
    print(f"p={p}: 32 determinant comparisons, 13 large indices, "
          f"{len(fallback)} nonzero parity fallbacks, 243 column tests ({hits} hits)")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions for this test")
    check_family(229, 7, 0, "j1728", (3, 55))
    check_family(43, 0, 2, "j0", (4, 18))
