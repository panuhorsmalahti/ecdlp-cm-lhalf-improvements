"""Exact joint phases on compressed shells. Python 3.10+, standard library."""
from collections import Counter, defaultdict
from itertools import product
from math import gcd, isqrt

from compressed_shells import direct, weights


def box(B, m, period):
    """Histogram of m*x for balanced x. No loop of length B."""
    size = period // gcd(period, m)
    q, r = divmod(B, size)
    return {(m*(i-B//2)) % period: q+int(i < r) for i in range(size)
            if q or i < r}


def shell(B, h, period):
    """Integer coefficients of F via q F'=D F in Z[X]/(X^period-1)."""
    assert B >= 3 and B % 2 == 1 and period > 0
    deriv = [Counter()]
    logs = [{}]
    rows = [{0: 1}]
    for n in range(1, h+1):
        radius, g = isqrt(n), Counter()
        for u in range(-radius, radius+1):
            if not u:
                continue
            if u*u == n:
                g[u] += n
            for m, c in deriv[n-u*u].items():
                g[m+u] -= c
        deriv.append(g)
        d = Counter({0: (B//2)*g[0]})
        for m, c in g.items():
            assert g[-m] == c
            if m > 0 and c:
                d[0] -= c
                for x, v in box(B, m, period).items():
                    d[x] += c*v
        logs.append({x:v for x,v in d.items() if v})
        f = Counter()
        for i in range(1, n+1):
            for x, c in logs[i].items():
                for y, v in rows[n-i].items():
                    f[(x+y) % period] += c*v
        assert all(v >= 0 and v % n == 0 for v in f.values())
        rows.append({x:v//n for x,v in f.items() if v})
    return rows


def fast_weights(B, h):
    """Two coefficients a+bU per order, for prime B > h."""
    assert B > h
    # Compute the derivative sums in the two residue classes using
    # a dummy modulus one for total mass and Laurent constants separately.
    mass = shell(B, h, 1)
    g = [Counter()]
    const = [1]
    residues = [Counter({0: 1})]
    for n in range(1, h+1):
        row = Counter()
        for u in range(-isqrt(n), isqrt(n)+1):
            if u:
                if u*u == n:
                    row[u] += n
                for m, v in g[n-u*u].items():
                    row[m+u] -= v
        g.append(row)
        # k*g[0] - sum_{m>0} g[m] is the constant outside U.
        value = sum(((B//2)*g[t][0] - sum(g[t][m] for m in range(1,t+1)))
                    * const[n-t] for t in range(1,n+1))
        assert value % n == 0
        const.append(value//n)
        b, rem = divmod(mass[n].get(0,0)-const[n], B)
        assert not rem
        residues.append(Counter({0:const[n]+b, 1:b}))
    # Only the zero and one nonzero row are needed by the triangular solve.
    return weights(2, h, residues)


def contract(rows, w, M, linear, diagonal, cross, remaining=0, pairs=None):
    """Return exact counts keyed by (linear effect on remaining variables, phase).
    cross[i] gives coefficients for i+1,...,h-1 then the remaining variables.
    """
    h = len(w)-1
    assert len(rows) == h+1 and len(cross) == len(linear) == len(diagonal) == h
    assert all(len(v) == h+remaining-i-1 for i,v in enumerate(cross))
    # Optional disjoint signed pair filters require exact lifts in rows.
    pairs = pairs or {}
    assert all(0 <= j < h-1 and j+1 not in pairs for j in pairs)
    state = {(0, (0,)*(h+remaining), 0, None): 1}
    widths = []
    for i, coeff in enumerate(cross):
        active = [j for j,c in enumerate(coeff) if c % M]
        out = defaultdict(int)
        for (used, effect, phase, previous), value in state.items():
            for n in range(h-used+1):
                for x, count in rows[n].items():
                    sign = pairs[i-1](previous, x) if i-1 in pairs else 1
                    if not sign:
                        continue
                    nxt = list(effect[1:])
                    for j in active:
                        nxt[j] = (nxt[j]+x*coeff[j]) % M
                    y = phase + (linear[i]+effect[0])*x + diagonal[i]*(x*(x-1)//2)
                    save = x if i in pairs else None
                    out[used+n, tuple(nxt), y % M, save] += value*count*sign
        state = out
        widths.append(len({v for _,v,_,_ in state}))
    result = Counter()
    for (used, effect, phase, _), count in state.items():
        result[effect, phase] += w[used]*count
    return result, widths


def brute(rows, w, M, linear, diagonal, cross, remaining):
    h = len(w)-1
    out = Counter()
    for ns in product(range(h+1), repeat=h):
        if sum(ns) > h:
            continue
        for items in product(*(rows[n].items() for n in ns)):
            x = [v for v,c in items]
            value, phase = w[sum(ns)], 0
            tail = [0]*remaining
            for i,(v,c) in enumerate(items):
                value *= c
                phase += linear[i]*v + diagonal[i]*(v*(v-1)//2)
                phase += v*sum(y*t for y,t in zip(x[i+1:], cross[i]))
                for j in range(remaining):
                    tail[j] += v*cross[i][h-1-i+j]
            out[tuple(t%M for t in tail), phase%M] += value
    return out


def triangular(h, kind):
    def entry(i,j):
        if kind == 'path':
            return int(j == i+1)
        if kind == 'dense':
            return (i+1)*(j+1)
        if kind == 'interleaved':
            return int(i % 2 == 0 and j == i+1)
        if kind == 'split':
            return int(j == i+h//2)
        raise ValueError(kind)
    return [[entry(i,j) for j in range(i+1,h)] for i in range(h)]


def run(B, h, M, kind):
    rows = shell(B, h, 2*M)
    w = fast_weights(B, h)
    ans, widths = contract(rows, w, M, [1]*h, [1]*h, triangular(h, kind))
    assert sum(ans.values()) == B**h
    print(B,h,M,kind,max(widths),sum(v*pow(2,q,1009) for (_,q),v in ans.items()) % 1009)
    return ans


def cone(nu, k):
    # Last slope if K = 4*Y^2, so lambda_g = 1/16.
    return int(32*nu >= 2*k+1) - int(k < 0)


def cone_test(B, M):
    """Last cone, zero top digits. Leave scalar x external."""
    h, b = 3, 3
    # E=T_l+T_(nu+1)+nu*k, sign (-1)^(l+nu), Laurent index b*l+k.
    # Choose the external linear form v(x)=2+x.
    linear = [2*b+M//2, 1+M//2, 2]
    cross = [[0,0,b], [1,0], [1]]
    raw = direct(B, h)
    w = fast_weights(B, h)
    args = w, M, linear, [1,1,0], cross, 1
    actual, _ = contract(raw, *args, pairs={1:cone})
    invalid, _ = contract(shell(B,h,2*M), *args, pairs={1:cone})
    assert invalid != actual
    truth = Counter()
    for i,j,t in product(range(h+1), repeat=3):
        if i+j+t > h:
            continue
        for (l,a),(nu,c),(k,d) in product(raw[i].items(),raw[j].items(),raw[t].items()):
            # Directly compare the rational slope without using the DP test.
            sign = int(32*nu > 2*k) - int(2*k+1 < 0)
            power = l*(l-1)//2 + nu*(nu+1)//2 + nu*k
            index = b*l+k
            truth[(index % M,), (power+2*index+(l+nu)*(M//2)) % M] += (
                w[i+j+t]*a*c*d*sign)
    assert truth == actual
    print('Last-cone histogram B, M, nonzero bins:', B, M, sum(bool(v) for v in truth.values()))
    return actual


def cauchy_control():
    """Every balanced cut of this synthetic dense phase has full rank mod 17."""
    # M = 102 corresponds to the auxiliary prime 103.
    from itertools import combinations
    vertices = set(range(8))
    def verify_pivots(mat):
        for i in range(len(mat)):
            pivot = next(j for j in range(i,len(mat)) if mat[j][i] % 17)
            mat[i],mat[pivot] = mat[pivot],mat[i]
            for j in range(i+1,len(mat)):
                q = mat[j][i]*pow(mat[i][i],-1,17)
                mat[j] = [(x-q*y) % 17 for x,y in zip(mat[j],mat[i])]
    count = 0
    for left in combinations(sorted(vertices),4):
        right = sorted(vertices-set(left))
        matrix = [[pow(i+j+1,-1,17) for j in right] for i in left]
        verify_pivots(matrix)
        count += 1
    print('Full-rank balanced cuts checked:',count)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = 0
    for B,h in [(5,3),(7,4),(17,3)]:
        raw = direct(B, h)
        w = weights(B, h, raw)
        assert fast_weights(B, h) == w
        for M in (2,3,4,6,12):
            rows = shell(B, h, 2*M)
            for i, row in enumerate(raw):
                expected = Counter()
                for x, c in row.items():
                    expected[x % (2*M)] += c
                assert rows[i] == expected
            for tail in (0,1):
                cross = [c + [i+1]*tail for i,c in enumerate(triangular(h,'dense'))]
                params = w, M, list(range(h)), [1]*h, cross, tail
                ans, _ = contract(rows, *params)
                assert ans == brute(raw, *params)
                assert sum(ans.values()) == B**h
                cases += 1
    print("Exact lift vs joint phase histograms:", cases)
    for B in (5, 17, 41):
        cone_test(B, 12)
    cauchy_control()
    print("B h M pattern max_effects checksum")
    assert run(17, 8, 4, 'interleaved') == run(17, 8, 4, 'split')
    for kind in ('path','dense'):
        run(2**61-1, 18, 12, kind)


if __name__ == '__main__':
    main()
