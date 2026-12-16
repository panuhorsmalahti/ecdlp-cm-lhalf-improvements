"""Exact signed two-block cone filtering without a loop of length B."""
from collections import Counter
from functools import lru_cache
from math import comb, factorial, lcm

from compressed_shells import direct, templates
from joint_quadratic import cone, fast_weights, shell


def extrapolate(values, n):
    """Newton forward extrapolation at a nonnegative integer."""
    if n < len(values):
        return values[n]
    answer = 0
    for i in range(len(values)):
        answer += comb(n, i)*values[0]
        values = [b-a for a,b in zip(values, values[1:])]
    return answer


@lru_cache(None)
def profiles(key, stride):
    """(residue, counts for quotient 0,...,r-1) for unbounded nonnegative digits."""
    if not key:
        return [(0, (1,))]
    counts = [1] + [0]*(len(key)*stride-1)
    for m in key:
        for i in range(m,len(counts)):
            counts[i] += counts[i-m]
    return [(u, tuple(counts[u::stride])) for u in range(stride)
            if any(counts[u::stride])]


def triangle(px, py, slope, n):
    """Sum p_x(i) p_y(j) over slope*i+j <= n; None denotes a point mass at zero."""
    if n < 0:
        return 0
    if px is None and py is None:
        return 1
    if px is None:
        return prefix(py, n)
    if py is None:
        return prefix(px, n//slope)
    # At most deg(px)+deg(py)+1 in i, after summing j.
    end = n//slope
    length = min(end+1, len(px)+len(py))
    vals = [extrapolate(px,i)*prefix(py,n-slope*i) for i in range(length)]
    return prefix(vals, end)


def prefix(values, end):
    """Sum a polynomial given by consecutive samples, from zero through end."""
    s = 0
    samples = [0]
    for v in values:
        s += v
        samples.append(s)
    return extrapolate(samples, end+1)


def shifts(key):
    out = Counter({0:1})
    for m in key:
        old = out.copy()
        for i,c in old.items():
            out[i+m] -= c
    return [(i,c) for i,c in out.items() if c]


def pair_hist(B, a, b, period, slope=16, negative=False):
    """Count balanced boxes at slope*x>y, or y<0 when negative is set."""
    stride = lcm(period, *a, *b)
    k = B//2
    hist = Counter()
    # Reflect the x boxes, translate the y boxes; both start at zero.
    for i, ca in shifts(a):
        base_x = k*sum(a)-B*i
        for j, cb in shifts(b):
            base_y = -k*sum(b)+B*j
            bound = (0 if negative else slope*base_x)-base_y-1
            if bound < 0:
                continue
            for u, px in profiles(a,stride):
                for v, py in profiles(b,stride):
                    limit = (bound-(0 if negative else slope*u)-v)//stride
                    if limit < 0:
                        continue
                    if negative:
                        # x is independent of the test; this case requires empty a.
                        assert not a
                    count = triangle(px if a else None, py if b else None, slope, limit)
                    hist[(base_x-u)%period,(base_y+v)%period] += ca*cb*count
    assert all(v >= 0 for v in hist.values())
    return +hist


def signed(B, h, M):
    period = 2*M
    terms = templates(B,h)
    folded = shell(B,h,period)
    negative = []
    for t, row in enumerate(terms):
        hist = Counter()
        for key,c in row.items():
            for (_,v),value in pair_hist(B,(),key,period,negative=True).items():
                hist[v] += c*value
        assert all(v % factorial(t) == 0 for v in hist.values())
        negative.append({v:c//factorial(t) for v,c in hist.items()})
    result = {}
    for i in range(h+1):
        for j in range(h+1-i):
            hist = Counter()
            for a,c in terms[i].items():
                for b,d in terms[j].items():
                    for key,v in pair_hist(B,a,b,period).items():
                        hist[key] += c*d*v
            f = factorial(i)*factorial(j)
            assert all(v % f == 0 for v in hist.values())
            hist = Counter({key:v//f for key,v in hist.items()})
            for x,c in folded[i].items():
                for y,d in negative[j].items():
                    hist[x,y] -= c*d
            result[i,j] = Counter({k:v for k,v in hist.items() if v})
    return result


def last_cone(B, M=12):
    h = 3
    hist = signed(B,h,M)
    ordinary = shell(B,h,2*M)
    w = fast_weights(B,h)
    out = Counter()
    for (i,j), row in hist.items():
        for n in range(h+1-i-j):
            for l, a in ordinary[n].items():
                for (nu,k), v in row.items():
                    power = l*(l-1)//2 + nu*(nu+1)//2 + nu*k
                    index = 3*l + k
                    phase = (power+2*index+(l+nu)*(M//2)) % M
                    out[(index % M,), phase] += w[n+i+j]*a*v
    return out


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    from joint_quadratic import cone_test
    for B,h,M in [(5,4,2),(7,5,3),(17,3,12),(41,3,12)]:
        raw = direct(B,h)
        pairs = signed(B,h,M)
        for (i,j), hist in pairs.items():
            expected = Counter()
            for x,c in raw[i].items():
                for y,d in raw[j].items():
                    expected[x%(2*M),y%(2*M)] += c*d*cone(x,y)
            assert expected == hist
        print('B, cutoff, phase modulus, pair histograms:',B,h,M,len(pairs))
    for B in (5,17,41):
        assert last_cone(B) == cone_test(B,12)
    B = 2**61-1
    result = last_cone(B)
    print('Large B, nonzero bins, checksum:',B,sum(bool(x) for x in result.values()),
          sum(c*pow(2,q,13) for (_,q),c in result.items()) % 13)


if __name__ == '__main__':
    main()
