"""Exact lift-level shell compression. Python 3.10+, standard library."""
from collections import Counter
from itertools import product
from math import factorial, isqrt


def nonzero(c):
    # Counter's unary plus would discard negative coefficients too.
    return Counter({m: v for m, v in c.items() if v})


def templates(B, H):
    """Row n encodes n! [q^n] F as a sum of products of balanced boxes."""
    k = B // 2
    assert B == 2*k + 1 and B >= 3
    # q*theta'/theta, with single-position Laurent monomials.
    deriv = [Counter()]
    result = [Counter({(): 1})]
    logs = []
    for n in range(1, H+1):
        radius = isqrt(n)
        g = Counter()
        for u in range(-radius, radius+1):
            if not u:
                continue
            if u*u == n:
                g[u] += n
            for m, c in deriv[n-u*u].items():
                g[m+u] -= c
        g = nonzero(g)
        assert all(g[-m] == c and abs(m) <= n for m, c in g.items())
        deriv.append(g)
        # Sum over positions. A pair of +/- m gives one box minus 1.
        atoms = Counter({(): k*g[0]})
        for m, c in g.items():
            if m > 0:
                atoms[(m,)] += c
                atoms[()] -= c
        logs.append(nonzero(atoms))
        row = Counter()
        for t, logder in enumerate(logs, 1):
            scale = factorial(n-1) // factorial(n-t)
            for key, c in result[n-t].items():
                for atom, d in logder.items():
                    row[tuple(sorted(key + atom))] += scale*c*d
        result.append(nonzero(row))
        assert all(sum(key) <= n for key in result[n])
        assert result[n][(1,)*n] == 1
    return result


def direct(B, H):
    """Independent enumeration by position retaining exact lifted exponents."""
    rows = [Counter({0: 1})] + [Counter() for _ in range(H)]
    for j in range(1, B//2+1):
        out = [Counter() for _ in rows]
        for n, row in enumerate(rows):
            r = isqrt(H-n)
            for u in range(-r, r+1):
                for lift, count in row.items():
                    out[n+u*u][lift+j*u] += count
        rows = out
    return rows


def expand(B, rows):
    """Test oracle only. Materialize the Laurent polynomial of every template."""
    k = B // 2
    products = {(): Counter({0: 1})}
    result = []
    for n, row in enumerate(rows):
        out = Counter()
        for key, coefficient in row.items():
            for i in range(1, len(key)+1):
                part = key[:i]
                if part not in products:
                    poly = Counter()
                    for x, v in products[part[:-1]].items():
                        for j in range(-k, k+1):
                            poly[x + j*part[-1]] += v
                    products[part] = poly
            for x, v in products[key].items():
                out[x] += v*coefficient
        f = factorial(n)
        assert all(v >= 0 and v % f == 0 for v in out.values())
        result.append(Counter({x:v//f for x,v in out.items() if v}))
    return result


def weights(B, h, rows):
    residue = [[0]*(h+1) for _ in range(B)]
    for n, row in enumerate(rows):
        for x, count in row.items():
            residue[x % B][n] += count
    assert all(r == residue[1] for r in residue[1:])
    w = [0]*(h+1)
    for m in reversed(range(h+1)):
        f = [1]+[0]*h
        for i in range(h):
            u = residue[int(i < m)]
            f = [sum(f[j]*u[n-j] for j in range(n+1)) for n in range(h+1)]
        assert f[m] == 1 and not any(f[:m])
        w[m] = 1 - sum(x*y for x,y in zip(f,w))
    return w


def symbolic_weights(B, rows):
    """Compute shell weights without a loop of length B. Assume prime B > h."""
    h = len(rows)-1
    assert h < B
    zero, other = [], []
    for n, row in enumerate(rows):
        # Modulo X^B-1, each nonempty key gives B^(length-1) at every residue.
        uniform = sum(c*B**(len(key)-1) for key,c in row.items() if key)
        special = uniform + row[()]
        assert special % factorial(n) == uniform % factorial(n) == 0
        zero.append(special//factorial(n))
        other.append(uniform//factorial(n))
    w = [0]*(h+1)
    for count in reversed(range(h+1)):
        f = [1]+[0]*h
        for i in range(h):
            u = other if i < count else zero
            f = [sum(f[j]*u[n-j] for j in range(n+1)) for n in range(h+1)]
        assert not any(f[:count]) and f[count] == 1
        w[count] = 1 - sum(x*y for x,y in zip(f,w))
        assert sum(x*y for x,y in zip(f,w)) == 1
    return w


def check_two_levels(B):
    # h=2. Directly evaluate the compressed box terms at the lower level.
    h = 2
    rows = templates(B, h)
    w = weights(B, h, expand(B, rows))
    k = B//2
    lifts = Counter()
    for i in range(h+1):
        for j in range(h+1-i):
            for a, v in rows[i].items():
                for b, t in rows[j].items():
                    c = (2//(factorial(i)*factorial(j)))*w[i+j]*v*t
                    for digits in product(range(-k,k+1), repeat=len(a)+len(b)):
                        x = sum(u*y for u,y in zip(a, digits))
                        y = sum(u*z for u,z in zip(b, digits[len(a):]))
                        lifts[x,y] += c
    lifts = nonzero(lifts)
    upper = Counter()
    for (x,y), value in lifts.items():
        upper[x%B,y%B] += value
    assert len(upper) == B**2 and set(upper.values()) == {2}
    check = Counter()
    for (x,y), value in lifts.items():
        for (u,v), s in upper.items():
            check[(x+B*u) % (B*B), (y+B*v) % (B*B)] += s*value
    assert len(check) == B**4 and set(check.values()) == {4}
    print('Two levels, B =', B, 'target pairs checked:', len(check))


def evaluate(B, rows, base, p):
    """Evaluate cleared templates modulo p without iterating over B."""
    box = {}
    values = []
    for row in rows:
        acc = 0
        for key, c in row.items():
            for m in key:
                if m not in box:
                    z = pow(base, m, p)
                    box[m] = B % p if z == 1 else (
                        pow(z, -(B//2), p)*(pow(z, B, p)-1)*pow(z-1, -1, p) % p)
                c = c*box[m] % p
            acc = (acc+c) % p
        values.append(acc)
    return values


def phase_check(B, h):
    """Compare direct and compressed sums in a phase coupling all blocks."""
    k = B//2
    exact = direct(B, h)
    w = weights(B, h, exact)
    compressed = templates(B, h)
    D = factorial(h)
    radix = range(-k, k+1)

    def phase(lifts):
        value = sum((i+1)*x*x for i,x in enumerate(lifts))
        value += sum(x*y for x,y in zip(lifts, lifts[1:]))
        return pow(3, value, 101)

    direct_sum = 0
    compressed_sum = 0
    terms = 0
    for ns in product(range(h+1), repeat=h):
        total = sum(ns)
        if total > h or not w[total]:
            continue
        for parts in product(*(exact[n].items() for n in ns)):
            lifts = [x for x,c in parts]
            coefficient = w[total]
            for x,c in parts:
                coefficient *= c
            direct_sum += coefficient*phase(lifts)
        for parts in product(*(compressed[n].items() for n in ns)):
            coefficient = D*w[total]
            dimension = 0
            for n,(key,c) in zip(ns, parts):
                assert coefficient % factorial(n) == 0
                coefficient = coefficient//factorial(n)*c
                dimension += len(key)
            terms += 1
            assert dimension <= total
            for values in product(radix, repeat=dimension):
                it = iter(values)
                lifts = [sum(m*next(it) for m in key) for key,c in parts]
                compressed_sum += coefficient*phase(lifts)
    assert compressed_sum == D*direct_sum
    # Reduction modulo a divisor of D loses information. Keep the extra digit(s).
    for prime in (2, 3, 5, 101):
        unit = D
        while unit % prime == 0:
            unit //= prime
        power = D//unit
        residue = compressed_sum % (power*prime)
        assert residue % power == 0
        assert residue//power * pow(unit, -1, prime) % prime == direct_sum % prime
    print('Coupled phase B, h, template products, integer sum:', B, h, terms, direct_sum)


def coupling_control():
    # The box squared at q^2 has two independent position variables.
    vals = range(-8, 9)
    correct = sum(pow(3, (x+y)**2, 101) for x,y in product(vals, repeat=2)) % 101
    separated = sum(pow(3, x*x, 101) for x in vals)**2 % 101
    assert correct != separated
    print('Coupled versus incorrectly factorized mod 101:', correct, separated)


def main():
    if not __debug__:
        raise RuntimeError('Enable assertions')
    for B, h in [(5,8), (17,12), (41,8), (257,6)]:
        rows = templates(B, h)
        actual = expand(B, rows)
        expected = direct(B, h)
        assert actual == expected
        dense = weights(B, h, actual)
        if h < B:
            assert dense == symbolic_weights(B, rows)
        for base in (1, 2, 17, 100):
            assert evaluate(B, rows, base, 101) == [
                factorial(n)*sum(v*pow(base, j, 101) for j,v in row.items()) % 101
                for n,row in enumerate(expected)]
        print('B, h, exact lifted coefficients:', B, h, sum(map(len, actual)))
    for B in (5, 17):
        check_two_levels(B)
    phase_check(17, 3)
    phase_check(5, 4)
    coupling_control()
    # Large-width smoke test. 2^61-1 is prime and exceeds the truncation.
    B, h = 2**61-1, 18
    rows = templates(B, h)
    w = symbolic_weights(B, rows)
    print('Large radix: 19 residue classes by nonzero count, max weight bits:',
          max(abs(c).bit_length() for c in w))
    p = 65537
    for base in (1, 3):
        value = evaluate(B, rows, base, p)
        assert value[0] == 1
        if base == 1:
            assert value[1] == (B-1) % p
            assert value[2] == (B-1)*(B-3) % p
    print('B, h, original dimension, maximum box dimension, one-block terms:',
          B, h, h*(B//2), h, sum(map(len, rows)))


if __name__ == '__main__':
    main()
