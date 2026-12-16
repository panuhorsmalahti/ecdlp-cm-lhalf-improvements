"""Exact Fourier support and binomial lift tests for odd prime powers."""
from math import comb, prod
from sympy import Poly, cyclotomic_poly, divisors, factorint, primitive_root, symbols, totient

X = symbols('X')


def centered(a,Q):
    return (a+Q//2)%Q-Q//2


def project(u,N,m,Q):
    """Integer lift of u^n, killing frequencies divisible by a prime of m."""
    steps = [N//int(q) for q in factorint(m)]
    scale = prod(pow(u,s,Q)-1 for s in steps)
    inv = pow(scale,-1,Q)
    table = [centered(inv*pow(u,i,Q),Q) for i in range(N)]
    for s in steps:
        table = [table[(i+s)%N]-v for i,v in enumerate(table)]
    assert all((v-pow(u,i,Q))%Q==0 for i,v in enumerate(table))
    assert max(map(abs,table)) <= (1<<len(steps))*(Q//2)
    return table


def support(table):
    """Exact orders present, with no numerical Fourier transforms."""
    A = Poly.from_list(table[::-1],X,domain='ZZ')
    return {d for d in divisors(len(table))
            if not A.rem(Poly(cyclotomic_poly(d,X),X,domain='ZZ')).is_zero}


def valuation(x,p):
    assert x
    v = 0
    while x%p==0:
        v += 1
        x //= p
    return v


def moments(g,p,k):
    Q,m = p**k,p-1
    omega = pow(g,p**(k-1),Q)
    step = (g*pow(omega,-1,Q)-1)%Q
    assert pow(omega,m,Q)==1 and (k==1 or valuation(step,p)==1)
    tables = []
    for j in range(k):
        mod = p**(k-j)
        base = project(omega,m,m,mod)
        # Strip p^j before representing the j-th coefficient.
        unit = pow(step//p,j,mod)
        table = [p**j*unit*x for x in base]
        assert support(table)=={m}
        assert all(valuation(v,p)==j for v in table)
        tables.append(table)
    return tables


def test(p,k):
    Q,m = p**k,p-1
    g = int(primitive_root(p**max(2,k)))
    N = m*p**(k-1)
    table = project(g,N,m,Q)
    orders = support(table)
    assert orders == {m*p**j for j in range(k)}
    for d in divisors(N):
        assert valuation(int(cyclotomic_poly(d,X).subs(X,g)),p)==int(d in orders)
    coeffs = moments(g,p,k)
    def value(n):
        return sum(comb(n,j)*row[n%m] for j,row in enumerate(coeffs))
    for n in list(range(2*N+1))+[10**9+7,2**61-1]:
        assert (value(n)-pow(g,n,Q))%Q==0
    # Coupled phase with both signs and a strict boundary.
    cases = [(i*i+i*j+2*j*j+3,1-2*((i+j)%2)) for i in range(-9,10)
             for j in range(-7,8) if 2*i>j]
    target = sum(s*pow(g,n,Q) for n,s in cases)%Q
    assert type(target) is int
    assert sum(s*table[n%N] for n,s in cases)%Q==target
    assert sum(s*value(n) for n,s in cases)%Q==target
    modes = sum(int(totient(d)) for d in orders)
    phi = int(totient(m))
    assert modes==phi*p**(k-1)
    print(p,k,N,modes,k*phi,target)
    return len(cases)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("prime k period Fourier_modes binomial_modes signed_sum_mod_prime_power")
    count = 0
    for p,kmax in [(3,6),(5,4),(7,3),(11,2),(13,2),(31,2),(61,1),(211,1)]:
        for k in range(1,kmax+1):
            count += test(p,k)
    print("Signed summands checked per method:",count)


if __name__=="__main__":
    main()
