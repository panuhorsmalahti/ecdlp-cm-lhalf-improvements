"""Independently lifted angle digits, modular node sums and low-order recovery."""
from itertools import product
from math import isqrt, prod
from sympy import nextprime

from tate_blocks import tri,geometric
from tate_recurrence import P,Series,columns


def digits(n,B):
    while n:
        n,r = divmod(n,B)
        yield r


def prefix(length,bases,B,M):
    """Sum products over integers 0 <= j < length. No denominator inversions."""
    assert 0<=length<=B**len(bases)
    if length==B**len(bases):
        return prod(geometric(c,B,M) for c in bases)%M
    full,partial = 1,0
    for c in bases:
        length,d = divmod(length,B)
        partial = (geometric(c,d,M)*full+pow(c,d,M)*partial)%M
        full = full*geometric(c,B,M)%M
    return partial


def word(n,bases,B,M):
    return prod(pow(bases[j],x,M) for j,x in enumerate(digits(n,B)))%M


def width(n,B):
    return len(list(digits(n,B)))


def layout(K,b,B):
    assert K>=1 and B>=2 and b>=2
    R = (isqrt(8*K+1)-1)//2
    h = width(R+1,B)
    w = width(max(K,b*(2*R+1)-1),B)
    return R,h,w


def prepare(K,b,B,q):
    """Split q^T and q^(r*j) before changing characteristic."""
    R,h,w = layout(K,b,B)
    # No reduction of the exponent before powering in the original field.
    diag = [(pow(q,tri(B**a+1),P),pow(q,B**(2*a),P)) for a in range(h)]
    cross = [pow(q,B**a,P) for a in range(h+w+1)]
    return diag,cross


def rectangle(K,b,B,prepared,angle,M,slow=False):
    """angle[(sign, multiplier)] contains already specialized digit bases."""
    R,h,w = layout(K,b,B)
    diag,cross = prepared
    pos,neg = angle[1,1],angle[-1,1]
    bp,bn = angle[1,b],angle[-1,b]
    def segment(length,bases):
        if slow:
            return sum(word(j,bases,B,M) for j in range(length))%M
        return prefix(length,bases,B,M)
    A = D = F = 0
    for i in range(R+1):
        ds = list(digits(i,B))
        weight = 1-2*(i%2)
        for a,x in enumerate(ds):
            weight *= pow(diag[a][0],x,M)*pow(diag[a][1],tri(x),M)
            for c,y in enumerate(ds[:a]):
                weight *= pow(cross[a+c],x*y,M)
            weight %= M
        left = word(i,bn,B,M)
        A += weight*left*segment(b*(2*i+1),pos)
        D += weight*(left-word(i+1,bp,B,M))
        if i:
            L = 1+K//(1<<(i.bit_length()-1))
            mixed = [prod(pow(cross[a+c],x,M) for a,x in enumerate(ds))%M
                     for c in range(w)]
            plus = segment(L,[t*z%M for t,z in zip(mixed,pos)])
            minus = segment(L,[t*z%M for t,z in zip(mixed,neg)])
            F += weight*(plus-neg[0]*minus)
    return (A+D*F)%M


def theta(Z,K):
    R = (isqrt(8*K+1)-1)//2
    def tpow(n):
        return Series([0]*n+[1])
    return sum((1-2*(i%2))*tpow(tri(i))*(Z**i) for i in range(-R,R+2))


def reference(units,xs,K,b):
    lam = Series(1)
    for i in range(1,K+1):
        lam = lam*(1-Series([0]*i+[1]))**3
    total = Series(0)
    for x in xs:
        term = Series(1)
        for j in (0,1):
            Z = prod((units[j+i]**d for i,d in enumerate(x)),start=Series(1))
            assert Z.c[0]!=1
            term = term*lam*theta(Z**b,K)*theta(Z,K)**-1
        total = total+term
    return total.c[:K+1]


def recover_low(values,K):
    """Lagrange interpolation at nodes 1,...,len(values), retaining only low terms."""
    n = len(values)
    assert n<P
    poly = [1]+[0]*K
    fac = [1]
    for i in range(1,n+1):
        fac.append(i*fac[-1]%P)
        poly = [((poly[j-1] if j else 0)-i*a)%P for j,a in enumerate(poly)]
    low = [0]*(K+1)
    for i,y in enumerate(values,1):
        inv = pow(i,-1,P)
        a = 0
        coef = y*pow(fac[i-1]*fac[n-i]*(1-2*((n-i)%2)),-1,P)%P
        for j,c in enumerate(poly):
            a = (a-c)*inv%P
            low[j] = (low[j]+a*coef)%P
    return low


def crt_plan(bound):
    q = 2**59
    moduli = []
    N = 1
    while N<=2*bound:
        q = int(nextprime(q))
        N *= q
        moduli.append(q)
    return N,[(q,N//q*pow(N//q,-1,q)) for q in moduli]


def signed(x,M):
    return (x+M//2)%M-M//2


def run(label,a,c,point):
    K,b,B = 6,3,2
    R,h,w = layout(K,b,B)
    units = columns(a,c,point)[:4]
    xs = [x for x in product(range(-1,2),repeat=3) if sum(d*d for d in x)==2]
    oracle = reference(units,xs,K,b)
    # Precompute both signs of every power through degree K.
    keys = [(s,r) for s in (1,-1) for r in (1,b)]
    lifts = {(s,r):[[U**(s*r*B**j) for j in range(w if r==1 else h)]
                     for U in units] for s,r in keys}
    l1 = max(sum(map(abs,x)) for x in xs)
    H = l1*((h+w)*(B-1)+1)
    E = h*(B-1+tri(B-1))+(h*(h-1)//2+h*w)*(B-1)**2
    terms = b*(R+1)**2+4*(R+1)*R*(K+1)
    bound = len(xs)*(terms*(P-1)**(H+2*E-h*w*(B-1)**2))**2
    N,plan = crt_plan(bound)
    degree = 2*(K*H+4*K)
    values = []
    incoherent = 0
    for q in range(1,degree+2):
        data = prepare(K,b,B,q)
        rows = {key:[[f.evaluate(q,K) for f in line] for line in polys]
                for key,polys in lifts.items()}
        if rows[1,1][0][1] != pow(rows[1,1][0][0],B,P):
            incoherent += 1
        # These products stay over the integers, without reducing modulo P.
        jobs = []
        for x in xs:
            pair = []
            for offset in (0,1):
                tables = {}
                for s,r in keys:
                    active = [rows[s*d,r][i+offset] for i,d in enumerate(x) if d]
                    tables[s,r] = [prod(line) for line in zip(*active)]
                pair.append(tables)
            jobs.append(pair)
        # Repeated arguments are memoized only within each auxiliary prime.
        def evaluate(M,slow=False):
            cache = {}
            total = 0
            for x,pair in zip(xs,jobs):
                term = 1
                for j,arg in enumerate(pair):
                    signature = tuple((i+j,d) for i,d in enumerate(x) if d)
                    if signature not in cache:
                        cache[signature] = rectangle(K,b,B,data,arg,M,slow)
                    term *= cache[signature]
                total += term
            return total%M
        integer = signed(sum(evaluate(m)*coef for m,coef in plan),N)
        assert abs(integer)<=bound and integer%P==evaluate(P)
        if q in (1,2,degree+1):
            assert integer==signed(evaluate(N,slow=True),N)
        values.append(integer%P)
    result = recover_low(values,K)
    assert result==oracle
    assert incoherent>0
    print(label,"sphere points, nodes, primes per node, split-power mismatches:",
          len(xs),len(values),len(plan),incoherent)
    print("coefficients:",*result)


def main():
    from random import Random
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rng = Random(1093)
    cases = 0
    for B in (2,3,5,8):
        for M in (9,17,35,101):
            for _ in range(10):
                K,b = rng.randrange(1,50),rng.randrange(2,12)
                R,h,w = layout(K,b,B)
                data = prepare(K,b,B,rng.randrange(1,P))
                angles = {(s,r):[rng.randrange(M) for _ in range(w if r==1 else h)]
                          for s in (1,-1) for r in (1,b)}
                args = K,b,B,data,angles,M
                assert rectangle(*args)==rectangle(*args,slow=True)
                cases += 1
    print("Split digit prefix comparisons:",cases)
    run("j0",0,7,(3,329))
    run("j1728",1,0,(2,292))


if __name__=="__main__":
    main()
