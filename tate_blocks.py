"""Division-safe modular blocks for a fixed Tate quotient. Python 3.10+."""
from math import gcd, isqrt

# Dense polynomials, ascending order, [] for zero.
def trim(f):
    while f and f[-1] == 0:
        f.pop()
    return f


def add(f,g,M,shift=0,sign=1):
    out = f[:] + [0]*max(0,len(g)+shift-len(f))
    for j,c in enumerate(g,shift):
        out[j] = (out[j]+sign*c)%M
    return trim(out)


def mul(f,g,M):
    if not f or not g:
        return []
    size = len(f)+len(g)-1
    if min(len(f),len(g)) < 10:
        out = [0]*size
        for i,a in enumerate(f):
            for j,b in enumerate(g):
                out[i+j] += a*b
        return trim([v%M for v in out])
    # Kronecker packing, with enough bytes to rule out carries.
    width = ((min(len(f),len(g))*(M-1)**2).bit_length()+7)//8
    def pack(v):
        return int.from_bytes(b''.join(t.to_bytes(width,'little') for t in v),'little')
    data = (pack(f)*pack(g)).to_bytes(width*size,'little')
    return trim([int.from_bytes(data[i:i+width],'little')%M
                 for i in range(0,len(data),width)])


def divrem(f,g,M):
    if len(f)<len(g):
        return [],f[:]
    n = len(f)-len(g)+1
    rev = g[::-1]
    inv = [pow(rev[0],-1,M)]
    k = 1
    while k<n:
        k = min(n,2*k)
        delta = add([2%M],mul(rev[:k],inv,M)[:k],M,sign=-1)
        inv = mul(inv,delta,M)[:k]
    v = mul(f[::-1][:n],inv,M)[:n]
    quotient = ([0]*(n-len(v))+v[::-1])
    rem = add(f,mul(quotient,g,M),M,sign=-1)
    assert len(rem)<len(g)
    return quotient,rem


def modpow_x(n,g,M):
    a,b = [1],[0,1]
    while n:
        if n&1:
            a = divrem(mul(a,b,M),g,M)[1]
        n //= 2
        if n:
            b = divrem(mul(b,b,M),g,M)[1]
    return a


def tree(xs,M):
    if len(xs)==1:
        return [(-xs[0])%M,1],None,None
    m = len(xs)//2
    l,r = tree(xs[:m],M),tree(xs[m:],M)
    return mul(l[0],r[0],M),l,r


def values(f,T,M):
    g,l,r = T
    f = divrem(f,g,M)[1]
    if l is None:
        return f or [0]
    return values(f,l,M)+values(f,r,M)


def tri(i):
    return i*(i-1)//2


def block_parts(lo,hi,a,q,z,L,M):
    """Common denominator and two numerators, with X^lo factored out."""
    if hi==lo+1:
        w = pow(a,lo,M)*pow(q,tri(lo),M)%M
        c = z*pow(q,lo,M)%M
        return [1,(-c)%M],[w],[w*pow(c,L,M)%M]
    mid = (lo+hi)//2
    d,u,v = block_parts(lo,mid,a,q,z,L,M)
    e,s,t = block_parts(mid,hi,a,q,z,L,M)
    def join(x,y):
        return add(mul(x,e,M),mul(y,d,M),M,mid-lo)
    return mul(d,e,M),join(u,s),join(v,t)


def blocks(n,a,q,z,L,M):
    """Sum a^i q^tri(i) G_L(z q^i) for 0 <= i < n. All bases units."""
    assert M>=2 and n>=0 and L>=0 and gcd(a*q*z,M)==1
    if not n or not L:
        return 0
    H = isqrt(n)
    num,tail = divmod(n,H)
    xs = [pow(q,j*H,M) for j in range(num)]
    T = tree(xs,M)
    d,u,v = block_parts(0,H,a,q,z,L,M)
    # First reduce by d times the point polynomial. Never invert d(x).
    modulus = mul(d,T[0],M)
    f = add(u,mul(v,modpow_x(L,modulus,M),M),M,sign=-1)
    reduced = divrem(f,modulus,M)[1]
    poly,check = divrem(reduced,d,M)
    assert not check
    result = sum(pow(a,j*H,M)*pow(q,tri(j*H),M)*v
                 for j,v in enumerate(values(poly,T,M)))
    if tail:
        i = num*H
        result += pow(a,i,M)*pow(q,tri(i),M)*direct(tail,a*pow(q,i,M)%M,
                                                   q,z*pow(q,i,M)%M,L,M)
    return result%M


def geometric(x,n,M):
    """Binary geometric sum without modular division."""
    s,t = 0,1
    for bit in bin(n)[2:]:
        s,t = s*(1+t)%M,t*t%M
        if bit=='1':
            s,t = (s+t)%M,t*x%M
    return s


def direct(n,a,q,z,L,M):
    s,w,x,y = 0,1,a%M,z%M
    for _ in range(n):
        s = (s+w*geometric(y,L,M))%M
        w,x,y = w*x%M,x*q%M,y*q%M
    return s


def rectangular(K,b,q,Z,p,k,method=blocks):
    """Finite scalar representative of Lambda*H_b. p prime, q,Z units."""
    assert K>=0 and b>=1 and k>=1 and gcd(q*Z,p)==1
    M = p**k
    R = (isqrt(8*K+1)-1)//2
    # Pair l=-i, i+1. The numerator is also (1-Z) times the nu=0 part.
    z = Z%M
    if z==1:
        z += M
    f = gcd(z-1,M)
    mod = M*f
    def theta(sign):
        return method(R+1,(-q*pow(z,sign*b,mod))%mod,q,1,1,mod)
    numerator = (theta(-1)-pow(z,b,mod)*theta(1))%mod
    assert numerator%f==0
    paired = numerator//f*pow((1-z)//f,-1,M)%M
    rest = 0
    inv = pow(Z,-1,M)
    r = 1
    while r<=R:
        n = min(r,R-r+1)
        L = K//r+1
        factor = (-1 if r%2 else 1)*pow(q,tri(r+1),M)
        def band(x):
            return method(n,-pow(q,r+1,M),q,x*pow(q,r,M)%M,L,M)
        rest += factor*(band(Z)-inv*band(inv))
        r *= 2
    return (paired+numerator*rest)%M


def literal(K,b,q,Z,M):
    """Independent enumeration before combining signs or geometric progressions."""
    R = (isqrt(8*K+1)-1)//2
    out = 0
    for i in range(R+1):
        for j in range(b*(2*i+1)):
            out += (1-2*(i%2))*pow(q,tri(-i),M)*pow(Z,j-b*i,M)
    for l in range(-R,R+2):
        for nu in range(-R,R+1):
            if nu==0:
                continue
            L = K//(1<<(abs(nu).bit_length()-1))+1
            for j in range(-L,L):
                chi = int(nu>=0)-int(j<0)
                if chi:
                    e = tri(l)+tri(nu+1)+nu*j
                    out += chi*(1-2*((l+nu)%2))*pow(q,e,M)*pow(Z,b*l+j,M)
    return out%M


def formal(K,b,Z,M):
    """Check all low coefficients against theta(Z^b)/theta(Z) or b at Z=1."""
    R = (isqrt(8*K+1)-1)//2
    def convolution(A,B):
        return [sum(A[i]*B[j-i] for i in range(j+1))%M for j in range(K+1)]
    def theta(z):
        out = [0]*(K+1)
        for l in range(-R,R+2):
            out[tri(l)] += (1-2*(l%2))*pow(z,l,M)
        return [x%M for x in out]
    lam = [1]+[0]*K
    for j in range(1,K+1):
        for _ in range(3):
            for i in range(K,j-1,-1):
                lam[i] = (lam[i]-lam[i-j])%M
    paired,rest = [0]*(K+1),[0]*(K+1)
    for i in range(R+1):
        paired[tri(i+1)] += (1-2*(i%2))*pow(Z,-b*i,M)*geometric(Z,b*(2*i+1),M)
    for r in range(1,R+1):
        for j in range(K//(1<<(r.bit_length()-1))+1):
            e = tri(r+1)+r*j
            if e<=K:
                rest[e] += (1-2*(r%2))*(pow(Z,j,M)-pow(Z,-1-j,M))
    result = [(x+y)%M for x,y in zip(paired,convolution(theta(pow(Z,b,M)),rest))]
    assert convolution(theta(Z),result)==convolution(lam,theta(pow(Z,b,M)))
    if Z%M==1:
        assert result==[b*x%M for x in lam]


def main():
    from random import Random
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rng = Random(501)
    count = 0
    for M in (9,25,49,121,125,343,1009,15,35):
        units = [i for i in range(1,M) if gcd(i,M)==1]
        for j in range(24):
            n = rng.randrange(1,600)
            a,q,z = [rng.choice(units) for _ in range(3)]
            if j%3==0:
                q,z = 1,1
            L = rng.choice([1,0,13,2**40+7])
            assert blocks(n,a,q,z,L,M)==direct(n,a,q,z,L,M)
            count += 1
    print("Block comparisons:",count)
    count = 0
    for p,k in [(3,3),(5,2),(7,1),(11,3)]:
        M = p**k
        for Z in (1,2,1+p,M-1):
            for q in (1,2,1+p):
                for K,b in [(0,1),(4,3),(12,5),(21,7)]:
                    assert rectangular(K,b,q,Z,p,k)==literal(K,b,q,Z,M)
                    formal(K,b,Z,M)
                    count += 1
    print("Literal comparisons with formal checks:",count)
    for K in (10**4,10**6,10**8):
        args = K,101,6,26,5,4
        value = rectangular(*args)
        assert value==rectangular(*args,method=direct)
        print("K, value checked by direct geometric sums:",K,value)
    K,b,q,p,k = 10**12,100003,19,101,3
    for Z in (1,102,43):
        v = rectangular(K,b,q,Z,p,k)
        w = rectangular(K,b,q,pow(Z,-1,p**k),p,k)
        assert (v-pow(Z,b-1,p**k)*w)%(p**k)==0
        print("K, Z, reciprocal check value:",K,Z,v)


if __name__=='__main__':
    main()
