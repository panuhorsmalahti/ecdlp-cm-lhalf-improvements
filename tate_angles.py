"""All coherent Tate angles and joint scalar-sphere sums over modular rings."""
from collections import defaultdict
from math import isqrt
from tate_blocks import mul, geometric, tri, rectangular


def occurrences(lo,hi,r,period):
    """Count lo <= i < hi with residue r."""
    return (hi-1-r)//period-(lo-1-r)//period


def chirp(coeff,g,Q):
    """Evaluate the coefficient vector at g^j, 0 <= j < len(coeff)."""
    m = len(coeff)
    f = [a*pow(g,-tri(i),Q)%Q for i,a in enumerate(coeff)]
    h = [pow(g,tri(i),Q) for i in range(2*m-1)]
    prod = mul(f[::-1],h,Q)
    prod += [0]*(2*m-1-len(prod))
    return [prod[m-1+j]*pow(g,-tri(j),Q)%Q for j in range(m)]


def paired(R,b,g,m,Q,weight):
    """Fold all the Laurent intervals of the zero row into m coefficients."""
    diff = [0]*(m+1)
    common = 0
    for i,w in enumerate(weight):
        n = occurrences(0,R+1,i,2*m)
        if not n:
            continue
        cycles,length = divmod(b*(2*i+1),m)
        common += w*(n*cycles+4*b*tri(n))
        start = -b*i%m
        end = start+length
        diff[start] += w*n
        if end>m:
            diff[0] += w*n
            end -= m
        diff[end] -= w*n
    coeff = []
    for x in diff[:m]:
        common = (common+x)%Q
        coeff.append(common)
    return chirp(coeff,g,Q)


def all_angles(K,b,g,s,m,Q):
    """Table C(g^t) of the rectangular representative, with q=g^s, g^m=1."""
    assert K>=0 and b>=1 and m>0 and Q>1 and pow(g,m,Q)==1
    powers = [pow(g,i,Q) for i in range(m)]
    R = (isqrt(8*K+1)-1)//2
    weight = [(1-2*(r%2))*powers[s*tri(r+1)%m]%Q for r in range(2*m)]
    A = paired(R,b,g,m,Q,weight)
    F = [0]*m
    d = 1
    while d<=R:
        L = K//d+1
        H = [0]*m
        for r,w in enumerate(weight):
            i = -s*r%m
            H[i] = (H[i]+w*occurrences(d,min(2*d,R+1),r,2*m))%Q
        G = [geometric(x,L,Q) for x in powers]
        for i,v in enumerate(mul(H,G,Q)):
            F[i%m] = (F[i%m]+v)%Q
        d *= 2
    return [A[t]*(1+(1-powers[t])*(F[t]-powers[-t]*F[-t]))%Q for t in range(m)]


def sphere(J,g,m,Q,linear,diagonal,cross,slots):
    """Sum g^phase times tables on affine forms over the whole sphere.

    Each slot is (table, offset, coefficient row). Only partial forms crossing
    the current cut are retained. The upper triangle supplies mixed terms.
    """
    n = len(linear)
    assert pow(g,m,Q)==1 and J>=0 and n>0
    ends = []
    initial = 1
    for table,offset,row in slots:
        support = [i for i,x in enumerate(row) if x%m]
        if support:
            ends.append((support[0],support[-1],table,offset,row))
        else:
            initial = initial*table[offset%m]%Q
    states = {(0,(0,)*n,()):initial}
    sizes = []
    for i in range(n):
        live = [e for e in ends if e[0]<=i<=e[1]]
        out = defaultdict(int)
        for (used,effect,partials),v in states.items():
            prior = iter(partials)
            forms = [(end,table,row[i],offset if start==i else next(prior))
                     for start,end,table,offset,row in live]
            r = isqrt(J-used)
            for x in range(-r,r+1):
                total = used+x*x
                if i==n-1 and total!=J:
                    continue
                exponent = (linear[i]+effect[0])*x+diagonal[i]*tri(x)
                value = v*pow(g,exponent%m,Q)%Q
                nextforms = []
                for end,table,c,z in forms:
                    t = (z+c*x)%m
                    if end==i:
                        value = value*table[t]%Q
                    else:
                        nextforms.append(t)
                if value:
                    tail = tuple((effect[j-i]+cross[i][j]*x)%m for j in range(i+1,n))
                    key = (total,tail,tuple(nextforms))
                    out[key] = (out[key]+value)%Q
        states = {k:v for k,v in out.items() if v}
        sizes.append(len(states))
    return states.get((J,(),()),0),sizes


def brute(J,g,m,Q,linear,diagonal,cross,slots):
    from itertools import product
    ans = count = 0
    for v in product(range(-isqrt(J),isqrt(J)+1),repeat=len(linear)):
        if sum(x*x for x in v)!=J:
            continue
        count += 1
        e = sum(a*x+d*tri(x) for a,d,x in zip(linear,diagonal,v))
        e += sum(cross[i][j]*x*v[j] for i,x in enumerate(v) for j in range(i+1,len(v)))
        val = pow(g,e,Q)
        for table,offset,row in slots:
            val = val*table[(offset+sum(x*c for x,c in zip(v,row)))%m]%Q
        ans = (ans+val)%Q
    return ans,count


def fixture(label,a,b,point):
    from tate_recurrence import columns,P
    K,g,m,q = 24,5,P-1,2
    logs = {pow(g,i,P):i for i in range(m)}
    assert len(logs)==m
    bases = [u.evaluate(q,K) for u in columns(a,b,point)[:8]]
    rows = [[logs[y] for y in bases[j:j+4]] for j in (0,2,4)]
    C = all_angles(K,25,g,logs[q],m,P)
    slots = [(C,0,row) for row in rows]
    # Extra scalar phase is synthetic. Check directly without using any logs.
    linear,diagonal = [3,-2,7,5],[2,1,-1,3]
    cross = [[(i+2)*(j-1) for j in range(4)] for i in range(4)]
    from itertools import product
    J = 9
    got,sizes = sphere(J,g,m,P,linear,diagonal,cross,slots)
    answer = count = 0
    for v in product(range(-3,4),repeat=4):
        if sum(x*x for x in v)!=J:
            continue
        count += 1
        e = sum(linear[i]*x+diagonal[i]*tri(x) for i,x in enumerate(v))
        e += sum(cross[i][j]*x*v[j] for i,x in enumerate(v) for j in range(i+1,4))
        value = pow(g,e,P)
        for j in (0,2,4):
            Z = 1
            for i,x in enumerate(v):
                Z = Z*pow(bases[j+i],x,P)%P
            value = value*rectangular(K,25,q,Z,P,1)%P
        answer = (answer+value)%P
    assert got==answer
    print(label,"points, joint value, state counts:",count,got,sizes)


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cases = 0
    for p,k,g,m in [(3,2,2,6),(5,2,2,20),(7,1,2,3),(11,1,1,1),(13,1,2,12)]:
        Q = p**k
        for s in (0,1,2,-3):
            for K,b in [(0,1),(15,5),(100,7),(400,25),(4096,29)]:
                C = all_angles(K,b,g,s,m,Q)
                for t in range(m):
                    assert C[t]==rectangular(K,b,pow(g,s,Q),pow(g,t,Q),p,k)
                    cases += 1
    print("Fixed-angle comparisons:",cases)
    from random import Random
    rng = Random(21)
    for i in range(30):
        n,Q,m,g = 5,25,20,2
        C = all_angles(150,3,g,2,m,Q)
        def row():
            return [rng.randrange(-5,6) if rng.randrange(3)==0 else 0 for _ in range(n)]
        slots = [(C,rng.randrange(m),row()) for _ in range(4)]
        args = (i%10,g,m,Q,row(),row(),[row() for _ in range(n)],slots)
        assert sphere(*args)[0]==brute(*args)[0]
    print("Mixed sphere comparisons:",30)
    fixture("j0",0,7,(3,329))
    fixture("j1728",1,0,(2,292))
    K = 10**60
    C = all_angles(K,10**20+1,2,7,100,125)
    assert all(v==pow(2,t*10**20,125)*C[-t]%125 for t,v in enumerate(C))
    print("10^60 reciprocal check, angles, checksum:",len(C),sum(C))
    n,J,Q,m,g = 40,12,125,100,2
    linear,diagonal = [1]*n,[2]*n
    cross = [[int(j==i+1) for j in range(n)] for i in range(n)]
    slots = [(C,3,[int(j==i)-int(j==i+1) for j in range(n)]) for i in range(n-1)]
    ans,sizes = sphere(J,g,m,Q,linear,diagonal,cross,slots)
    count = [1]+[0]*J
    for _ in range(n):
        count = [sum(count[t-x*x] for x in range(-isqrt(t),isqrt(t)+1)) for t in range(J+1)]
    # Independent recurrence indexed by last digit, using the fixed norm to
    # simplify the phase: x + 2*tri(x) = x^2.
    row = {(x*x,x):1 for x in range(-isqrt(J),isqrt(J)+1)}
    for _ in range(n-1):
        nextrow = defaultdict(int)
        for (used,x),v in row.items():
            r = isqrt(J-used)
            for y in range(-r,r+1):
                nextrow[used+y*y,y] += v*pow(g,x*y,Q)*C[(3+x-y)%m]
        row = {key:v%Q for key,v in nextrow.items()}
    assert pow(g,J,Q)*sum(v for (t,x),v in row.items() if t==J)%Q==ans
    print("Path fixture: points, peak states, sum:",count[J],max(sizes),ans)


if __name__=="__main__":
    main()
