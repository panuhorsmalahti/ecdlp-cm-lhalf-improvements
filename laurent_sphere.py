"""Sum dense products of Tate quotient numerators on a whole scalar sphere."""
from itertools import product
from math import isqrt,prod
from tate_recurrence import P,Series,columns
from split_tate import reference
from tate_blocks import tri


def coefficients(K,b,p=P):
    """Solve theta(Z)*C=Lambda*theta(Z^b) in Laurent polynomials order by order."""
    lam = [1]+[0]*K
    for i in range(1,K+1):
        for _ in range(3):
            for j in range(K,i-1,-1):
                lam[j] = (lam[j]-lam[j-i])%p
    cols = {}
    R = (isqrt(8*K+1)-1)//2
    for n in range(K+1):
        row = {}
        for i in range(-R,R+2):
            t = tri(i)
            if t>n:
                continue
            sign = 1-2*(i%2)
            row[b*i] = row.get(b*i,0)+sign*lam[n-t]
            if t:
                for w,c in cols.items():
                    row[w+i] = row.get(w+i,0)-sign*c[n-t]
        # Divide by 1-Z using prefix sums, including any gaps.
        v = 0
        for w in range(min(row),max(row)+1):
            v = (v+row.get(w,0))%p
            if v:
                cols.setdefault(w,[0]*(K+1))[n] = v
        assert v==0
    assert all(cols[b-1-w]==c for w,c in cols.items())
    return cols


def evaluate(K,J,angles,bs):
    """angles[j][i] is a unit to be raised to scalar digit i in slot j."""
    assert len(angles)==len(bs)>0 and all(len(row)==len(angles[0]) for row in angles)
    assert 0<=K<len(Series(1).c)
    # Truncate all intermediate polynomials to the requested degree.
    def mul(a,b):
        if K==0:
            return (a[0]*b[0]%P,)
        out = [0]*(K+1)
        for i,x in enumerate(a):
            if x:
                for j,y in enumerate(b[:K+1-i]):
                    out[i+j] += x*y
        return tuple(v%P for v in out)
    def add(a,b):
        return tuple((x+y)%P for x,y in zip(a,b))
    zero = (0,)*(K+1)
    one = (1,)+(0,)*K
    n = len(angles[0])
    rows = []
    for units,b in zip(angles,bs):
        records = []
        for w,c in coefficients(K,b).items():
            val = next(j for j,t in enumerate(c) if t)
            plus = [tuple((u**w).c[:K+1]) for u in units]
            minus = [tuple((u**(-w)).c[:K+1]) for u in units]
            records.append((val,tuple(c),plus,minus))
        rows.append(records)
    answer = zero
    live = 0
    for terms in product(*rows):
        if sum(t[0] for t in terms)>K:
            continue
        live += 1
        coeff = one
        for _,c,_,_ in terms:
            coeff = mul(coeff,c)
        dp = [coeff]+[zero]*J
        for i in range(n):
            pos = neg = one
            for _,_,up,down in terms:
                pos,neg = mul(pos,up[i]),mul(neg,down[i])
            a = b = one
            nxt = dp[:]
            for d in range(1,isqrt(J)+1):
                a,b = mul(a,pos),mul(b,neg)
                both = add(a,b)
                for j in range(d*d,J+1):
                    nxt[j] = add(nxt[j],mul(both,dp[j-d*d]))
            dp = nxt
        answer = add(answer,dp[J])
    return list(answer),live,prod(map(len,rows))


def count_sphere(n,J):
    v = [1]+[0]*J
    for _ in range(n):
        v = [v[j]+2*sum(v[j-i*i] for i in range(1,isqrt(j)+1)) for j in range(J+1)]
    return v[J]


def check_jets(angles,bs,J):
    """Independent degree-two check using the product formula and log moments."""
    n = len(angles[0])
    assert len(bs)==2
    assert all(u.c[0]==pow(5,i+j+1,P) for j,row in enumerate(angles) for i,u in enumerate(row))
    half = (P+1)//2
    def logjet(u):
        inv = pow(u.c[0],-1,P)
        a = u.c[1]*inv%P
        return a,(u.c[2]*inv-half*a*a)%P
    # Accumulate 1, A, B, C, D, A^2, AB, B^2. The two relative logs are
    # A*t+C*t^2 and B*t+D*t^2. Index constant angles by their integer powers.
    states = {(0,0,0):(1,0,0,0,0,0,0,0)}
    for i in range(n):
        out = {}
        a,c = logjet(angles[0][i])
        b,d = logjet(angles[1][i])
        for (used,u,v),(m,A,B,C,D,AA,AB,BB) in states.items():
            r = isqrt(J-used)
            for x in range(-r,r+1):
                if i+1==n and used+x*x!=J:
                    continue
                key = (used+x*x,u+x,v+(i+1)*x)
                y,z = x*a,x*b
                mom = (m,A+m*y,B+m*z,C+m*x*c,D+m*x*d,
                       AA+2*y*A+y*y*m,AB+z*A+y*B+y*z*m,BB+2*z*B+z*z*m)
                old = out.get(key,(0,)*8)
                out[key] = tuple((w+t)%P for w,t in zip(old,mom))
        states = out
    def derivatives(z,b):
        G,H,I = [sum(i**j*pow(z,i,P) for i in range(b))%P for j in range(3)]
        alpha = z+pow(z,-1,P)
        diff = alpha-pow(z,b,P)-pow(z,-b,P)
        deriv = z-pow(z,-1,P)-b*(pow(z,b,P)-pow(z,-b,P))
        return (G,H,I*half%P,G*(diff-3)%P,
                (H*(diff-3)+G*deriv)%P,G*(alpha-2)*diff%P)
    total = [0,0,0]
    for (_,u,v),(m,A,B,C,D,AA,AB,BB) in states.items():
        g,h,i,j,k,l = derivatives(pow(5,v,P),bs[0])
        r,s,t,w,y,z = derivatives(pow(5,v+u,P),bs[1])
        total[0] += g*r*m
        total[1] += r*(h*A+j*m)+g*(s*B+w*m)
        total[2] += (r*(h*C+i*AA+k*A+l*m)+g*(s*D+t*BB+y*B+z*m)
                     +h*s*AB+h*w*A+j*s*B+j*w*m)
    return [v%P for v in total]


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for label,a,c,point in [("j0",0,7,(3,329)),("j1728",1,0,(2,292))]:
        U = columns(a,c,point)
        xs = [x for x in product(range(-1,2),repeat=3) if sum(y*y for y in x)==2]
        small = [U[:3],U[1:4]]
        for K,b in [(1,2),(4,5),(6,3)]:
            answer,live,raw = evaluate(K,2,small,[b,b])
            assert answer==reference(U,xs,K,b)
            print(label,"K b live raw result",K,b,live,raw,answer)
        # An angle equal to one has a singular formal denominator.
        const = [[Series(1)]*3]*2
        expected = [n*len(xs)%P for n in (9,-54,81,90)]
        assert evaluate(3,2,const,[3,3])[0]==expected
        large = [U[:20],U[1:21]]
        J = 12
        ans,live,raw = evaluate(2,J,large,[3,3])
        assert ans==check_jets(large,[3,3],J)
        print(label,"dense 20-digit sphere: size, live, raw, result",
              count_sphere(20,J),live,raw,ans)


if __name__=="__main__":
    main()
