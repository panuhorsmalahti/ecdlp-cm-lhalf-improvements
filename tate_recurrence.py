"""Small Tate degeneration and mixed Hankel ranks. Python 3.10+."""
from collections import Counter
from audit_independent import ec_mul

P = 1093
K = 24


class Series:
    """Truncated at degree K, in increasing coefficient order."""
    def __init__(self, value):
        if isinstance(value, int):
            value = [value]
        self.c = [v%P for v in value[:K+1]] + [0]*max(0,K+1-len(value))

    def __add__(self, other):
        if isinstance(other, int):
            other = Series(other)
        return Series([a+b for a,b in zip(self.c,other.c)])

    __radd__ = __add__

    def __neg__(self):
        return Series([-v for v in self.c])

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        if isinstance(other,int):
            return Series([v*other for v in self.c])
        out = [0]*(K+1)
        for i,a in enumerate(self.c):
            if a:
                for j,b in enumerate(other.c[:K+1-i]):
                    out[i+j] += a*b
        return Series(out)

    __rmul__ = __mul__

    def __pow__(self,n):
        if n < 0:
            b = pow(self.c[0],-1,P)
            out = [b]
            for t in range(1,K+1):
                out.append(-b*sum(self.c[i]*out[t-i] for i in range(1,t+1))%P)
            return Series(out)**(-n)
        x,y = self,Series(1)
        while n:
            if n&1:
                y = y*x
            n //= 2
            if n:
                x = x*x
        return y

    def evaluate(self,node,depth):
        out = 0
        for a in reversed(self.c[:depth+1]):
            out = (out*node+a)%P
        return out


def family(a,b):
    s3,s5 = ([sum(d**j for d in range(1,n+1) if n%d==0)
              for n in range(K+1)] for j in (3,5))
    A4 = -5*Series(s3)
    A6 = Series([-(5*x+7*y)//12 for x,y in zip(s3,s5)])
    S,G,w,r,z = [Series(x) for x in (0,1,0,0,0)]
    def equations():
        a1 = 1-S
        return (a1+2*w-G, -w*a1+3*r-w*w, r*a1+2*z,
                a*S-(z+r*w)*a1+3*r*r-2*w*z-G**4*A4,
                S+(b-1)*S*S+r*a*S+r**3-r*z*a1-z*z-G**6*A6)
    for n in range(1,K+1):
        f1,f2,f3,f4,f5 = [f.c[n] for f in equations()]
        ds = -f5
        dz = f4+a*ds
        dr = -f3-2*dz
        dw = f2+3*dr
        dg = f1-ds+2*dw
        for v,t in zip((S,G,w,r,z),(ds,dg,dw,dr,dz)):
            v.c[n] = t%P
    assert S.c[1]==P-1 and all(not any(f.c) for f in equations())
    return S,G,w,r,z,A4,A6


def coordinates(U,ordinate=False):
    pos,neg = Series(1),Series(1)
    inv = U**-1
    X = U*(1-U)**-2
    Y = U**2*(1-U)**-3
    for k in range(1,K+1):
        pos,neg = pos*U,neg*inv
        for i in range(k,K+1,k):
            for j in range(K+1-i):
                x,y = pos.c[j],neg.c[j]
                X.c[i+j] = (X.c[i+j]+k*(x+y-2*(j==0)))%P
                if ordinate:
                    Y.c[i+j] = (Y.c[i+j]+k*(k-1)//2*x-k*(k+1)//2*y+k*(j==0))%P
    return X,Y


def lift(a,b,F,x,u,target=None):
    S,G,w,r,z,A4,A6 = F
    xi = u*pow(1-u,-2,P)%P
    if target is None:
        target = xi+(x-xi)*S
    U = Series(u)
    # Newton iteration on X, using U*dX/dU = 2Y+X.
    precision = 1
    while precision <= K:
        X,Y = coordinates(U,True)
        U = U - (G*G*X+r-target)*U*(G*G*(2*Y+X))**-1
        precision *= 2
    X,Y = coordinates(U,True)
    assert not any((G*G*X+r-target).c)
    assert not any((Y*Y+X*Y-X**3-A4*X-A6).c)
    y = G**3*Y+w*G**2*X+z
    assert not any((y*y+(1-S)*target*y-target**3-a*S*target-S-(b-1)*S*S).c)
    return U


def columns(a,b,point):
    assert (point[1]**2-point[0]**3-a*point[0]-b)%P==0
    F = family(a,b)
    points = [ec_mul(5**j,point,P,a) for j in range(21)]
    assert all(t and t[1] for t in points) and len({t[0] for t in points})==21
    units = [pow(5,j+1,P) for j in range(len(points))]
    assert len(set(units+[pow(u,-1,P) for u in units]+[1,P-1]))==44
    return [lift(a,b,F,t[0],u) for t,u in zip(points,units)]


def rank(rows,q):
    rows = [r[:] for r in rows]
    n = len(rows)
    h = 0
    for j in range(len(rows[0])):
        i = next((i for i in range(h,n) if rows[i][j]%q),None)
        if i is None:
            continue
        rows[h],rows[i] = rows[i],rows[h]
        z = pow(rows[h][j],-1,q)
        pivot = [(x*z)%q for x in rows[h]]
        for i in range(h+1,n):
            c = rows[i][j]
            rows[i] = [(x-c*y)%q for x,y in zip(rows[i],pivot)]
        h += 1
        if h == n:
            break
    return h


def log_table(q):
    ell = 2*q+1
    root = next(r for r in range(2,ell) if pow(r,q,ell)!=1 and pow(r,2,ell)!=1)
    logs = {pow(root,i,ell):i for i in range(ell-1)}
    assert len(logs)==ell-1 and ell>P
    assert all(q%i for i in range(2,int(q**0.5)+1))
    return logs


def hankel(values,logs):
    c = [logs[v] for v in values]
    return [c[i:i+6] for i in range(6)]


def sweep(label,units):
    # Scalar positions 0,2,...,10 and shifts 0,2,...,10.
    # The multiplier b=25 gives all three powers through b*l+k.
    powers = [[u**e for u in units[::2]] for e in (1,5,25)]
    for depth in (0,1,6,12,K):
        nodes = [[ [f.evaluate(t,depth) for f in line] for line in powers]
                 for t in range(1,P)]
        good = [node for node in nodes if all(all(line) for line in node)]
        for q in (1019,2039):
            logs = log_table(q)
            counts = [Counter() for _ in range(3)]
            stack = Counter()
            for node in good:
                blocks = [hankel(line,logs) for line in node]
                for h,block in zip(counts,blocks):
                    h[rank(block,q)] += 1
                stack[rank(sum(blocks,[]),q)] += 1
            if depth==0:
                assert all(len(h)==1 for h in counts)
            def fmt(h):
                return ','.join(f'{r}={n}' for r,n in sorted(h.items()))
            print(label,depth,2*q+1,len(good),*(fmt(h) for h in counts),fmt(stack))


def determinant(A,p):
    A = [row[:] for row in A]
    det = 1
    for j in range(len(A)):
        i = next((i for i in range(j,len(A)) if A[i][j]%p),None)
        if i is None:
            return 0
        if i!=j:
            A[j],A[i] = A[i],A[j]
            det = -det
        det = det*A[j][j]%p
        z = pow(A[j][j],-1,p)
        for i in range(j+1,len(A)):
            c = A[i][j]*z%p
            A[i] = [(x-c*y)%p for x,y in zip(A[i],A[j])]
    return det%p


def first_order(label,units,a,point):
    seq = [f.c[1]*pow(f.c[0],-1,P)%P for f in units]
    # Independent first-order expansion. S'=-1, z'=5-a, r'=-2z'.
    r1 = -2*(5-a)
    g1 = 1+6*r1
    for j,f in enumerate(units):
        u = f.c[0]
        x = ec_mul(5**j,point,P,a)[0]
        xi = u*pow(1-u,-2,P)%P
        num = xi-x-2*g1*xi-r1-u-pow(u,-1,P)+2
        assert seq[j] == num*(1-u)**3*pow(u*(1+u),-1,P)%P
    for step in (1,2):
        c = seq[::step]
        m = (len(c)+1)//2
        H = [c[i:i+m] for i in range(m)]
        det = determinant(H,P)
        assert det and rank(H,P)==m
        print(label,"first-order stride, dimension, determinant:",step,m,det)
        print("sequence",*c)


def minor_check():
    from itertools import combinations
    for desc,a,b in [("j0",0,7),("j1728",1,0)]:
        valid = []
        for x in range(P):
            rhs = (x**3+a*x+b)%P
            if pow(rhs,(P-1)//2,P)!=1:
                continue
            y = next(y for y in range(1,P) if y*y%P==rhs)
            points = [ec_mul(5**j,(x,y),P,a) for j in range(5)]
            if not all(t and t[1] for t in points) or len({t[0] for t in points})!=5:
                continue
            seq = []
            for j,t in enumerate(points):
                u = pow(5,j+1,P)
                xi = u*pow(1-u,-2,P)%P
                r1 = -2*(5-a)
                num = xi-t[0]-2*(1+6*r1)*xi-r1-u-pow(u,-1,P)+2
                seq.append(num*(1-u)**3*pow(u*(1+u),-1,P)%P)
            valid.append(seq)
        counts = []
        for r in range(1,4):
            for I in combinations(range(3),r):
                for J in combinations(range(3),r):
                    counts.append({k for k,c in enumerate(valid)
                                   if determinant([[c[i+j] for j in J] for i in I],P)==0})
        assert len(counts)==19 and len(set.union(*counts)) < len(valid)
        print(desc,"valid abscissas, singular for at least one of 19 minors:",
              len(valid),len(set.union(*counts)))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    assert rank([[i+j for j in range(6)] for i in range(6)],1019)==2
    assert rank([[int(i+j==5) for j in range(6)] for i in range(6)],1019)==6
    minor_check()
    print("family depth ell retained power1 power5 power25 stacked (rank=count)")
    for label,a,b,point in [("j0",0,7,(3,329)),("j1728",1,0,(2,292))]:
        units = columns(a,b,point)
        first_order(label,units,a,point)
        sweep(label,units)


if __name__ == "__main__":
    main()
