"""Batch many shifted slots at small truncation order, without formal logs."""
from functools import lru_cache
from itertools import product
from math import comb,isqrt,prod
from laurent_sphere import coefficients,count_sphere,evaluate
from tate_recurrence import P,Series,columns


def indices(h,K):
    if not h:
        yield ()
        return
    for i in range(K+1):
        for rest in indices(h-1,K-i):
            yield (i,)+rest


def batch(K,J,angles,bs,*,sweep=None):
    h,n = len(bs),len(angles[0])
    assert len(angles)==h and K>=1 and K<len(Series(1).c)
    assert all(len(row)==n and all(f.c[0]==pow(5,i+j+1,P)
               for i,f in enumerate(row)) for j,row in enumerate(angles))
    ids = list(indices(h,K))
    assert len(ids)==comb(K+h,h)
    pos = {v:i for i,v in enumerate(ids)}
    zero = (0,)*(K+1)
    one = (1,)+(0,)*K
    def mul(a,b):
        return tuple(sum(a[i]*b[j-i] for i in range(j+1))%P for j in range(K+1))
    # Multiply each homogeneous component in the sum of Laurent terms by
    # (1+X)^w before extracting the coefficient of X^d.
    tables = {b:coefficients(K,b) for b in set(bs)}
    @lru_cache(None)
    def slot(b,z):
        out = [[0]*(K+1) for _ in range(K+1)]
        for w,c in tables[b].items():
            for d in range(K+1):
                scale = ((comb(w,d) if w>=0 else (-1)**d*comb(d-w-1,d))*pow(z,w,P))%P
                for j,a in enumerate(c):
                    out[d][j] = (out[d][j]+scale*a)%P
        return out
    # Each nontrivial row of a single-axis translation needs a+1 entries.
    dense = comb(K+2*h,2*h)
    sparse = h*(comb(K+h,h+1)+comb(K+h-1,h))
    if sweep is None:
        sweep = sparse < dense
    axes = []
    if sweep:
        for j in range(h):
            axis = []
            for t in reversed(range(len(ids))):
                alpha = ids[t]
                a = alpha[j]
                if a:
                    axis.append((t,a,[pos[alpha[:j]+(b,)+alpha[j+1:]] for b in range(a+1)]))
            axes.append(axis)
        assert sum(len(row) for axis in axes for _,_,row in axis)==sparse
    # Translation matrices for one scalar coordinate are triangular.
    states = {(0,0,0):[one]+[zero]*(len(ids)-1)}
    peak = 1
    for i in range(n):
        normalized = [row[i]*pow(row[i].c[0],-1,P) for row in angles]
        @lru_cache(None)
        def transitions(x):
            if x==0:
                return []
            shifts = [u**x for u in normalized]
            factors = [{(a,b):tuple((comb(a,b)*v**b*(v-1)**(a-b)).c[:K+1])
                        for a in range(K+1) for b in range(a+1)} for v in shifts]
            if sweep:
                return factors
            rows = []
            for alpha in ids:
                row = []
                for beta in product(*(range(d+1) for d in alpha)):
                    c = one
                    for j,a in enumerate(alpha):
                        if a:
                            c = mul(c,factors[j][a,beta[j]])
                    row.append((pos[beta],c))
                rows.append(row)
            return rows
        out = {}
        for (used,u,v),mom in states.items():
            r = isqrt(J-used)
            for x in range(-r,r+1):
                if i+1==n and used+x*x!=J:
                    continue
                key = (used+x*x,u+x,v+(i+1)*x)
                if key not in out:
                    out[key] = [zero]*len(ids)
                dest = out[key]
                change = transitions(x)
                if x and not sweep:
                    for j,row in enumerate(change):
                        val = list(dest[j])
                        for l,c in row:
                            if mom[l]==zero:
                                continue
                            delta = mul(mom[l],c)
                            for t in range(sum(ids[j]),K+1):
                                val[t] = (val[t]+delta[t])%P
                        dest[j] = tuple(val)
                    continue
                work = mom[:]
                for axis,factors in zip(axes,change):
                    for j,a,indices_in_row in axis:
                        val = [0]*(K+1)
                        for b,l in enumerate(indices_in_row):
                            if work[l]==zero:
                                continue
                            delta = mul(work[l],factors[a,b])
                            for t in range(sum(ids[j]),K+1):
                                val[t] = (val[t]+delta[t])%P
                        work[j] = tuple(val)
                for j,row in enumerate(work):
                    dest[j] = tuple((x1+x2)%P for x1,x2 in zip(dest[j],row))
        states = out
        peak = max(peak,len(states))
    total = [0]*(K+1)
    for (_,u,v),mom in states.items():
        terms = [slot(b,pow(5,v+j*u,P)) for j,b in enumerate(bs)]
        for a,val in zip(ids,mom):
            for j,d in enumerate(a):
                val = mul(val,terms[j][d])
            for t,c in enumerate(val):
                total[t] = (total[t]+c)%P
    return total,peak,len(ids)


def direct_two(J,rows,bs):
    """Direct point enumeration using the Tate product through degree two."""
    def points(n,j):
        if n==0:
            if j==0:
                yield ()
            return
        for x in range(-isqrt(j),isqrt(j)+1):
            for tail in points(n-1,j-x*x):
                yield (x,)+tail
    def times(v,w):
        a,b,c = v
        x,y,z = w
        return a*x%P,(a*y+b*x)%P,(a*z+b*y+c*x)%P
    one = (1,0,0)
    @lru_cache(None)
    def power(i,j,x):
        return tuple((rows[j][i]**x).c[:3])
    ans = [0]*3
    for v in points(len(rows[0]),J):
        term = one
        active = [(i,x) for i,x in enumerate(v) if x]
        for j,b in enumerate(bs):
            Z = one
            for i,x in active:
                Z = times(Z,power(i,j,x))
            z,r,_ = Z
            G = (0,0,0)
            for _ in range(b):
                a0,a1,a2 = times(G,Z)
                G = ((1+a0)%P,a1,a2)
            A = z+pow(z,-1,P)
            diff = A-pow(z,b,P)-pow(z,-b,P)
            derivative = 1-pow(z,-2,P)-b*pow(z,b-1,P)+b*pow(z,-b-1,P)
            term = times(term,times(G,(1,diff-3,(A-2)*diff+r*derivative)))
        for j,c in enumerate(term):
            ans[j] = (ans[j]+c)%P
    return ans


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for label,a,c,point in [("j0",0,7,(3,329)),("j1728",1,0,(2,292))]:
        U = columns(a,c,point)
        for K,J,n,bs in [(3,2,4,[3,2]),(2,2,3,[3,3,3]),(2,4,16,[3]*6)]:
            rows = [U[i:i+n] for i in range(len(bs))]
            result,peak,dim = batch(K,J,rows,bs)
            if len(bs)<=3:
                assert result==evaluate(K,J,rows,bs)[0]
            else:
                assert result==direct_two(J,rows,bs)
            print(label,"K, slots, sphere, raw tuples, moments, peak labels, value:",
                  K,len(bs),count_sphere(n,J),prod(len(coefficients(K,b)) for b in bs),
                  dim,peak,result)


if __name__=="__main__":
    main()
