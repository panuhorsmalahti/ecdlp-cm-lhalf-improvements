"""Certify separated rank of truncated, shifted Tate products on two digit blocks."""
from math import comb,prod
from itertools import product
from angle_moments import batch,indices
from tate_recurrence import P,columns,rank
from laurent_sphere import coefficients


def multiply(x,y):
    return tuple(sum(x[i]*y[j-i] for i in range(j+1))%P for j in range(len(x)))


def raised(x,n):
    out = (1,)+(0,)*(len(x)-1)
    for _ in range(n):
        out = multiply(out,x)
    return out


def direction_columns(units,h,offset):
    return [[units[offset+i+j]*units[offset+i+j+2]*units[offset+i+j+1]**-2
             for i in range(h)] for j in range(h)]


def gram(a,b,h,bs,ids):
    # Independent formula via the leading characters on the rectangular box.
    rows = []
    for w in product(*(range(d) for d in bs)):
        def powers(c):
            x = [sum(w[j]*c[j][i] for j in range(h))%P for i in range(h)]
            return [prod(pow(t,e,P) for t,e in zip(x,v))%P for v in ids]
        rows.append((powers(a),powers(b)))
    return [[sum(x[i]*y[j] for x,y in rows)%P for j in range(len(ids))]
            for i in range(len(ids))]


def certificate(units,h,L,b,step=1):
    ids = list(indices(h,L))
    K = 2*L
    one = (1,)+(0,)*K
    left,right = [direction_columns(units[::step],h,r) for r in (0,h+2)]
    assert all(f.c[0]==1 for side in (left,right) for row in side for f in row)
    a,c = [[[v.c[1] for v in row] for row in side] for side in (left,right)]
    assert rank(a,P)==rank(c,P)==h
    tables = coefficients(K,b)
    # Construct the actual matrix of series values before taking differences.
    def oriented(side):
        return [[prod((v**d for v,d in zip(row,alpha) if d),start=units[0]**0)
                 for row in side] for alpha in ids]
    U,V = oriented(left),oriented(right)
    def slot(z):
        plus,minus = (tuple(f.c[:K+1]) for f in (z,z**-1))
        out = [0]*(K+1)
        for w,coef in tables.items():
            value = multiply(coef,raised(plus if w>=0 else minus,abs(w)))
            out = [(x+y)%P for x,y in zip(out,value)]
        return out
    def entry(u,v):
        out = one
        for x,y in zip(u,v):
            out = multiply(out,slot(x*y))
        return out
    F = [[entry(u,v) for v in V] for u in U]
    D = [[(i,(-1)**(sum(v)-sum(x))*prod(comb(t,d) for t,d in zip(v,x)))
          for i,x in enumerate(ids) if all(t>=d for t,d in zip(v,x))] for v in ids]
    leading = []
    for u,du in zip(ids,D):
        row = []
        for v,dv in zip(ids,D):
            t = sum(u)+sum(v)
            coeff = [sum(r*s*F[i][j][k] for i,r in du for j,s in dv)%P
                     for k in range(t+1)]
            assert not any(coeff[:t])
            row.append(coeff[t])
        leading.append(row)
    assert leading==gram(a,c,h,[b]*h,ids)
    size = comb(h+L,h)
    actual = rank(leading,P)
    assert actual==size if b>L else actual<size
    print("stride h L b matrix rank:",step,h,L,b,size,actual)
    # Restrict both sides to one squared norm and isolate a single coefficient.
    groups = {}
    for i,alpha in enumerate(ids):
        x = [0]* (h+2)
        for j,t in enumerate(alpha):
            x[j] += t
            x[j+1] -= 2*t
            x[j+2] += t
        groups.setdefault(sum(d*d for d in x),[]).append(i)
    choices = [(rank([[F[i][j][t] for j in block] for i in block],P),norm,t,len(block))
               for norm,block in groups.items() for t in range(K+1)]
    print("same-norm witness: rank, half norm, degree, size:",*max(choices))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    for label,a,c,point in [("j0",0,7,(3,329)),("j1728",1,0,(2,292))]:
        print(label)
        units = columns(a,c,point)
        for args in [(2,3,5),(2,2,3,2),(3,3,5),(3,2,2)]:
            certificate(units,*args)
        for K,h in [(2,3),(4,2),(5,3),(6,4)]:
            rows = [units[i:i+3] for i in range(h)]
            first = batch(K,2,rows,[3]*h,sweep=False)
            second = batch(K,2,rows,[3]*h,sweep=True)
            assert first==second
            print("K h dense pairs sweep pairs:",K,h,comb(K+2*h,2*h),
                  h*(comb(K+h,h+1)+comb(K+h-1,h)))


if __name__=="__main__":
    main()
