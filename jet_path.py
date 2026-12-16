"""Force constant Tate jets, then test the geometric recurrence at the endpoint."""
from tate_recurrence import P, K, Series, family, coordinates, lift, rank, hankel, log_table
from audit_independent import ec_mul
from sympy import Poly, symbols

T = symbols('S')


def path(F,x,u,h):
    """Polynomial in S with constant Tate unit through order h and given x at 1."""
    S,G,_,r,*_ = F
    target = G**2*coordinates(Series(u))[0]+r
    power = Series(1)
    coeffs = []
    for i in range(h+1):
        a = target.c[i]*pow(power.c[i],-1,P)%P
        coeffs.append(a)
        target = target-a*power
        power = power*S
    coeffs.append((x-sum(coeffs))%P)
    path_poly = Poly.from_list(coeffs[::-1],T,modulus=P)
    assert (int(path_poly.eval(1))-x)%P==0
    value = Series(0)
    for c in reversed(coeffs):
        value = value*S+c
    return path_poly,value


def obstruction(polys,a,b):
    """Eliminate both variable ordinates from x(P0+P2)=x(2P1)."""
    X,Y,Z = polys
    S = Poly(T,T,modulus=P)
    c = (1-S)**2*pow(4,-1,P)
    def f(x):
        return x**3+c*x**2+a*S*x+S+(b-1)*S**2
    f0,f1,f2 = map(f,polys)
    slope = 3*Y**2+2*c*Y+a*S
    delta = (X-Z)**2
    n = 4*f1*(f0+f2+(2*Y-X-Z)*delta)-slope**2*delta
    return n**2-64*f1**2*f0*f2


def order(poly):
    assert not poly.is_zero
    return min(i for (i,),v in poly.terms() if v)


def run(label,a,b,point):
    F = family(a,b)
    points = [ec_mul(5**j,point,P,a) for j in range(11)]
    assert len({Q[0] for Q in points})==11 and all(Q[1] for Q in points)
    us = [pow(5,j+1,P) for j in range(11)]
    assert len(set(us+[pow(u,-1,P) for u in us]+[1,P-1]))==24
    assert all(ec_mul(i+10*j+25*k,point,P,a) is not None
               for i in (-1,1) for j in (-1,1) for k in (-1,1))
    logs = log_table(1019)
    for h in (0,1,3,7,15,23):
        paths = [path(F,Q[0],u,h) for Q,u in zip(points,us)]
        units = [lift(a,b,F,Q[0],u,target=pair[1])
                 for Q,u,pair in zip(points,us,paths)]
        assert all(U.c[:h+1]==[u]+[0]*h for U,u in zip(units,us))
        first = [U.c[h+1]*pow(u,-1,P)%P for U,u in zip(units,us)]
        r = rank([first[i:i+6] for i in range(6)],P)
        residual = units[0]*units[2]-units[1]**2
        fail = next((i for i,x in enumerate(residual.c) if x),K+1)
        poly = obstruction([pair[0] for pair in paths[:3]],a,b)
        assert poly.eval(1)!=0 and poly.degree()<=12*max(2,h+1)
        assert order(poly)>=min(fail,K+1)>=h+1
        assert fail==h+1 and order(poly)==fail
        retained = full = 0
        assert rank(hankel(us,logs),1019)==6
        for t in range(1,P):
            values = [U.evaluate(t,K) for U in units]
            if all(values):
                retained += 1
                full += rank(hankel(values,logs),1019)==6
        print(label,h,h+1,fail,order(poly),poly.degree(),r,full,retained)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    print("model h degree_bound first_failure obstruction_order obstruction_degree next_rank full retained")
    run('j0',0,7,(3,329))
    run('j1728',1,0,(2,292))
