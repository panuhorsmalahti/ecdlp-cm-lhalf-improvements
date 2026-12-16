"""Aligned Tate cone comparisons with arbitrary digitwise quadratic phases."""
from collections import Counter
from itertools import product
from random import Random


def ap(lo, hi, residue, P):
    first = lo + (residue-lo) % P
    return first, max(0, (hi-first)//P+1)


def positive_ramp(start, count):
    """Sum max(start+i,0) for 0 <= i < count."""
    def tri(n):
        return n*(n+1)//2 if n > 0 else 0
    return tri(start+count-1)-tri(start-1)


def transitions(B, P, left, right, carry):
    """Counts for floor((x-y+carry)/B), partitioned by digit residues."""
    L = B//2
    for r in range(P if left else 1):
        a, n = ap(-L,L,r,P) if left else (0,1)
        if not n:
            continue
        for s in range(P if right else 1):
            b, m = ap(-L,L,s,P) if right else (0,1)
            if not m:
                continue
            # For x=a+iP the number of admissible y is clamp(t+i,0,m).
            t = (a-b+carry)//P+1
            keep = positive_ramp(t,n)-positive_ramp(t-m,n)
            assert 0 <= keep <= n*m
            if keep:
                yield r,s,0,keep
            if keep < n*m:
                yield r,s,-1,n*m-keep


def evaluate(B,M,u,v,shift,forms,external,initial=-1,ignore_nu=False,order=None):
    """Histogram restricted to B**shift * nu - k + initial >= 0.

    ignore_nu replaces nu by zero in the comparison only.
    order allows arbitrary paired positions for a strict equal-length comparison.
    forms in order nu[0:u], k[0:v]. Rows contain linear coefficient,
    binomial coefficient, symmetric off-diagonal row and external row.
    """
    assert B >= 3 and B%2 and M >= 1 and initial in (-1,0) and shift >= 0
    N = u+v
    pending = list(range(N))
    if order is not None:
        assert u==v and shift==0 and initial==-1 and not ignore_nu
        assert sorted(order)==list(range(u))
    states = {((initial if order is None else 0),(0,)*(N+external),0):1}
    widths = []
    for pos in (range(max(u+shift,v)) if order is None else order):
        left = shift <= pos < shift+u
        right = pos < v
        if not left and not right:
            continue
        ids = ([pos-shift] if left else []) + ([u+pos] if right else [])
        active = [pending.index(j) for j in ids]
        rest = [j for j in pending if j not in ids]
        keep = [pending.index(j) for j in rest] + list(range(len(pending),len(pending)+external))
        table = {c:list(transitions(B,2*M,left,right,c)) for c in (-1,0)}
        if order is not None:
            # At any cut keep the highest unequal position and its sign.
            # Encode (pos+1) with positive sign for x>y, negative for x<y.
            raw = {}
            for x,y,nc,n in transitions(B,2*M,True,True,0):
                equal = ap(-(B//2),B//2,x,2*M)[1] if x==y and nc==0 else 0
                if equal:
                    raw[x,y,0] = equal
                if n>equal:
                    raw[x,y,(-1 if nc else 1)*(pos+1)] = n-equal
            table = {}
            for c in {state[0] for state in states}:
                table[c] = [(x,y,t if abs(t)>abs(c) else c,n) for (x,y,t),n in raw.items()]
        if ignore_nu and left:
            # Process the nu digit for the phase but omit it from the comparison.
            freq = [(r,ap(-(B//2),B//2,r,2*M)[1]) for r in range(2*M)]
            table = {c:[(x,y,nc,n*m) for _,y,nc,m in transitions(B,2*M,False,right,c)
                        for x,n in freq if n] for c in (-1,0)}
        out = Counter()
        for (c,e,q),count in states.items():
            for x,y,nc,mult in table[c]:
                vals = ([x] if left else []) + ([y] if right else [])
                p = q
                nxt = [e[j] for j in keep]
                for i,(idx,z) in enumerate(zip(ids,vals)):
                    a,d,row,tail = forms[idx]
                    p += (a+e[active[i]])*z+d*z*(z-1)//2
                    p += sum(row[ids[j]]*z*vals[j] for j in range(i))
                    effects = [row[j] for j in rest]+tail
                    for j,t in enumerate(effects):
                        nxt[j] = (nxt[j]+z*t)%M
                out[nc,tuple(nxt),p%M] += count*mult
        states = out
        pending = rest
        widths.append(len({e for _,e,_ in states}))
    result = Counter()
    for (carry,e,q),c in states.items():
        valid = carry == 0 if order is None else carry > 0
        if valid:
            result[e,q] += c
    return result,widths


def brute(B,M,u,v,shift,forms,external,initial,ignore_nu=False):
    result = Counter()
    for z in product(range(-(B//2),B//2+1),repeat=u+v):
        nu = sum(t*B**i for i,t in enumerate(z[:u]))
        k = sum(t*B**i for i,t in enumerate(z[u:]))
        if B**shift*(0 if ignore_nu else nu)-k+initial < 0:
            continue
        q = sum(a*t+d*(t*(t-1)//2)+sum(row[j]*t*z[j] for j in range(i))
                for i,(t,(a,d,row,_)) in enumerate(zip(z,forms)))
        e = tuple(sum(t*f[3][j] for t,f in zip(z,forms))%M for j in range(external))
        result[e,q%M] += 1
    return result


def fixture(N,M,rng,dense):
    def coeff():
        return rng.randrange(-M,M+1)
    mat = [[0]*N for _ in range(N)]
    for i in range(N):
        for j in range(i):
            mat[i][j] = mat[j][i] = coeff() if dense else (i+1)*(j+1)
    return [(coeff(),coeff(),row,[coeff(),coeff()] if dense else [i+1,2*i+2])
            for i,row in enumerate(mat)]


def band(B,M,G,j,forms,external):
    """Middle band j or last band j=G, with identical data on both sides."""
    assert 0 <= j <= G
    u,v = j+1,2*G-j+1
    assert len(forms) == u+v
    shift = 2*(G-j)
    high,_ = evaluate(B,M,u,v,shift,forms,external)
    low,_ = evaluate(B,M,u,v,max(0,shift-2),forms,external,ignore_nu=(j==G))
    high.subtract(low)
    return high


def check_bands(rng):
    cases = 0
    for B,M,G in [(3,4,2),(5,3,1),(3,2,3)]:
        for j in range(G+1):
            u,v = j+1,2*G-j+1
            forms = fixture(u+v,M,rng,True)
            got = band(B,M,G,j,forms,2)
            want = brute(B,M,u,v,2*(G-j),forms,2,-1)
            if j < G:
                want.subtract(brute(B,M,u,v,2*(G-j-1),forms,2,-1))
            else:
                # A shift of zero with the first u digits masked in the test.
                want.subtract(brute(B,M,u,v,0,forms,2,-1,ignore_nu=True))
            assert got == want
            cases += 1
    print("Signed band comparisons:",cases)
    checked = 0
    for B,K in [(3,2),(3,20),(5,31),(7,118),(3,182)]:
        G = 0
        while B**(2*G) < 4*K:
            G += 1
        for nu in range(-K-1,K+2):
            for k in range(-K-1,K+2):
                chi = int(nu>=0)-int(k<0)
                if not chi or nu*(nu+1)//2+nu*k>K:
                    continue
                prev = int(nu>=0)
                total = 0
                for j in range(G+1):
                    x = int(B**(2*(G-j))*nu>k)
                    if j == 0:
                        assert prev-x == (nu==0 and k>=0)
                    total += prev-x
                    prev = x
                    y = int(B**(2*(G-j-1))*nu>k) if j<G else int(k<0)
                    if x != y:
                        assert abs(nu)<=B**(j+1)//2
                        assert abs(k)<=B**(2*G-j+1)//2
                assert total+prev-int(k<0)==chi
                checked += 1
    print("Support and telescoping points (including nu=0 samples):",checked)


def check_hankel():
    # One anti-diagonal in the mixed nu*k coefficient array.
    for m in (1,2,3,4):
        B,M,N = 5,3,4*m
        forms = []
        for i in range(N):
            row = [int(i+j==N-1) for j in range(N)]
            forms.append((0,0,row,[]))
        ans,widths = evaluate(B,M,2*m,2*m,0,forms,0)
        assert widths[m-1] == M**(2*m)
        order = [t for i in range(m) for t in (i,2*m-1-i)]
        faster,small = evaluate(B,M,2*m,2*m,0,forms,0,order=order)
        assert ans == faster and max(small) == M**2
        print("Anti-diagonal digits, natural peak, reordered peak:",2*m,max(widths),max(small))


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    rng = Random(20261217)
    cases = 0
    for B,M in [(3,4),(5,3),(7,6),(17,2)]:
        for u,v in [(0,3),(1,2),(2,1),(2,2),(3,2),(2,3)]:
            if B**(u+v)>100000:
                continue
            forms = fixture(u+v,M,rng,True)
            for shift in (0,1,2,4):
                for initial in (-1,0):
                    ans,_ = evaluate(B,M,u,v,shift,forms,2,initial)
                    assert ans == brute(B,M,u,v,shift,forms,2,initial)
                    if u==v and shift==0 and initial==-1:
                        assert ans == evaluate(B,M,u,v,shift,forms,2,order=list(reversed(range(u))))[0]
                    cases += 1
    print("Exact digit phase comparisons:",cases)
    check_bands(rng)
    check_hankel()
    B,M = 2**61-1,6
    u,v = 8,12
    forms = fixture(u+v,M,rng,False)
    for shift in (0,2,4):
        ans,widths = evaluate(B,M,u,v,shift,forms,2)
        # Central symmetry pairs positive and negative differences.
        ties = B**min(u,max(0,v-shift))
        assert 2*sum(ans.values())+ties == B**(u+v)
        assert max(widths) <= M
        print("B, M, digits, shift, max effects, bins:",B,M,u+v,shift,max(widths),len(ans))


if __name__ == "__main__":
    main()
