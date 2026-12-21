"""Finite certificates for notes/endpoint-84.md (Python 3.10+).
Floats are used for display and to propose bounds verified by integer powers.
No external packages. This is not a formal verification of the proof.
"""
from fractions import Fraction as F
from itertools import combinations_with_replacement, permutations
from math import prod, lcm, gcd, isqrt
from array import array
from bisect import bisect_left, bisect_right
from collections import defaultdict

def add(a,b): return tuple(x+y for x,y in zip(a,b))
def mul(n,a): return tuple(n*x for x in a)
def sub(a,b): return add(a,mul(-1,b))
def at(a,v): return a[0]+a[1]*v[0]+a[2]*v[1]

def split(poly,line):
    """Return closed convex pieces with line>=0, line<=0. Ignore any zero-area piece."""
    vals=[at(line,v) for v in poly]
    if min(vals)>=0: return poly,()
    if max(vals)<=0: return (),poly
    pos=[]; neg=[]
    for i,v in enumerate(poly):
        a,b=vals[i-1],vals[i]
        if a*b<0:
            z=tuple((a*w-b*u)/(a-b) for u,w in zip(poly[i-1],v))
            pos.append(z); neg.append(z)
        if b>=0: pos.append(v)
        if b<=0: neg.append(v)
    return tuple(pos),tuple(neg)

one=(1,0,0); zero=(0,0,0); X=(0,1,0); L=(0,0,1)
D=sub(one,L)
M=mul(F(1,2),add(one,L))
Bminus=add(M,L)
Bplus=add(M,one)


def twice_area(poly):
    return sum(poly[i-1][0]*y-poly[i-1][1]*x for i,(x,y) in enumerate(poly))


def addterm(poly,j,r,side):
    """Pieces for A_{r,side}(jx), where the coordinates are x and lambda."""
    Y=mul(j,X)
    if side==0:
        terms=[L,mul(r,add(Y,mul(F(1,2),D))),mul(r,sub(M,Y))]
        terms[-1]=add(terms[-1],L)
    else:
        terms=[one,mul(r,L),mul(r,sub(Y,mul(F(1,2),D))),add(one,mul(r,sub(M,Y)))]
    if max(at(terms[-1],v) for v in poly)<=0 or max(at(terms[-2],v) for v in poly)<=0:
        yield poly,zero
        return
    remaining=[(poly,terms[0])]
    for h in terms[1:]:
        nxt=[]
        for region,f in remaining:
            pos,neg=split(region,sub(f,h))
            if pos:nxt.append((pos,h))
            if neg:nxt.append((neg,f))
        remaining=nxt
    for region,f in remaining:
        left,right=split(region,sub(M,Y))
        for area,g in [(left,sub(f,sub(M,Y))),(right,f)]:
            if not area: continue
            pos,neg=split(area,g)
            if pos:yield pos,g
            if neg:yield neg,zero

def check_poly(poly, *terms):
    """Certify a sum of products of three affine factors on a convex polygon.

    Each term is (integer coefficient, f, g, h). Clear a common denominator
    across ALL the vertex values before polarization. Midpoint subdivision
    below doubles the common scale and uses only additions.
    """
    forms = {f for _, *triple in terms for f in triple}
    vals = [{f: at(f,v) for f in forms} for v in poly]
    scale = lcm(*(a.denominator for row in vals for a in row.values()))
    vals = [{f: a.numerator*(scale//a.denominator) for f,a in row.items()}
            for row in vals]

    def fun(a,b,c):
        return sum(k*a[f]*b[g]*c[h] for k,f,g,h in terms)

    def triangle(t,depth):
        if all(sum(fun(t[a],t[b],t[c]) for a,b,c in order) >= 0 for order in ORDERS):
            return
        if depth == 9 or any(fun(v,v,v) < 0 for v in t):
            raise ArithmeticError(("triangle check", poly, terms, depth))
        def pair(u,v):
            return {f: u[f]+v[f] for f in forms}
        a,b,c = t
        ab,bc,ca = pair(a,b),pair(b,c),pair(c,a)
        for q in ((pair(a,a),ab,ca),(pair(b,b),bc,ab),(pair(c,c),ca,bc),(ab,bc,ca)):
            triangle(q,depth+1)

    for j in range(1,len(poly)-1):
        triangle((vals[0],vals[j],vals[j+1]),0)


ORDERS = tuple(tuple(permutations(ids))
               for ids in combinations_with_replacement(range(3),3))


def whole_cert(*, weights=(1000,420,85,301), scale=400, check_far=True):
    """weights are scale/2 times the coefficients of I_1, I_5/6, I_1/15, d."""
    poly = tuple((F(x),F(y)) for x,y in [(F(1,12),0),(2,0),(2,1),(F(1,12),1)])
    cells = [(poly, (zero,)*6)]
    for j in range(1,25):
        for i, r in enumerate((1, 1, F(6,5), F(6,5), 15, 15)):
            nxt = []
            # No nonzero terms once j*x >= m + 1/r, for either sign.
            cutoff = 1+F(1,r)
            for reg, terms in cells:
                if all(j*v[0] >= cutoff for v in reg):
                    nxt.append((reg,terms))
                    continue
                for part, g in addterm(reg,j,r,i%2):
                    nxt.append((part, terms[:i]+(add(terms[i],g),)+terms[i+1:]))
            cells = nxt

    # Use integer coefficients for scale*lambda*5D and the subtractions.
    w1,w2,w3,wd = weights
    check(scale > 0 and scale % 2 == 0)
    head = add(mul(2*(w1+w2+w3),one), mul(2*wd,D))
    visible_x = sub(mul(5,X),mul(4,one))
    visible_l = sub(mul(5,L),mul(3,one))
    print("Geometry cells", len(cells), flush=True)
    check(len(cells) == 5319)
    check(sum(twice_area(reg) for reg, _ in cells) == twice_area(poly))
    for reg,(s,t,u,v,h,k) in cells:
        for cap,limit,bb in ((s,M,Bminus), (t,sub(mul(2,one),M),Bplus)):
            for multiple, pct in ((3,85), (6,80), (12,77)):
                part,_ = split(reg,sub(bb,mul(multiple,X)))
                if part:
                    check_poly(part, (pct,L,limit,one), (-100,X,cap,one))
        both = add(s,t)
        coeff = add(mul(w1,both),add(mul(w2,add(u,v)),mul(w3,add(h,k))))

        def translated(p, offset, floor):
            if not p:
                return
            lin = sub(head,mul(offset+floor,one))
            term = sub(coeff,mul(offset//2,both))
            check_poly(p, (1,L,lin,one), (-1,X,term,one))

        # 5D - 4.8 I_1 >= .8 for either large-R orientation.
        if check_far:
            check(scale % 5 == 0)
            far,_ = split(reg,sub(Bplus,mul(20,X)))
            translated(far,24*scale//5,4*scale//5)
        # 5D - 2 I_1 >= .5 outside the central rectangle.
        central, small_x = split(reg,visible_x)
        translated(small_x,2*scale,scale//2)
        if central:
            visible, small_l = split(central,visible_l)
            translated(small_l,2*scale,scale//2)
            if visible:
                for side,cap in enumerate((s,t)):
                    for part,second in addterm(visible,2,1,side):
                        term = sub(coeff,mul(scale,sub(cap,mul(2,second))))
                        check_poly(part, (1,L,sub(head,mul(scale,one)),one), (-1,X,term,one))

        left,right = split(reg,sub(M,X))
        for piece,line,top,bot in [
            (left,visible_x,sub(one,X),one),
            (right,sub(mul(4,L),mul(3,X)),sub(X,L),sub(mul(2,X),L))
        ]:
            if not piece:
                continue
            middle,outer = split(piece,line)
            for p,num,den in ((middle,top,bot),(outer,mul(F(1,5),one),one)):
                if p:
                    check_poly(p, (1,L,head,den), (-1,X,coeff,den), (-5*scale,L,num,one))
    print("Geometry certified",len(cells),"polygons",flush=True)


def small_divisors(n0, n1, budget):
    # budget is an upper bound in millionths for the nontrivial integral.
    limit = 5*n1//4
    divisors = [[] for _ in range(limit+1)]
    for a in range(11, limit//11+1):
        if gcd(a,6) != 1:
            continue
        for b in range(11, limit//a+1):
            if gcd(b,6) == 1:
                divisors[a*b].append(a)
    groups = defaultdict(list)
    for m, ds in enumerate(divisors):
        if ds:
            width = max(bisect_right(ds, 16*a//9)-j for j,a in enumerate(ds))
            harmonic = sum((1000+a-1)//a for a in ds)
            groups[len(ds),width].append((harmonic,m))
    for row in groups.values():
        row.sort(reverse=True)

    def primitives(t):
        p = F(4,9)*(t*t/2 + F(5,4)*t**3/3)
        q = F(4,27)*(t**3/3 + F(5,2)*t**4/4 + F(25,16)*t**5/5)
        return p, q+F(16,9)*t/n0

    p,q = primitives(F(1,5))

    if not 0 < p < F(11,1000):
        raise ArithmeticError('harmonic coefficient')
    weights=[]
    for k in range(20):
        u,v=primitives(F(k,100))
        weights.append((ceil(10**7*(p-u)),ceil(10**6*(q-v))))
    nb = largest = 0
    for (l1,w1),row1 in groups.items():
        for (l2,w2),row2 in groups.items():
            if (l1,w1) > (l2,w2):
                continue
            free = budget - weights[0][1]*min(l1*w2,l2*w1)
            for s1,A in row1:
                if 11*(w2*s1+w1*row2[0][0]) <= free:
                    break
                for s2,H in row2:
                    if 11*(w2*s1+w1*s2) <= free:
                        break
                    if A*3>H*5 or H*3>A*5 or gcd(A,H)>1:
                        continue
                    nb += 1
                    lo,hi = 3*max(A,H), 4*min(A,H)
                    score = 0
                    for a in divisors[A]:
                        # Strict inequalities 3/4 < e/a < 4/3 and
                        # 3/4 < (H/e)/(A/a) < 4/3.
                        start = bisect_right(divisors[H], (lo*a)//(4*A))
                        stop = bisect_left(divisors[H], (hi*a+3*A-1)//(3*A))
                        for e in divisors[H][start:stop]:
                            d1,d2=(max(A,H)*a,A*e)
                            m1,m2=(min(A,H)*a,A*e)
                            k=max(0, 100*(d1-d2)//(2*d1-d2) if d1>d2 else 0,
                                  100*(m2-m1)//(2*m2-m1) if m2>m1 else 0)
                            p10,q1 = weights[k]
                            score += q1 + (4*p10+10*(a+e)-1)//(10*(a+e))
                    if score > budget:
                        raise ArithmeticError(('divisor pair',A,H,score))
                    largest = max(largest,score)
    bound = F(7,450)+F(8,15*n0)+F(budget,10**6)
    if not bound < F(31,1000):
        raise ArithmeticError('total integral')
    print('Small n, evaluated pairs, max score, integral bound',
          (n0,n1),nb,largest,bound)
    return nb,largest


def check_small():
    for lo,hi,budget,pairs,maximum in [
        (60,100,0,0,0),
        (101,500,7000,421,6545),
        (501,5000,9000,9563,8791),
        (5001,170000,15300,2185943,15214),
    ]:
        check(small_divisors(lo,hi,budget) == (pairs,maximum))

def bounded_square():
    # All primes below 80, and the coefficients of the capped square test.
    p = (2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79)
    q = (1730, 2446, 3711, 2487, 3196, 3469, 3908, 4086, 4347, 4551, 4573, 4512, 4377, 4285, 4050, 3595, 3028, 2812, 2070, 1518, 1219, 195)
    U = 10000
    r = F(8995,100000)
    def check(b):
        if not b: raise ArithmeticError("capped square")
    check(tuple(k for k in range(2,80) if all(k%j for j in range(2,k)))==p)
    check(len(p)==len(q))

    def mean(off=0,on=0):
        # Set bits in off to zero, except bits in on which are set to one.
        t=[1]
        den=1
        for i,(v,j) in enumerate(zip(p,q)):
            if off>>i&1:
                if on>>i&1:
                    t=([0]*j+t)[:U]
                continue
            b=[0]*min(U,len(t)+j)
            for k,x in enumerate(t):
                b[k]+=(v-1)*x
                if k+j<U: b[k+j]+=x
            t=b
            den*=v
        return 1-F(sum((U**2-k*k)*x for k,x in enumerate(t)),den*U**2)

    M=mean()
    def gamma(v):
        if v<7: return F(73,100)
        lo,hi=0,10**8
        while lo+1<hi:
            mid=(lo+hi)//2
            if 80*mid**6<=v*10**48: lo=mid
            else: hi=mid
        check(80*lo**6<=v*10**48<80*(lo+1)**6)
        return 1-F(lo,10**8)
    g=[gamma(v) for v in p]
    for i in range(len(p)):
        check(M-mean(1<<i)>=r*g[i])
    d=F(120,1000)
    check(all(F(j,U*v)<=d*z for v,j,z in list(zip(p,q,g))[3:]))
    t=sum(g[3:])
    check(2*d*d*(1+t+t*t/2)<=r*(1+t/2))
    check(M<F(319,1000))
    check(2*(1+M)/r<F(2933,100))
    k=F(12,5)*r
    check(mean(1)>=k)
    print("Capped square mean and cost",float(M),float(2*(1+M)/r))
    absorb_small(p,q,M,k)
    tail(p,q,M)
    return p,q,r,M,k



def absorb_small(p,q,M_F,k,cap=20):
    """For 3 <= B/x <= cap, prove C_F - k C <= (M_F-k)L."""
    U=10000
    D=U**2*prod(p)
    def verify_abs(b):
        if not b:
            raise ArithmeticError("small-R quadratic absorption")
    def scale(x):
        t=x*D
        verify_abs(t.denominator==1)
        return t.numerator
    offset=scale(k)
    target=scale(M_F-k)
    n=sum(i<cap for i in p)
    large=[1]
    for v,j in zip(p[n:],q[n:]):
        row=[0]*min(U,len(large)+j)
        for i,a in enumerate(large):
            row[i]+=(v-1)*a
            if i+j<U: row[i+j]+=a
        large=row
    masks=range(1<<n)
    exact=[]
    for i in masks:
        u=sum(q[j] for j in range(n) if i>>j&1)
        z=prod(p[j]-1 for j in range(n) if i>>j&1==0)
        # atom probability times conditional mean, scaled by D
        remain=sum(a*(U**2-(l+u)**2) for l,a in enumerate(large) if l+u<U)
        exact.append(z*(U**2*prod(p[n:])-remain))
    verify_abs(sum(exact)==target+offset)
    rows=[]
    div=[sum(1<<i for i,v in enumerate(p[:n]) if j%v==0)
         for j in range(1,cap)]
    for mask in masks:
        accum=[0]*(1<<n)
        for i,x in enumerate(exact):accum[i&mask]+=x
        def entry(bits):
            t=bits&mask
            num=accum[t]*prod(v for i,v in enumerate(p[:n]) if mask>>i&1)
            den=prod(v-1 for i,v in enumerate(p[:n]) if (mask^t)>>i&1)
            verify_abs(num%den==0)
            return num//den-offset
        rows.append(tuple(entry(b) for b in div))
    for plus in (False,True):
        b=Bplus if plus else Bminus
        init=tuple((F(x),F(y)) for x,y in ((0,0),(2,0),(2,1),(0,1)))
        init,_=split(init,sub(b,mul(3,X)))
        init,_=split(init,sub(mul(cap,X),b))
        polys=[init]
        for j in range(1,cap):
            polys=[piece for poly in polys for piece,g in addterm(poly,j,1,plus)]
        verify_abs(len(polys) == (196 if plus else 401))
        verify_abs(sum(map(twice_area,polys)) == twice_area(init))
        def cached(v):
            x,l=v
            scale=lcm(x.denominator,l.denominator)
            x=int(x*scale); l=int(l*scale)
            m=scale+l
            d=scale-l
            L=3*scale-l if plus else m
            # 2 times A_+(jx) or A_-(jx) in homogeneous coordinates
            if plus:
                ay=[max(0,min(2*l,4*j*x-2*scale,m+2*scale-2*j*x))
                    for j in range(1,cap)]
            else:
                ay=[max(0,min(2*j*x-d,4*j*x-2*l,m+2*l-2*j*x))
                    for j in range(1,cap)]
            weights=[sum(a*b for a,b in zip(ay,row)) for row in rows]
            return x,l,L,weights
        cache={v:cached(v) for poly in polys for v in poly}
        def ok(a,b):
            u,l,z,A=a
            v,h,w,B=b
            return all(u*bb+v*aa<=target*(z*h+w*l) for aa,bb in zip(A,B))
        for poly in polys:
            for i,v in enumerate(poly):
                for u in poly[i:]:
                    verify_abs(ok(cache[v],cache[u]))
        print("Absorption, orientation, polygons",int(plus),len(polys))


def tail(p,q,M):
    """Use integer coefficients of the Boolean quadratic for R >= 20."""
    U=10000
    def check(b):
        if not b: raise ArithmeticError("large-R capped square")
    V=prod(p)
    y=[j*(V//v) for j,v in zip(q,p)]
    D=(U*V)**2
    J=range(len(p))
    H=sum((v-1)*t*t for v,t in zip(p,y))+sum(y)**2
    upper=((M-F(9,1000))*D*100).__floor__()
    nodes=0
    def certify(b,f,C):
        nonlocal nodes
        nodes+=1
        # C[i] is the row strictly above the diagonal.
        if b+sum(max(0,t) for t in f)+sum(max(0,w) for row in C for w in row)<=upper:
            return
        check(len(f)>0 and b<=upper)
        certify(b,f[1:],C[1:])
        certify(b+f[0],[a+u for a,u in zip(f[1:],C[0])],C[1:])
    levels={1,*p}|{p[i]*p[j] for i in J for j in range(i)}
    cuts={a*e for a in levels for e in (1,3,6,12) if a*e>=20}|{20}
    for T in sorted(cuts):
        def cap(k):
            if k>T:return 0
            if 12*k<=T:return 77
            if 6*k<=T:return 80
            if 3*k<=T:return 85
            return 100
        w=[cap(v) for v in p]
        b=H*77
        f=[(w[i]-77)*y[i]*(p[i]*y[i]+2*(sum(y)-y[i])) for i in J]
        C=[[2*y[i]*y[j]*(cap(p[i]*p[j])-w[i]-w[j]+77)
            for j in range(i+1,len(p))] for i in J]
        certify(b,f,C)
    check(len(cuts)==935)
    print("Capped square cuts, nodes",len(cuts),nodes)

def check(ok):
    if not ok:
        raise ArithmeticError("verification failed")

def ceil(x):
    return -((-x.numerator)//x.denominator)

def loglo(x):
    return F((x**256).bit_length()-1,256)

def primes(limit):
    s=bytearray(b'\x01')*(limit+1)
    for p in range(2,isqrt(limit)+1):
        if s[p]:
            s[p*p::p]=bytes((limit-p*p)//p+1)
    return (p for p in range(7,limit+1) if s[p])

rows=[(170000, 220000, 1264, 1525),
      (220000, 330000, 1273, 1525),
      (330000, 700000, 1285, 1455),
      (700000, 1800000, 1307, 1317),
      (1800000, 8000000, 1330, 1178),
      (8000000, 16000000, 1362, 214),
      (16000000, 100000000, 1375, 150),
      (100000000, None, 1404, 0)]
target=F(380,1000)
unit=10**6

def deletion(n1,omega,lam):
    weighted=lam>=F(1,100)
    last=n1 is None
    bound=(100000 if last else 1024 if weighted else 4096)
    M=0 if last else 2*lam*(loglo(5*n1//4)+F(1,256))
    check(8*omega>1 and 0<=M<F(3,5))
    L=0
    B={}
    a,b=(6*omega).as_integer_ratio()
    scale=10**7
    t=10**8
    tb=t**b
    for p in primes(bound):
        # Floating point only proposes an integer lower bound. Verify by powering.
        v=int(p**(a/b)*t)-1
        check(v>t and v**b<=p**a*tb)
        den=80*(v-t)**2
        num=min(p,80)*t*v
        check(den*585**6>num*1000**6)
        def good(j):
            return den*j**6*(scale**4-j**4)**6>num*(scale**6-j**6)**5
        lo,hi=0,4*scale//5
        while lo+1<hi:
            mid=(lo+hi)//2
            if good(mid):
                hi=mid
            else:
                lo=mid
        y=F(hi,scale)
        check(good(hi) and 0<y**6<F(1,10))
        c=y**4/(2*(1-y**4))
        L+=2*y**10*max(0,1-lam*loglo(p)/c)
        if weighted:
            B[p]=ceil(unit*min(c,lam*(loglo(p)+F(1,256)))/(1-M))
    if last:
        d=F(102,100)
        check(omega>=F(7,50) and bound**14>500**25 and bound**21>10000**25)
        check(d**6/10000<F(1,10) and 1<d*(1-d**4/500)*(1-F(1,10000)))
        check(F(1,10000)<F(585,1000)**6*(1-F(1,10000))**2)
        check(sum(gcd(i,210)==1 for i in range(210))==48)
        L+=2*d**10*(F(48,210)*F(5,2)+F(16,bound))*F(1,100)
    else:
        d=F(105,100)
        check(1024**3>160**4)
        check(F(160,159**2)<F(585,1000)**6)
        check(d**6/160<F(1,10) and 1<d*(1-d**4/32)*(1-F(1,160)))
        check(d**4/(2*(1-d**4/32))<F(64,100))
        check(F(64,100)<isqrt(bound)*lam*loglo(bound))
    print('n1',n1,'M',float(M),'L',float(L),'rho',float(M+L),'N',float(L/(1-M)),flush=True)
    check(M+L<F(4,5))
    if not weighted:
        check(M+L<F(48,100))
    return M,L,B

def prefixes(S,M,B):
    # Store additional factor with denominator unit, w0^6 with denominator D.
    D=10**7
    Z=array('I',[0])*(S+1)
    W=array('I',[D])*(S+1)
    c=F(64,100)*unit/(1-M)
    c2=ceil(c**2)
    for p in primes(S):
        z=B[p] if p<=1024 else isqrt(c2//p)+1
        for i in range(p,S+1,p):
            Z[i]+=z
        if p*p<=S:
            for i in range(p*p,S+1,p*p):
                Z[i]+=z
        if p<80:
            for i in range(p,S+1,p):
                W[i]=(W[i]*p+79)//80
    g=r=0
    G=array('Q',[0,0])
    R=array('Q',[0,0])
    U=unit**6
    for j in range(0,S+1,30):
        for k in (1,7,11,13,17,19,23,29):
            m=j+k
            if m==1 or m>S:
                continue
            b=(unit+Z[m])**6
            g+=(W[m]*b+U-1)//U
            G.append(g)
            if m<=S//7:
                z=isqrt(W[m]*D*10**6//m)+1
                r+=(z*b+1000*U-1)//(1000*U)
                R.append(r)
    return D,G,R

def kernel(J,E):
    s3=s6=F(1)
    result=[]
    for j in range(1,J+1):
        v=F(4*(J-j),4*J+j)
        t3=v**3
        t6=t3**2
        # ceil(E*(sqrt(s3)-sqrt(t3))) by separate root bounds
        h=1+isqrt((s3*E**2)//1)-isqrt((t3*E**2)//1)
        result.append((4*J-j,4*J+j,ceil(E*(s3-t3)),ceil(E*(s6-t6)),h))
        s3,s6=t3,t6
    return result

def grid(n,n1,omega,M,L,B,J=100,ratio=1000,*,ceiling=F(515,1000)):
    S=5*n1//4
    D,G,R=prefixes(S,M,B)
    a=[sum(gcd(i,30)==1 for i in range(x+1)) for x in range(30)]
    E=10**10
    kernel0=kernel(J,E)
    d=10**5
    den=5*J*d
    check(1-6*omega>=F(3,17))
    qden=5*d*n
    qpow=qden**3
    t=7*d
    gm=dm=rm=0
    while t<d*S:
        u=t+t//ratio
        g=h=r=0
        with_r=7*t<d*S
        for left,right,x,y,z in kernel0:
            j=(t*left-1)//den
            k=u*right//den
            lo=j//30*8+a[j%30]
            hi=k//30*8+a[k%30]
            m=G[min(hi,len(G)-1)]-G[lo]
            g+=x*m
            h+=y*m*m
            if with_r:
                r+=z*(R[min(hi,len(R)-1)]-R[min(lo,len(R)-1)])
        if 4*u>=qden:
            factor=d
        else:
            factor=int(d*(4*u/qden)**(3/17))+1
            check(factor**17*qpow>=d**17*(4*u)**3)
        # Upper bounds on d*H_S^6, d^2*H_D^12, and d*H_R^6.
        gm=max(gm,1+(5*d*factor*g)//(4*t*D*E))
        dm=max(dm,1+((5*d*factor)**2*h)//((4*t*D)**2*E))
        if with_r:
            rm=max(rm,1+(5*d*d*r*r)//(4*t*(E*D)**2))
        t=u
    rest=1-L/(1-M)
    print('n',n,'cert',gm,dm,rm,'est',
          (gm/d)**(1/3)/float(rest),(dm/d**2)**(1/6)/float(rest),
          (rm/d)**(1/3)/float(rest),(gm*rm/d**2)**(1/6)/float(rest),flush=True)
    check(0 < rest <= 1)
    check(max(dm,gm*rm,rm**2)<d**2*(ceiling*rest)**6)
    return gm,dm,rm

def analytic():
    check((1+F(585,1000))**3<4)
    check(2*F(1,10)**3<F(1,8))
    check(F(28,100)*target<target**2*F(9,10)**2)
    check(max(F(204,1000)*F(28,100),F(204,1000)**2)<F(25,100)**2)
    h=F(515,1000)
    r=F(25,100)/h
    check(0<r<1-F(48,100))
    check(h**3*((1+r**2)/2)**2<target**3)
    matrix_bounds(rows,target)


def matrix_bounds(bands,small_cap,n_ratio=F(1)):
    """Normal matrix estimates, retaining the specified upper bound on N/n."""
    # The periodic count has error at most two on every interval.
    residues=[i for i in range(30) if gcd(i,30)==1]
    check(len(residues)==8)
    for i,a in enumerate(residues):
        for k in range(8):
            b=residues[(i+k)%8]+30*((i+k)//8)
            check(k+1<=2+F(4,15)*(b-a))
    ps=list(primes(19))
    delta=F(4,15)*prod(1-F(1,p)+F(1,80) for p in ps)
    C=2*prod(2-F(p,80) for p in ps)
    check(delta<F(184,1000) and C<42)
    J=1024
    check(sum(F(8*(J-j),5*(4*J+j))**2*((j+1)**6-j**6)
              for j in range(J)) < J**6*F(651,10000)**2)
    check(F(8,5)*(F(1,16)-F(19,10)*F(1,320))<=F(905,10000))
    # Unweighted Schur bound for x in [i,i+1] and for x >= 100.
    for i in range(7,100):
        s=0
        for m in range(7,i+1):
            if gcd(m,30)==1:
                z=max(0,1-F(5*m,4*i),F(5*m,4*(i+1))-1)
                s+=max(0,1-4*z)
        check(s*s<80*i*F(82,1000)**2)
    check(F(5,3)*(F(4,15)*F(4,25)+F(2,100))**2<F(82,1000)**2)
    check(F(5,4)*F(82,1000)**2<F(204,1000)**3)

    for n,m,w,l in bands:
        a=3*w
        check(0 < a < 5000 and 0 < n_ratio <= 1)
        check(n_ratio**a/n**(5000-a)<small_cap**15000)
        for length,h in [(F(905,10000),F(28,100)),
                         (F(651,10000),F(25,100))]:
            for c,r,ends in [(2,F(4,15),(7,80,5000)),(42,F(184,1000),(5000,5*n//4))]:
                for t in ends:
                    B=min(1,F(t,80))*(c+r*length*t)
                    check(F(5,4*t)**a*B**5000<n**(5000-a)*h**15000)

def check_arithmetic():
    analytic()
    published = {
        170000: (3935,8595219,2229),
        220000: (4079,9228440,2290),
        330000: (4013,8940196,2132),
        700000: (3589,7149377,1659),
        1800000: (3303,6056190,1371),
    }
    check(rows[0][0] == 170000 and rows[-1][1] is None)
    check(all(a[1] == b[0] for a,b in zip(rows,rows[1:])))
    for n,m,w,l in rows:
        omega,lam=F(w,10000),F(l,100000)
        M,L,B=deletion(m,omega,lam)
        if n<8000000:
            check(grid(n,m,omega,M,L,B) == published[n])
        else:
            check(M+L < F(48,100))
    print("arithmetic bound < .380")


def area_controls():
    """Integrate the literal A by trapezoids at all line intersections.

    This tests (G7a) on both sides of its changes of formula, independently
    of the polygon routine. It is a regression test, not the general proof.
    """
    count = 0
    for r in (F(1), F(6,5), F(15)):
        for y in sorted({F(j,32) for j in range(1,33)} | {r/(r+1),1/r}):
            m = (1+y)/2
            for k,l in ((y,F(1)), (F(1),y)):
                # u = m - j*x. Include every possible change of the minimum
                # and each intersection with the two pieces of max(u,0).
                lines = [(k,0), (r*l,0), (r*l,-r), (k,r)]
                pts = {-F(2), F(0), m}
                for a,b in lines:
                    for h,d in lines + [(0,0), (0,1)]:
                        if b != d:
                            u = (h-a)/(b-d)
                            if -2 < u < m:
                                pts.add(u)
                def height(u):
                    return max(0, min(a+b*u for a,b in lines)-max(u,0))
                cuts = sorted(pts)
                area = sum((v-u)*(height(v)+height(u))/2
                           for u,v in zip(cuts,cuts[1:]))
                expected = ((1+1/r)*k*k/2 if k <= r*l/(r+1)
                            else k*l-r*l*l/(2*(r+1)))
                check(area == expected)
                count += 1
    print("Direct area controls", count)


def small_x():
    """Check the analytic bounds for 0 < x <= 1/12 in section 5."""
    d = F(301,200)
    h = F(6,11)
    # Below 6/11, use I_1 >= 0 and the errors from the heights.
    def rough(r):
        return F(1,2)-(1+1/r)*h/4-(1+r)/24
    check(F(21,10)*rough(F(6,5)) + F(17,40)*rough(F(15)) + d*(1-h) > F(4,5))
    # Above 6/11 the lower bound is concave in lambda.
    check(F(1,2)-(F(4,15)-F(15,64))*F(15,16) >= F(15,32))
    for y in (h, F(1)):
        def loss(r):
            return r/(2*(r+1))-(2*r+1)/(1152*y)
        i, j, k = (loss(r) for r in (F(1), F(6,5), F(15)))
        check(i/5 + F(21,10)*j + F(17,40)*k + d*(1-y) > F(4,5))

    # 0.77 L on both sides. Check the linear endpoints and discriminant.
    for y in (F(0), F(1,2)):
        check(1-y/4+F(1,12) < F(77,100)*(3-y)/2)
    check(1-F(1,4)+F(1,192) < F(77,100))
    for y in (F(0), F(2,5)):
        check(y+F(1,12) < F(77,100)*(1+y)/2)
    check(F(1,2)+F(5,768) < F(77,100)*F(7,10))
    check(F(615,1000)**2 < 4*F(385,1000)*(F(1,4)-F(1,384)))


def endpoint_constant():
    c = F(1,84)
    e = c/(1+c)
    a = (c+e)/(1+c)
    b = 4*(c+2*e)/(1+c)
    check((a,b) == (F(169,7225),F(1012,7225)))
    cost = F(301,40)*a + F(301,200)*b
    check(cost < F(387,1000))
    check((1+c)**2*(1-F(387,1000)+F(261,40*60)) > 60*c)
    small = cost - 2*a + (2*c+5*e)/(1+c)
    check(small < F(422,1000) < F(1,2)-F(5,2)*F(31,1000))
    geo = cost - F(24,5)*a
    prime = 2*(F(319,1000)*c+e)/((1+c)*F(8995,100000))
    check(geo < F(27455,100000) and prime < F(34196,100000))
    check(1-geo-prime == F(996941117,2599555000) > F(38350,100000) > target)
    check(F(3,20)*F(12,5)*F(8995,100000) >= F(9,1000))
    check(F(18,1000) > F(1,5)*F(8995,100000))
    check(F(27,100) < target*F(74,100) and F(63,100)**3 > F(1,4))
    print("5 ED, small-n cost, geometry, prime loss:",
          *(float(v) for v in (cost,small,geo,prime)))
    print("Adjusted lower bound", float(1-geo-prime))
    # Earlier draft, using its own D and prime-weight absorption.
    for j in (92,91):
        c = F(1,j)
        e = c/(1+c)
        a = (c+e)/(1+c)
        b = 4*(c+2*e)/(1+c)
        ed = (553*a+177*b)/500
        lower = (1-14*e)/10-F(315,20000)
        bound = 1-(373*a+177*b)/100-2*(F(319,1000)*c+e)/((1+c)*F(8995,100000))
        check((ed < lower and bound > target) if j == 92 else
              (ed > lower and bound < target))
        print("First draft, 1/"+str(j),float(ed),float(lower),float(bound))


if __name__ == "__main__":
    endpoint_constant()
    area_controls()
    small_x()
    whole_cert()
    check_small()
    bounded_square()
    check_arithmetic()
    print("All certificates passed for 1/84.")
