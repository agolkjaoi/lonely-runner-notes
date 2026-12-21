"""Finite checks for notes/single-grid.md, sections 2, 4, 6, 8 and 10.
Run python -B checks/single_grid.py without optimization.
Only the standard library is used. The analytic implications require a proof.
"""
if not __debug__:
    raise RuntimeError("Run without -O")

from fractions import Fraction as F
from functools import cache
from itertools import combinations, product
from math import gcd, prod

def check_overlaps():
    # Exhaust all occupancy vectors with small entries, including h=0.
    total = 0
    for d in (1, 3, 5, 7, 9):
        for P in product(range(3), repeat=d):
            N = [P[h] + P[-h] for h in range(d)]
            E1 = sum(max(0, n-1) for n in P)
            E2 = sum(max(0, n-2) for n in N)
            E2 += sum(N[h] >= 1 and N[2*h % d] >= 2 for h in range(d))
            e1 = P.count(0)
            e2 = sum(N[h] == 0 and N[2*h % d] < 2 for h in range(d))
            assert E1 == sum(P)-d+e1
            assert E2 == 2*sum(P)-d+e2
            total += 1
    print(total, "occupancy vectors verified in (4)")


def check_multipliers():
    def box(n):
        return {2**i * 3**j for i in range(n) for j in range(n)}

    H, larger = box(32), box(34)
    assert all(k*h in larger for k in range(1, 5) for h in H)
    assert all(h//2 in larger for h in larger if h % 2 == 0)
    cost = len(larger) + sum(h % 2 for h in larger)
    assert cost == 1190 < 5*len(H)//4 == 1280
    print("Section 4 multiplier counts verified")


def check_shared_factors():
    # Exponent-wise bound in section 10.2, expressed without logarithms.
    total = 0
    for D in combinations((4, 6, 7, 9, 10, 11, 14, 15, 21, 25, 35, 49), 4):
        R = max(sum(d % p == 0 for d in D) for p in (2, 3, 5, 7, 11))
        for A in range(1, 181):
            assert A**R % prod(gcd(A, d) for d in D) == 0
            total += 1
    print(total, "shared factor bounds verified")


check_overlaps()
check_multipliers()
check_shared_factors()
counts = []
for p in (5, 7):
    for first in (0, 1):
        W = set(range(first, p))
        total = 0
        for size in (1, 2, 3):
            for rest in combinations(sorted(W - {1}), size - 1):
                S = {1, *rest}
                B = sorted(W - S)
                for js in product((1, 2, 3), repeat=len(B)):
                    total += 1
                    L = set(range(p))
                    for a in S:
                        D = {j*(b-a) % p for b, j in zip(B, js)}
                        if len(D) != len(B):
                            break
                        L -= D | {-v % p for v in D}
                    else:
                        if all(any(j*r % p in L for j in (1, 2, 3, 4))
                               for r in range(p)):
                            raise ArithmeticError((p, W, S, B, js, L))
        counts.append(total)
        print(p, len(W), total)
assert counts == [243, 63, 3402, 918]

# Slopes, intercepts, caps and weights of the clipped lengths in section 8.
# Column s=1 corresponds to multiples of 5.
terms = (
    ((F(9, 2), F(3, 5), F(1, 4), F(1, 6)),
     (F(30, 7), F(9, 28), F(1, 4), F(1, 6)),
     (F(30, 13), 0, F(1, 6), F(1, 3))),
    ((F(9, 2), F(3, 4), F(1, 4), F(1, 6)),
     (F(3), F(1, 4), F(1, 4), F(1, 6)),
     (F(2), 0, F(1, 6), F(1, 3))),
)


def B(s, y):
    return sum(w * min(cap, max(0, a*y-b)) for a, b, cap, w in terms[s])


expected = (
    {F(13, 180): F(10, 13), F(3, 40): F(20, 27),
     F(2, 15): F(35, 48), F(17, 90): F(25, 34)},
    {F(1, 12): F(2, 3), F(1, 6): F(7, 12), F(2, 9): F(5, 8)},
)
for s in (0, 1):
    nodes = {(b+t)/a for a, b, cap, _ in terms[s] for t in (0, cap)} - {0}
    ratios = {y: B(s, y)/y for y in sorted(nodes)}
    assert ratios == expected[s]
    print(f"B_{s}(y)/y:", ", ".join(f"{y} -> {r}" for y, r in ratios.items()))

slope = F(4, 5)*max(expected[0].values()) + F(1, 5)*F(5, 4)*max(expected[1].values())
assert slope == F(61, 78)
primes = [p for p in range(6, 31) if all(p % j for j in range(2, p))]
tail_log = F(2, 36)*(F(1, 25)+F(1, 5))
assert tail_log == F(1, 75)
upper = prod(1+F(1, p*(p-1)) for p in primes)/(1-tail_log)
assert upper == F(227253951015, 213552013312) < F(65, 61)
assert slope*upper < F(5, 6)
assert 1/(1-slope*upper) < 6
print(f"Mean slope {slope}, product <= {upper}, coefficient < 6")


@cache
def fraction(d,groups):
    # d, h denote residues mod 60. v=h+j*d has potential assignment
    # multiplier from mult. An empty mult for a candidate v<=q excludes h.
    hs=[h for h in range(60) if gcd(d,h,60)==1]
    def eligible(h):
        for j,mult in groups:
            if not mult or any((h+j*d)%k==0 for k in mult):
                return False
        return True
    return F(sum(map(eligible,hs)),len(hs))

def audit(d):
    divisible_by_five = d % 5 == 0
    if d%6==0:
        K,end=3,F(3,4)
        def c(x): return min(x,2-2*x) - (0 if divisible_by_five else F(1,10))
    elif d%3==0:
        K,end=4,F(3,4)
        def c(x): return (2-2*x)/4 if divisible_by_five else (15-14*x)/40
    else:
        assert d%2==0
        K,end=3,F(2,3)
        def c(x): return (1 if divisible_by_five else F(13,15))*(x-F(1,2))
    for k in range(3,6):
        for l in range(2,k):
            if k<2*l and k*d%l==0:
                assert k>=K and min(F(3,k),F(l,k))<=end
    # x=d/q and y=h/q. All membership tests vary on affine lines y=a+b*x.
    lines={(F(0),0),(F(0),1)}
    for j in range(6):
        lines.add((F(K),-K-j))
        for k in range(2,7):
            lines.add((F(k,2),-j))
    knots={F(1,2),F(2,3),end}
    for (a,b),(a1,b1) in combinations(lines,2):
        if b==b1:continue
        x=(a1-a)/(b-b1)
        if F(1,2)<x<end and 0<=a+b*x<=x:
            knots.add(x)
    # Length is continuous piecewise affine in x. Check every endpoint.
    for x in sorted(knots):
        cuts=sorted({a+b*x for a,b in lines if 0<=a+b*x<=x})
        length=F(0)
        for lo,hi in zip(cuts,cuts[1:]):
            y=(lo+hi)/2
            groups=[]
            for j in range(6):
                v=y+j*x
                if K*(1-x)<=v<=3:
                    mult=tuple(k for k in range(2,6) if F(k,2)<v<k)
                    groups.append((j,mult))
            length+=(hi-lo)*fraction(d,tuple(groups))
        assert length==c(x), (d,x,length,c(x))
    return len(knots)

residues = [d for d in range(60) if gcd(6,d)>1]
total = sum(audit(d) for d in residues)
assert len(residues) == 40 and total == 190
print(total, "residue and breakpoint checks passed")
