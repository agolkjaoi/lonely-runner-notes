"""Exact interval, residue and rational checks for notes/height-13-4.md.
Run python -B checks/height_13_4.py. Only the standard library is needed.
The analytic limiting arguments and the passage to separation need proof.
"""
from fractions import Fraction as F
from functools import cache
from itertools import combinations
from math import gcd, prod

if not __debug__:
    raise RuntimeError("Run without -O")

H = F(13, 4)
HALF = F(1, 2)
TWO_THIRDS = F(2, 3)
THREE_QUARTERS = F(3, 4)


@cache
def allowed_fraction(d, conditions):
    # d and h are residues modulo 12. The conditions list all admissible
    # lifts and every possible multiplier for each, before divisibility.
    eligible = [h for h in range(12) if gcd(d, h, 12) == 1]
    count = 0
    for h in eligible:
        if all(mults and all((h+j*d) % k for k in mults)
               for j, mults in conditions):
            count += 1
    return F(count, len(eligible))


def arrangement(K, lo, hi):
    # Coordinates x=d/q, y=h/q. All boundaries are of the form y=a+b*x.
    # Include y=0 and y=x. Endpoints in y have measure zero.
    lines = {(F(0), 0), (F(0), 1)}
    for j in range(7):  # j>=7 gives v/q>13/4
        lines.add((F(K), -K-j))
        for a in (F(1), F(3, 2), F(2), F(3), H):
            lines.add((a, -j))
    nodes = {lo, hi}
    for (a, b), (c, e) in combinations(lines, 2):
        if b != e:
            x = (c-a)/(b-e)
            if lo < x < hi and 0 <= a+b*x <= x:
                nodes.add(x)
    return {x: sorted({a+b*x for a, b in lines if 0 <= a+b*x <= x})
            for x in sorted(nodes)}


def length(d, K, x, cuts):
    result = F(0)
    for left, right in zip(cuts, cuts[1:]):
        y = (left+right)/2
        conditions = []
        for j in range(7):
            v = y+j*x
            if K*(1-x) <= v <= H:
                mults = tuple(k for k in (2, 3, 4) if F(k, 2) < v < k)
                conditions.append((j, mults))
        result += (right-left)*allowed_fraction(d, tuple(conditions))
    return result


def affine_pieces(g, K, lo, hi):
    cuts = arrangement(K, lo, hi)
    points = []
    for x in cuts:
        values = {length(d, K, x, cuts[x]) for d in range(12) if gcd(d, 6) == g}
        assert len(values) == 1
        y = values.pop()
        if len(points) >= 2:
            (a, b), (c, e) = points[-2:]
            if (y-e)*(c-a) == (x-c)*(e-b):
                points.pop()
        points.append((x, y))
    return points


# The horizontal coordinate is d/q. Vertical values are lengths before
# multiplying by phi(d)/d. The final component is the density modulo 6.
rows = [
    (6, 3, [(HALF, HALF), (TWO_THIRDS, TWO_THIRDS)], F(1, 6)),
    (6, 4, [(TWO_THIRDS, TWO_THIRDS), (THREE_QUARTERS, THREE_QUARTERS)], F(1, 6)),
    (2, 3, [(HALF, F(0)), (TWO_THIRDS, F(1, 6))], F(1, 3)),
    (3, 4, [(HALF, F(3, 16)), (F(5, 8), F(3, 16)), (THREE_QUARTERS, F(1, 8))], F(1, 6)),
    (1, 5, [(HALF, F(5, 24)), (F(7, 12), F(5, 36)),
            (F(5, 8), F(11, 96)), (F(13, 20), F(23, 240))], F(1, 3)),
]
local_phi = {1: F(1), 2: HALF, 3: TWO_THIRDS, 6: F(1, 3)}
pieces = []
for g, K, points, mass in rows:
    assert affine_pieces(g, K, points[0][0], points[-1][0]) == points
    for (x, a), (y, b) in zip(points, points[1:]):
        pieces.append(((y-x)*mass, local_phi[g]*min(a, b), local_phi[g]*max(a, b)))

for g in local_phi:
    points = affine_pieces(g, 4, HALF, H/4)
    minimum = min(y for x, y in points)
    assert minimum == {1: F(1, 24), 2: F(1, 8), 3: F(3, 32), 6: HALF}[g]
    assert local_phi[g]*minimum >= F(1, 24)
print("All five rows and the four K=4 minima verified")


def B(t):
    # Include the whole interval at the jump from a horizontal piece.
    return sum(w*(1 if t >= b else 0 if t <= a else (t-a)/(b-a)) for w, a, b in pieces)


nodes = {y for _, a, b in pieces for y in (a, b)} - {0}
ratios = {t: B(t)/t for t in nodes}
assert ratios == {F(1, 12): F(2, 3), F(23, 240): F(89, 138),
                  F(11, 96): F(229, 330), F(1, 8): F(281, 315),
                  F(5, 36): F(43, 50), F(1, 6): F(47, 60),
                  F(5, 24): F(121, 150), F(2, 9): F(63, 80), F(1, 4): F(34, 45)}
assert max(ratios.values()) == F(281, 315) < F(2, 3)+F(1, 4)
averaged = {t: (4*B(t)+B(5*t/4))/(5*t) for t in nodes | {4*y/5 for y in nodes}}
assert max(averaged.values()) == averaged[F(1, 8)] == F(577, 630)
print(len(nodes), "positive knots,", len(averaged), "after averaging at 5")


def moment(k, cutoff):
    primes = [p for p in range(cutoff+1, 31) if all(p % i for i in range(2, p))]
    prefix = prod(1+((F(p, p-1))**k-1)/p for p in primes)
    tail = F(k, 75)*F(31, 30)**(k-1)
    assert 0 < tail < 1
    return prefix/(1-tail)


assert moment(1, 3) < F(28, 25)
assert moment(6, 3) < 3
assert moment(1, 5)*max(averaged.values()) < F(39, 40)
assert F(2, 3)*F(28, 25)+F(3, 4)*F(12, 75)**5 < F(3, 4)
assert 3*24**6*F(1, 750)**5 < F(1, 100)
assert 1+4*(7+F(8, 100)) < 30
assert F(3, 4)*24**6*F(1, 100)**5 < F(1, 50)
for f, bound in [(F(1, 100), F(9, 10)), (F(1, 300), F(1, 100))]:
    assert F(3, 5)*F(3, 16)*(64*F(51, 50))**6*f**5 < bound
assert 1+12*F(28, 25)*F(51, 50)*F(100, 99) < 16
assert 3*(21*16)**6*F(1, 3000)**5 < 1
print("All moment bounds and the 1/3000 implication verified")


def upper_windows(q, d):
    # Auxiliary test of injectivity and the possible marked speeds.
    assert q < 2*d < 2*q
    used = set()
    for w in range(q+1, 2*q-d):
        if gcd(w, d) != 1 or (d % 2 and w % 4):
            continue
        if (d % 3 and (w+d) % 3) or (d % 3 == 0 and 2*w >= 3*q-d):
            continue
        for k in (1, 2):
            for v in range(k*w % d, 13*q//4+1, d):
                if not k*q-d <= F(v, 2) <= k*q+d:
                    continue
                assert v > q and v not in used, (q, d, v, w, k)
                used.add(v)
                if v < 2*q and v % 2 == 0:
                    assert d % 2 and v == w and v % 4 == 0 and 2*v < 3*q
                if 2*q < v < 3*q:
                    assert v % 3
    return len(used)


count = sum(upper_windows(q, d) for q in range(3, 151) for d in range(q//2+1, q))
assert count == 70158
print(count, "candidate incidences verified in upper windows")


def lower_windows(q, d):
    # Units h hit by a given speed, counted directly rather than bounded
    # in advance by the multiplier. All coordinates use a common scale q.
    assert 2*d < q
    units = [h for h in range(d) if gcd(h, d) == 1]
    multiplicities = [[sum((j*h-r) % d == 0 for h in units) for r in range(d)]
                      for j in range(4)]
    for v in range(1, 13*q//4+1):
        if 7*d >= q:
            weight = sum(multiplicities[j][v % d] for j in (1, 2, 3)
                         if abs(v-2*j*q) <= 2*d)
            assert not weight or v > q
            assert weight*q <= 7*d
        else:
            # The numerator is the covered length in units of 1/(4*v).
            hits = 0
            for j in (1, 2, 3):
                low = max(2*v, 4*(j*q-d))
                high = min(3*v, 4*(j*q+d))
                hits += max(0, high-low)*multiplicities[j][v % d]
            assert not hits or v > q
            assert hits*q <= 7*d*v
    return 13*q//4


count = sum(lower_windows(q, d) for q in range(3, 81) for d in range(1, (q+1)//2))
assert count == 274040
print(count, "speed tests in lower windows")


def central_windows(q, d):
    # Section 7.1 uses the entire interval of units, without filters on w.
    uses = {}
    for w in range(q+1, 2*q-d):
        if gcd(w, d) > 1:
            continue
        for j in (1, 2):
            for v in range(j*w % d, 13*q//4+1, d):
                if abs(v-2*j*q) <= 2*d:
                    assert v > q
                    uses[v] = uses.get(v, 0)+1
                    assert uses[v] <= 3
    return sum(uses.values())


count = sum(central_windows(q, d) for q in range(3, 151)
            for d in range(q//2+1, 13*q//16+1))
print(count, "candidate incidences verified for (21)")
