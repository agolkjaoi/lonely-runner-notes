"""Rational and integer checks for dilations.md and two-progressions.md."""

from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import gcd
from random import Random


def centered(x, denominator):
    x %= denominator
    return x if 2*x < denominator else x - denominator


def dot(a, b):
    return sum(x*y for x, y in zip(a, b))


def rank(rows):
    """Row reduction over Q using only integer operations."""
    basis = {}
    for row in rows:
        r = list(row)
        for j, u in sorted(basis.items()):
            if r[j]:
                r = [u[j]*a-r[j]*b for a, b in zip(r, u)]
        for j, x in enumerate(r):
            if x:
                basis[j] = r
                break
    return len(basis)


def check_relation(count):
    rng = Random(12182026)
    for m, L in [((1, 53), (3, 9)), ((2, 1009), (4, 13)),
                 ((6, 72, 805), (2, 4, 4)), ((2, 60, 1201), (3, 4, 4))]:
        elements = {dot(m, k): k for k in product(*(range(n+1) for n in L))}
        D = len(elements)//4
        beta_den = [4*len(m)*n for n in L]
        for Q in (97, 997, 10007):
            for i in range(120):
                p = rng.randrange(Q) if i >= 30 else i
                pairs = sorted(((p*v) % Q, v) for v in elements)
                circular = pairs[1:] + [(pairs[0][0]+Q, pairs[0][1])]
                _, v, v0 = min((y-x, b, a) for (x, a), (y, b) in zip(pairs, circular))
                w = [x-y for x, y in zip(elements[v], elements[v0])]
                theta = centered((v-v0)*p, Q)
                assert dot(w, m) == v-v0 != 0 and 4*D*abs(theta) <= Q
                assert sum(F(abs(x), b) for x, b in zip(w, beta_den)) <= F(1, 4)
                for scale in (1, 2, 4, 8):
                    rows = []
                    for d in range(1, D//scale + 1):
                        x = [centered(d*p*a, Q) for a in m]
                        if all(abs(a)*b*scale <= Q for a, b in zip(x, beta_den)):
                            assert dot(w, x) == d*theta
                            count["linear_equalities"] += 1
                            rows.append([d]+x)
                    if rows:
                        assert rank(rows) <= rank([m] + [r[1:] for r in rows])
                        count["rank_checks"] += 1


def union(intervals):
    merged = []
    for a, b in sorted(intervals):
        if not merged or merged[-1][1] < a:
            merged.append((a, b))
        else:
            merged[-1] = merged[-1][0], max(merged[-1][1], b)
    return merged


def measure(I):
    return sum((b-a for a, b in I), F(0))


def check_bohr(count):
    # The first generator is 1. Dirichlet gives w=(k,0,...) for 1<=k<=4D.
    for D in (4, 9, 17):
        for m in [(1,), (1, 37), (1, 308), (1, 77, 1405)]:
            B = [(F(0), F(1))]
            for j, v in enumerate(m):
                radius = F(1, 32*D) if not j else F(1, 18)
                B = [(max(l, (i-radius)/v), min(r, (i+radius)/v))
                     for l, r in B for i in range(v+1)
                     if v*l < i+radius and v*r > i-radius]
            for center in [F(0), F(1, 2), F(7, 13)]:
                S = union((max(F(0), l+center-j), min(F(1), r+center-j))
                          for l, r in B for j in (0, 1)
                          if r+center-j > 0 and l+center-j < 1)
                assert measure(S) == measure(B)
                preimages = [((l+j)/d, (r+j)/d) for l, r in S
                             for d in range(1, D+1) for j in range(d)]
                total = D*measure(S)
                assert measure(preimages) == total
                ratio = measure(union(preimages))/total
                assert 0 < ratio <= 1
                count["inverse_unions"] += 1
                if "min_ratio" not in count or ratio < count["min_ratio"]:
                    count["min_ratio"] = ratio


def raw_test(q, g, W1, W2, d, N, y):
    """Strict inequalities for all original velocities with t=(N+y/q)/(g*d)."""
    num = N*q*y.denominator+y.numerator
    den = g*d*q*y.denominator
    return all(q*abs(centered(num*v, den)) > den
               for speeds in (W1, W2) for v in speeds)


def check_integer_windows(count):
    # Here q is a multiple of 12 and d is prime. This provides many choices
    # of h even in the one-sided interval in the endpoint case w=0.
    for nu in range(2, 8):
        q = 12000*nu
        d = q-12
        while any(d % i == 0 for i in range(2, int(d**0.5)+1)):
            d -= 1
        for i in range(5, 12):
            a = i*q//12
            b = q-a
            for z in range(q//12, b+1, q//12):
                first = nu*q-z
                if first+b <= 2*q:
                    continue
                w = b-z
                lo, hi = max(a, first+b-nu*d), first-(nu-1)*d
                options = [h for h in range(lo+1, hi)
                           if not w or 2*h % d > first+b-nu*d]
                assert options, (q, d, a, b, z, nu)
                h = options[len(options)//2]
                N = (-pow(h, -1, d)) % d
                y = (1+F(q-d, 4*q))/nu
                assert raw_test(q, 1, range(1, a+1), range(first, first+b), d, N, y)
                count["integer_windows"] += 1
                if not w:
                    count["right_endpoint"] += 1


def check_fractional_windows(count):
    # The grid point must avoid the whole projected interval of P2.
    for H in (2, 3, 4, 5, 7):
        q = 2400
        d = next(x for x in range(q-20, q-100, -1) if x % H == 1)
        for p in range(1, H):
            if gcd(p, H) != 1:
                continue
            for a in (1300, 1600, 2000):
                b = q-a
                for offset in (0, 1, 3, 9):
                    first = offset*q//3
                    points = [(j*d-H*first) % (H*d) for j in range(H)]
                    l = max(range(H), key=lambda j: min(points[j]-H*b, H*d-points[j]))
                    slack = min(points[l]-H*b, H*d-points[l])
                    h = next((x for x in range(1, d)
                              if (x+p-l) % H == 0 and gcd(x, d) == 1), None)
                    if h is None or H*(h+2) >= slack:
                        continue
                    N = (-pow(h, -1, d)) % d
                    N += d*((pow(p, -1, H)-N) % H)
                    assert (p*N-1) % H == 0 and (N*h+1) % d == 0
                    assert raw_test(q, H, range(H, H*(a+1), H),
                                    range(H*first+p, H*(first+b)+p, H),
                                    d, N, F(1, 10000))
                    count["fractional_windows"] += 1


def check_large_offsets(count):
    # Check (5) -> (4) using arbitrary precision, including large g.
    rng = Random(20261221)
    q, d = 121, 103
    for g, first in [(1, 10**80+17), (10**45+7, 10**48+123),
                     (10**20+39, 10**100+19)]:
        for _ in range(6000):
            N = rng.randrange(1, g*d)
            if N % d == 0:
                continue
            h = (-pow(N, -1, d)) % d
            y = F(rng.randrange(1000), 40000)
            tau = F(first, g)*(N+y/q)
            n = round(tau)
            if abs(tau-n) >= F(1, 32) or n*h % d <= 70:
                continue
            assert raw_test(q, g, range(g, 61*g, g), range(first, first+61*g, g),
                            d, N, y)
            count["large_offsets"] += 1


def run():
    checks = Counter()
    check_relation(checks)
    check_bohr(checks)
    check_integer_windows(checks)
    check_fractional_windows(checks)
    check_large_offsets(checks)
    for name, value in sorted(checks.items()):
        print(f"{name}={value}")


if __name__ == "__main__":
    run()
