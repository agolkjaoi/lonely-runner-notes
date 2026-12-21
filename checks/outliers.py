"""Exact checks of the elementary steps in outliers.md (Python 3.10+)."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import floor, gcd, prod
from random import Random


def clearance(x):
    return min(x % 1, -x % 1)


def range_is_safe(v, left, right, q):
    """Every t in the closed interval has ||v t|| >= 1/q."""
    m = floor(v * left)
    return m + F(1, q) <= v * left and v * right <= m + 1 - F(1, q)


def split(V, g):
    q = len(V) + 1
    assert q >= 3 and len(set(V)) == len(V) and min(V) > 0 and g > 0
    model = {g * i for i in range(1, q + 1)}
    holes = {v // g for v in model.difference(V)}
    outside = {F(v, g) for v in V if v not in model}
    marks = {}
    for p in outside:
        if p.denominator != 1:
            continue
        b = (int(p) + q - 1) // q
        if p % b == 0 and int(p) // b in holes:
            u = int(p) // b
            marks[u] = min(marks.get(u, b), b)
    return q, holes, outside, marks


def window(q, u, marks):
    assert 1 <= u < q
    if u in marks:
        return F(1, marks[u])
    return min(F(1, 2), F(q - u, q))


def choice(q, u, a, Y):
    if u == 1:
        return True
    s = q - u
    x = q - (q + pow(a, -1, u)) % u
    assert s < x <= q and (a * x + 1) % u == 0
    return 11 * Y * x <= 10 * s


def try_windows(V, g):
    """Try three rational samples per window. None is inconclusive."""
    q, holes, outside, marks = split(V, g)
    for u in sorted(holes, key=lambda u: (u in marks, -u)):
        Y = window(q, u, marks) if u < q else F(0)
        for a in range(u):
            if gcd(a, u) != 1 or (u < q and not choice(q, u, a, Y)):
                continue
            for j in range(g):
                N = a + u * j
                for y in (21 * Y / 20, Y, 11 * Y / 10) if Y else (Y,):
                    t = (N + y / q) / (g * u)
                    if all(clearance(v * t) >= F(1, q) for v in V):
                        return t
    return None


def check_marks_and_zeros(V, g, counts):
    q, holes, outside, marks = split(V, g)
    assert len(holes) == len(outside) + 1
    brute = {}
    for p in outside:
        if p.denominator == 1:
            hits = [u for u in holes if p % u == 0 and p * (q - u) < q * u]
            assert len(hits) <= 1
            for u in hits:
                b = int(p) // u
                brute[u] = min(brute.get(u, b), b)
    assert marks == brute
    f = sum(v.denominator > 1 for v in outside)
    assert len(holes) - len(marks) >= 1 + f
    weight = F(0)
    for u in holes - {q}:
        Y = window(q, u, marks)
        divisors = []
        for v in outside:
            p, h = v.as_integer_ratio()
            if p % u == 0 and p * Y < h * u:
                assert h > 1 and gcd(h, u) == 1
                weight += F(1, h)
                divisors.append(h)
        if not divisors:
            continue
        bound = prod(F(h - 1, h) for h in divisors)
        for a in range(u):
            if gcd(a, u) == 1:
                hits = sum(all((a + u*j) % h for h in divisors) for j in range(g))
                assert hits >= g * bound
                counts["zero_avoidance"] += 1
                if len(set(divisors)) >= 2:
                    counts["multiple_denominators"] += 1
    assert weight <= 2 * f
    counts["configurations"] += 1


def check_regular(counts):
    for q in range(3, 39):
        for u in range(1, q):
            s = q - u
            for b in [0] + [b for b in range(2, (q-1)//s + 1) if b*u > q]:
                Y = window(q, u, {u: b} if b else {})
                for a in range(u):
                    if gcd(a, u) != 1 or not choice(q, u, a, Y):
                        continue
                    left = (a + Y/q)/u
                    right = (a + 11*Y/(10*q))/u
                    assert all(range_is_safe(m, left, right, q)
                               for m in range(1, q+1) if m != u)
                    counts["regular_intervals"] += 1


def check_probability(rng, counts):
    # Integrate the exact bad y-length, by enumerating N mod hu and Z in (5).
    for _ in range(1600):
        q = rng.randrange(45, 601)
        u = rng.randrange(1, q)
        h = rng.randrange(1, 18)
        p = rng.randrange(q+1 if h == 1 else 1, 90*q)
        while gcd(p, h) > 1:
            p += 1
        Y = rng.choice([min(F(1, 2), F(q-u, q)), F(1, rng.randint(2, 50))])
        lo, hi = p * Y/q, p * 11*Y/(10*q)
        rad = F(h*u, q)
        residues = Counter((-p*N) % (h*u) for N in range(h*u) if gcd(N, u) == 1)
        measure = F(0)
        for Z in range(floor(lo-rad), floor(hi+rad)+1):
            if not Z:
                continue
            length = max(F(0), min(hi, Z+rad) - max(lo, Z-rad))
            measure += length * residues[Z % (h*u)]
        phi = residues.total() // h
        prob = measure / ((hi - lo) * h * phi)
        assert 0 <= prob <= min(1, F(44*u, q*phi))
        counts["nonzero_probability"] += 1
        if prob and 44*u < q*phi:
            counts["nontrivial_bounds"] += 1


def check_congruence(counts):
    # In section 4 the proof only needs xi <= H. Use xi=H for stronger tests.
    for q, B in [(1201, 3), (2520, 5), (4093, 7), (10007, 11)]:
        H = F(1, 10*B)
        P = prod(range(2, B+1))
        for s in range(1, int(H*q/2)+1):
            u = q - s
            for b in range(2, (q-1)//(10*B*s)+1):
                for x in range(s+1, 10*b*s//11+1):
                    if gcd(x, P*u) != 1:
                        continue
                    a = (-pow(x, -1, u)) % u
                    # Common denominator for the two interval endpoints.
                    den = 10 * b * q * u
                    left_num = 10 * b * q * a + 10
                    right_num = left_num + 1
                    for bp in range(2, B+1):
                        for sp in range((q-1)//(10*B)+1):
                            v = bp * (q-sp)
                            # Z=0 may occur in this synthetic test if the
                            # smaller multiplier would replace the chosen b.
                            if v % u == 0 and v//u < b:
                                continue
                            m = v * left_num // den
                            assert m * den + den // q <= v * left_num
                            assert v * right_num <= (m + 1) * den - den // q
                            counts["short_window_checks"] += 1


def allowed_intervals(V):
    """Complement of the union of closed forbidden intervals, up to endpoints."""
    q = len(V) + 1
    forbidden = sorted((F(q*j-1, q*v), F(q*j+1, q*v))
                       for v in V for j in range(v+1))
    start = F(0)
    for left, right in forbidden:
        if start < left:
            yield start, left
        start = max(start, right)
    assert start >= 1


def check_density(counts):
    for q in range(8, 45):
        for k in range(1, q//8+1):
            V = list(range(1, q-k)) + [2*(q-d) for d in range(1, k+1)]
            intervals = list(allowed_intervals(V))
            measure = sum((r-l for l, r in intervals), F(0))
            assert measure <= 12*F(k, q)**2
            counts["upper_bounds"] += 1
            if q in (16, 32, 40) and k == q//8:
                print(f"q={q}, k={k}, D={measure}, D/(k/q)^2={measure/F(k,q)**2}")
    for g in (1, 2, 3, 6):
        for q in range(4, 21):
            V = [g*v for v in range(2, q-1)] + [2*g*(q-1), q*g+1]
            intervals = list(allowed_intervals(V))
            measure = sum((r-l for l, r in intervals), F(0))
            _, holes, _, marks = split(V, g)
            windows = []
            contribution = F(0)
            for u in holes - {q}:
                Y = window(q, u, marks)
                length = Y/(10*g*q*u)
                phi = sum(gcd(a, u) == 1 for a in range(u))
                good = F(0)
                for N in range(g*u):
                    if gcd(N, u) != 1:
                        continue
                    left = (N + Y/q)/(g*u)
                    right = left + length
                    windows.append((left, right))
                    for l, r in intervals:
                        good += max(0, min(r, right)-max(l, left))
                probability = good / (g*phi*length)
                assert 0 <= probability <= 1
                contribution += Y*probability*phi/(10*q*u)
            windows.sort()
            assert all(r < l for (_, r), (l, _) in zip(windows, windows[1:]))
            assert 0 <= contribution <= measure
            counts["density_checks"] += 1


def check():
    counts = Counter()
    rng = Random(20261221)
    check_regular(counts)
    check_probability(rng, counts)
    check_congruence(counts)
    check_density(counts)
    for g in (1, 2, 3, 6):
        for n in range(2, 8):
            for V in combinations(range(1, 12), n):
                check_marks_and_zeros(V, g, counts)
    for _ in range(600):
        q = rng.randint(4, 48)
        g = rng.choice([1, 2, 6, 12, 30])
        V = rng.sample(range(g, (q+1)*g, g), q-1-rng.randint(1, q-2))
        while len(V) < q-1:
            v = rng.choice([rng.randint(1, 5*g*q), rng.randint(10**25, 10**40)])
            if v not in V:
                V.append(v)
        check_marks_and_zeros(V, g, counts)
    for g in (6, 12, 30, 60):
        check_marks_and_zeros([g//2, g//3, g//6, 2*g, 3*g, 4*g], g, counts)
    print(dict(sorted(counts.items())))


def demo():
    q, g = 101, 6
    V = [g*i for i in range(1, q+1) if i not in {1, 67, 86, 92, 95, 99}]
    V += [g//2, g//3, g*2*99, g*3*95, 10**80+7]
    t = try_windows(V, g)
    assert t is not None and len(V) == q-1
    distance = min(clearance(v*t) for v in V)
    assert distance >= F(1, q)
    print(f"q={q}, g={g}, t={t}, min_distance={distance}, target=1/{q}")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    if parser.parse_args().check:
        check()
    demo()
