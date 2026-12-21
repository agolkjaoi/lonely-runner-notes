"""Exact finite checks for notes/supplement.md. Run with Python 3.10+."""

from fractions import Fraction as F
from itertools import combinations, combinations_with_replacement, product
from math import ceil, comb, floor, gcd, isqrt

from outliers import allowed_intervals
from prefix import energy, unsigned_sums
from resonance import gram, trace


def check_constants():
    # Lower bound on integral from a to 1/4 using pi < 22/7.
    b = F(22, 7)
    for divisor, threshold in [(15, 400), (14, 1500)]:
        a = F(1, divisor) + F(1, threshold)
        assert b*a < F(1, 4)
        lower = 1/(b*b*a) - 1/b + 5*a/8 - F(1, 4)
        upper = 1 - F(1, divisor) + F(1, threshold)
        if divisor == 15:
            assert lower == F(18101569, 19282560)
            assert upper < F(936, 1000) < F(938, 1000) < lower
        else:
            lower += (1 - F(4, divisor)) * (1/b - F(1, 4))
            assert lower - upper == F(216153, 366388000)
        print(f"k=floor(n/{divisor}), n>={threshold}, rational margin {lower-upper}")


def blocked(d, speed, r, x):
    """Positive-length pieces where ||d + speed*z|| <= r on [-x,x]."""
    for j in range(ceil(d-speed*x-r), floor(d+speed*x+r)+1):
        left = max(-x, (j-d-r)/speed)
        right = min(x, (j-d+r)/speed)
        if left < right:
            yield left, right


def check_windows():
    slow = fast = 0
    for n in (5, 6, 11, 50, 400, 1500):
        r = F(1, n)
        L = F(1, 2) - r
        for d in (F(0), r/2, r, 3*r/2, F(1, 3), L, F(1, 2)):
            for speed in (F(1, 20), F(1, 2), F(99, 100), F(1)):
                # Integrate the rational majorant used in (3), without
                # the common factor max(r,d)^2*cot(pi*max(r,d))^2.
                def primitive(z):
                    return z/(r*(r+abs(z)))

                for x in (F(1, 4), L):
                    total = F(0)
                    for left, right in blocked(d, speed, r, x):
                        if d > r:
                            assert right <= 0 and (d-r)/speed <= -right <= -left <= (d+r)/speed
                        total += primitive(right) - primitive(left)
                    assert total * max(d, r)**2 <= 2*r
                    slow += 1
            for speed in (F(101, 100), F(3, 2), F(2), F(201, 100), F(9), F(137, 3)):
                for x in (r, F(1, 4), (L+F(1, 4))/2, L):
                    length = sum((b-a for a, b in blocked(d, speed, r, x)), F(0))
                    assert length <= 2*r*ceil(2*x*speed)/speed <= 2*r*max(1, 4*x)
                    fast += 1
    print(f"Window tests: {slow} slow, {fast} fast")


def check_parity():
    total = free = 0
    for m in range(2, 7):
        for S in combinations(range(1, 10), m):
            odd = any(sum(e) % 2 and sum(a*v for a, v in zip(e, S)) == 0
                      for e in product((-1, 0, 1), repeat=m))
            B, G, _ = gram(S)
            B_plus = energy(unsigned_sums(S))
            assert (B == B_plus) == (not odd)
            assert trace(G) <= m*B_plus
            if not odd:
                assert trace(G) <= m*B
                free += 1
            total += 1
    print(f"Parity tests: {total} subsets, {free} without an odd relation")


def has_relation(u, v, w, bound):
    # Fix a > 0 by reversing signs, then solve b*v = -a*u (mod w).
    d = gcd(v, w)
    step = w//d
    inv = pow(v//d, -1, step)
    for a in range(1, bound+1):
        if a*u % d:
            continue
        first = (-(a*u//d)*inv + bound) % step - bound
        for b in range(first, bound+1, step):
            c, rem = divmod(-a*u-b*v, w)
            assert rem == 0
            if b and 0 < abs(c) <= bound:
                assert a*u+b*v+c*w == 0
                return True
    return False


def check_sidon():
    # Independently counted by testing a*u +/- b*v against the multiples
    # of w for 1 <= a,b <= 3*p, excluding a zero multiple.
    expected_missing = {37: 71, 41: 84, 43: 12, 47: 86}
    for bound in (1, 2, 3):
        allowed = [i for i in range(-bound, bound+1) if i]
        for u, v, w in combinations(range(1, 13), 3):
            brute = any(a*u+b*v+c*w == 0 for a, b, c in product(allowed, repeat=3))
            assert has_relation(u, v, w, bound) == brute
    count = 0
    for p in range(37, 201):
        if any(p % i == 0 for i in range(2, isqrt(p)+1)):
            continue
        v = [2*p*i + i*i % p for i in range(p)]
        assert len({u+w for u, w in combinations_with_replacement(v, 2)}) == comb(p+1, 2)
        assert v[4]+v[5] == v[1]+v[2]+v[6]
        den = 2*p*p+2
        assert min(min(u, den-u) for u in v[1:]) == 2*p+1
        assert p*(2*p+1) > den
        count += 1
        if p in expected_missing:
            # Triples containing an exceptional pair may still have a relation.
            pairs = {(u, w) for u, w in combinations(v[1:], 2) if w//gcd(u, w) <= 3*p}
            missing = 0
            for triple in combinations(v[1:], 3):
                if not has_relation(*triple, 3*p):
                    assert any(pair in pairs for pair in combinations(triple, 2))
                    missing += 1
            assert missing == expected_missing[p]
            print(f"p={p}: {missing} of {comb(p-1, 3)} triples lack a relation")
    print(f"Sidon and distance tests: {count} primes")


def density(V):
    return sum((b-a for a, b in allowed_intervals(V)), F(0))


def outlier_count(V):
    q = len(V)+1
    return min(sum(v % g != 0 or v > g*q for v in V) for g in range(1, max(V)+1))


def check_density():
    total = examples = 0
    for q in range(3, 7):
        for V in combinations(range(1, 2*q+1), q-1):
            D = density(V)
            assert D <= F(2*(outlier_count(V)+1), q)
            for g in (2, 3):
                W = {v//g for v in V if v % g == 0 and v <= 2*q*g}
                e = len(V)-len(W)
                W.update(sorted(set(range(1, 2*q+1))-W)[:e])
                assert len(W) == q-1 and density(W) <= D + F(2*e, q)
                total += 1
    for q in range(8, 45):
        for k in range(1, q//8+1):
            V = [*range(1, q-k), *(2*(q-d) for d in range(1, k+1))]
            assert outlier_count(V) == k
            assert density(V) <= 12*F(k, q)**2
            examples += 1
    print(f"Density tests: {total} completions, {examples} sharp-order examples")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    check_constants()
    check_windows()
    check_parity()
    check_sidon()
    check_density()
