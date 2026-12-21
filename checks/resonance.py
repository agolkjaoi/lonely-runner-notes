"""Exact signed subset sums for the Lonely Runner cotangent test.

python -B checks/resonance.py                # 28-speed example
python -B checks/resonance.py 1 2 3 4        # a specified list
python -B checks/resonance.py --check        # independent finite tests
python -B checks/resonance.py --survey       # compare the two criteria on 600 sets
"""

from fractions import Fraction as F
from itertools import combinations, product
from math import isqrt
import argparse


EXAMPLE = (1, 2, *range(15, 30), *range(51, 82, 3))


def signed_sums(speeds):
    """Coefficients of the product of (1-z**v), omitting zero coefficients."""
    a = {0: 1}
    for v in speeds:
        b = a.copy()
        for s, c in a.items():
            k = s + v
            b[k] = b.get(k, 0) - c
            if not b[k]:
                del b[k]
        a = b
    return a


def dot(a, b):
    if len(a) > len(b):
        a, b = b, a
    return sum(c * b.get(s, 0) for s, c in a.items())


def longest_run(a, step):
    """Return (length, first exponent) of a maximal same-sign progression."""
    best = (0, 0)
    for s, c in a.items():
        if c * a.get(s - step, 0) > 0:
            continue
        k = 1
        while c * a.get(s + k * step, 0) > 0:
            k += 1
        best = max(best, (k, s))
    return best


def gram(v):
    """Return the denominator B, the unnormalized Gram matrix, and runs."""
    v = tuple(v)
    if len(v) < 2 or min(v) <= 0 or len(set(v)) != len(v):
        raise ValueError("Supply at least two distinct positive speeds.")
    p = signed_sums(v)
    rows, runs = [], []
    for i, speed in enumerate(v):
        a = signed_sums(v[:i] + v[i+1:])
        runs.append(longest_run(a, speed))
        # (1+z**speed)*a = 2*a - p
        rows.append({s: 2*a.get(s, 0) - p.get(s, 0) for s in a.keys() | p.keys()})
    return dot(p, p), [[dot(x, y) for y in rows] for x in rows], runs


def trace(g):
    return sum(row[i] for i, row in enumerate(g))


def paired_value(b, g, pairs=()):
    """tr(R^-1 G) for disjoint 2x2 correlation blocks, using exact rho."""
    total = F(trace(g))
    used = set()
    for i, j, rho in pairs:
        if not (0 <= i < j < len(g) and abs(rho) < 1 and used.isdisjoint((i, j))):
            raise ValueError("Expected disjoint ordered pairs and |rho| < 1.")
        used.update((i, j))
        rho = F(rho)
        total += (rho*rho*(g[i][i]+g[j][j]) - 2*rho*g[i][j]) / (1-rho*rho)
    return total / b


def greedy_blocks(g):
    """Choose disjoint pairs with positive rational savings, largest first.

    Rounding the square root up makes |rho| at most its optimal value.
    No claim of maximum matching is needed for a valid certificate.
    """
    candidates = []
    for i, j in combinations(range(len(g)), 2):
        u = g[i][j]
        if not u:
            continue
        s = g[i][i] + g[j][j]
        d = s*s - 4*u*u
        assert d > 0
        rho = F(2*u, s + isqrt(d-1) + 1)
        saving = (2*rho*u - rho*rho*s)/(1-rho*rho)
        assert saving > 0
        candidates.append((saving, i, j, rho))
    used = set()
    pairs = []
    for _, i, j, rho in sorted(candidates, reverse=True):
        if used.isdisjoint((i, j)):
            used.update((i, j))
            pairs.append((i, j, rho))
    return pairs


def threshold_bounds(n):
    """Rational bounds on cot(pi/(n+1))**2 via alternating Taylor series."""
    lo, hi = F(31415926, 10**7*(n+1)), F(355, 113*(n+1))
    lower = (1-hi**2/2+hi**4/24-hi**6/720)/(hi-hi**3/6+hi**5/120)
    upper = (1-lo**2/2+lo**4/24)/(lo-lo**3/6)
    return lower**2, upper**2


def exact_maximum(v):
    """Direct interval-breakpoint check, suitable for small positive speeds."""
    denoms = {i+j for i in v for j in v}
    return max((F(min(min(k*i % d, (-k*i) % d) for i in v), d), F(k, d))
               for d in denoms for k in range(1, d//2+1))


def verify_cube(v, b, g):
    """Recompute B and G from ternary frequency relations, for small n."""
    n = len(v)
    gg = [[0]*n for _ in v]
    bb = 0
    for h in product((-1, 0, 1), repeat=n):
        if sum(x*y for x, y in zip(h, v)):
            continue
        s = sum(abs(x) for x in h)
        weight = (-1)**s * 2**(n-s)
        bb += weight
        for i in range(n):
            for j in range(n):
                factor = 1-2*h[i]**2 if i == j else -h[i]*h[j]
                gg[i][j] += weight * factor
    assert bb == b and gg == g, v


def check():
    checked = 0
    for n in range(2, 6):
        for v in combinations(range(1, 10), n):
            b, g, runs = gram(v)
            verify_cube(v, b, g)
            improved = paired_value(b, g, greedy_blocks(g))
            assert 0 < improved <= paired_value(b, g)
            if improved <= threshold_bounds(n)[0]:
                assert exact_maximum(v)[0] > F(1, n+1)
            for i, (length, start) in enumerate(runs):
                a = signed_sums(v[:i]+v[i+1:])
                assert all(a[start]*a[start+k*v[i]] > 0 for k in range(length))
                assert g[i][i]+b == 4*dot(a, a)
            checked += 1
    b, g, _ = gram(EXAMPLE)
    low, high = threshold_bounds(len(EXAMPLE))
    plain = paired_value(b, g)
    pair = paired_value(b, g, [(0, 1, F(1, 2))])
    assert pair == F(2252946995, 28594881) and plain == F(845351912, 9531627)
    assert pair < low < high < plain
    assert paired_value(b, g, greedy_blocks(g)) <= pair
    assert exact_maximum(EXAMPLE) == (F(5, 43), F(14, 43))
    for n in (9, 12, 18, 28):
        b, g, _ = gram(tuple(range(1, n+1)))
        assert paired_value(b, g, greedy_blocks(g)) > threshold_bounds(n)[1]
    print(checked, "ternary expansions verified. 28-speed certificate and maximum verified.")


def survey():
    """Compare certificates on a specified family, with no random choices."""
    total = diagonal = automatic = separated = 0
    for n in (20, 22, 24, 26, 28):
        low, high = threshold_bounds(n)
        for d in range(2, 7):
            for t in range(n+2, 2*n+2):
                v = (1, 2, *range(n//2+1, n+2), *(t+j*d for j in range(n//2-3)))
                assert len(v) == n
                b, g, _ = gram(v)
                plain = paired_value(b, g)
                auto = paired_value(b, g, greedy_blocks(g))
                total += 1
                diagonal += plain <= low
                automatic += auto <= low
                separated += auto <= low < high < plain
                if auto <= low:
                    # Independently find a strict witness with denominator <= 2*max(v).
                    assert any(all((n+1)*min(k*i % m, (-k*i) % m) > m for i in v)
                               for m in range(2, 2*max(v)+1) for k in range(1, m//2+1))
    print("total, diagonal, greedy, separated:", total, diagonal, automatic, separated)


def report(v):
    b, g, runs = gram(v)
    plain = paired_value(b, g)
    pair = paired_value(b, g, [(0, 1, F(1, 2))])
    blocks = greedy_blocks(g)
    auto = paired_value(b, g, blocks)
    low, high = threshold_bounds(len(v))
    print("speeds", v)
    print("B, tr(G), G11+G22, 2*G12 =", b, trace(g), g[0][0]+g[1][1], 2*g[0][1])
    print("run lengths", [k for k, _ in runs])
    print("diagonal", plain, float(plain))
    print("first pair, rho=1/2", pair, float(pair))
    print("greedy blocks", [(v[i], v[j], str(rho)) for i, j, rho in blocks])
    print("greedy value", float(auto))
    print("threshold between", low, "and", high)
    print("strict loneliness certified" if min(plain, pair, auto) <= low else "inconclusive")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("speeds", type=int, nargs="*")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--survey", action="store_true")
    args = parser.parse_args()
    if args.check:
        check()
    elif args.survey:
        survey()
    else:
        report(tuple(args.speeds) or EXAMPLE)
