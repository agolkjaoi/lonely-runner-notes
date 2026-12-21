"""Certificates for adding the largest speeds. Python standard library only.

python -B checks/prefix.py --check
python -B checks/prefix.py --table
python -B checks/prefix.py 1 3 5 7 9 11 13 15 17 19 21 23 25 27 29 31 33 35 40
"""

import argparse
from fractions import Fraction as F
from itertools import combinations
from math import isqrt

from resonance import dot, signed_sums, threshold_bounds


def fold(a, modulus):
    out = {}
    for s, c in a.items():
        out[s % modulus] = out.get(s % modulus, 0) + c
    return out


def unsigned_sums(v):
    a = {0: 1}
    for speed in v:
        b = a.copy()
        for s, c in a.items():
            b[s+speed] = b.get(s+speed, 0) + c
        a = b
    return a


def theta_upper(m):
    """Rational upper bound for sum_{l in Z} exp(-l*l/(2*m))."""
    scale = 10**9
    root = isqrt(44*m*scale*scale//7) + 1
    # e^(-2*pi^2*m) < e^-18 < 1/10000 for m >= 1.
    return F(1001*root, 1000*scale)


def no_odd_score(n, k):
    """Upper bound on the fraction lost, assuming no odd prefix relation."""
    if not 1 <= k < n:
        raise ValueError("Require 1 <= k < n.")
    m = n-k
    return m / threshold_bounds(n)[0] + (1 if k == 1 else 2*k)*theta_upper(m)/(n+1)


def energy(a):
    return dot(a, a)


def grid_data(v):
    """Work with all grid points except those at which the largest speed is zero."""
    if len(v) < 2 or min(v) <= 0 or len(set(v)) != len(v):
        raise ValueError("Supply at least two distinct positive speeds.")
    *u, w = sorted(v)
    q = len(v)+1
    p = signed_sums(u)
    b, b0 = energy(p), energy(fold(p, w))
    g = g0 = variance_numerator = 0
    for i, x in enumerate(u):
        a = signed_sums(u[:i]+u[i+1:])
        row = {s: 2*a.get(s, 0)-p.get(s, 0) for s in a.keys() | p.keys()}
        gi = energy(row)
        g += gi
        g0 += energy(fold(row, w))
        variance_numerator += x*x*(gi+b)
    degree = sum(u)
    assert variance_numerator == 2*sum((2*s-degree)**2*c*c for s, c in p.items())
    assert q*b > b0
    return dict(B=b, B0=b0, G=g, G0=g0, variance=F(variance_numerator, 8*b),
                kappa=F(energy(unsigned_sums(u)), b),
                score=F(q*g-g0, q*b-b0), continuous=F(g, b))


def grid_witness(v):
    """Exact search only for validation on small examples."""
    *u, w = sorted(v)
    q = len(v)+1
    d = q*w
    for a in range(1, d//2+1):
        if a % q and all(min(a*x % d, -a*x % d) > w for x in u):
            return F(a, d)
    return None


def table():
    for n in [19, 28, 100, 144, 400, 1000, 10000]:
        # List only the initial consecutive range, starting with k = 1.
        k = 0
        while k+1 < n and no_odd_score(n, k+1) < 1:
            k += 1
        print(f"n={n}  k=1..{k}  m={n-k}  upper={float(no_odd_score(n,k)):.7f}")


def check():
    # Exact checks at the two monotonicity cutoffs in the proofs.
    x = F(22, 7*20)
    gap = F(989, 1000) - 18*(x/(1-x*x/2))**2
    assert gap > 0 and gap**2 > F(1001, 1000)**2 * F(44, 7) * F(18, 400)
    x = F(22, 7*145)
    assert 144*(x/(1-x*x/2))**2 < F(69, 1000)
    assert F(1001, 1000)**2 * F(44, 7)/9 < F(841, 1000)**2
    count = 0
    for m in range(1, 7):
        for u in combinations(range(1, 10), m):
            a = signed_sums(u)
            b_plus = energy(unsigned_sums(u))
            den = 128*sum(x*x for x in u)
            for b in range(1, sum(u)+1):
                # (1-x/64)**64 <= exp(-x) for x=b*b/(2H) <= 3.
                value = abs(sum(c*a.get(s+b, 0) for s, c in a.items()))
                assert value*den**64 <= b_plus*(den-b*b)**64
                count += 1
    print("rational constants and Fourier inequalities verified:", count)
    total = passed = 0
    for n in range(2, 11):
        for v in combinations(range(1, 13), n):
            total += 1
            data = grid_data(v)
            if data["kappa"] == 1:
                assert data["continuous"] <= n-1
            if data["score"] <= threshold_bounds(n)[0]:
                assert grid_witness(v) is not None
                passed += 1
    print("small sets, certified and verified:", total, passed)
    assert no_odd_score(19, 1) < 1
    assert no_odd_score(400, 3) < 1 < no_odd_score(400, 4)
    for n in [19, 20, 28, 32]:
        # A multiple of q rules out the automatic time 1/q.
        v = (*range(1, 2*n-2, 2), 2*(n+1))
        data = grid_data(v)
        assert data["kappa"] == 1 and data["score"] < threshold_bounds(n)[0]
        assert grid_witness(v) is not None
        tight = tuple(range(1, n+1))
        assert grid_witness(tight) is None
        assert grid_data(tight)["score"] > threshold_bounds(n)[1]
    print("endpoint examples, tight controls and count thresholds verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--table", action="store_true")
    parser.add_argument("speeds", nargs="*", type=int)
    args = parser.parse_args()
    if args.check:
        check()
    elif args.table:
        table()
    else:
        v = args.speeds or [*range(1, 36, 2), 40]
        data = grid_data(v)
        print("speeds", v)
        print(data)
        print("strict loneliness certified" if data["score"] <= threshold_bounds(len(v))[0]
              else "inconclusive")
        if (len(v)+1)*max(v) <= 100000:
            print("grid witness (largest speed may be at equality):", grid_witness(v))
