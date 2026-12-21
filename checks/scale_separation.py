"""Exact finite checks for notes/scale-separation.md. Run without -O."""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import ceil, floor, gcd, isqrt, prod

if not __debug__:
    raise RuntimeError("Run without -O")


def check_lifts():
    cases = 0
    for g in range(1, 31):
        for v in range(1, 61):
            p, h = F(v, g).as_integer_ratio()
            assert (p, h) == (v // gcd(v, g), g // gcd(v, g))
            assert Counter((p * j) % h for j in range(g)) == {
                i: g // h for i in range(h)}
            for ell in range(1, 14):
                residues = Counter((ell * p * j) % h for j in range(g))
                step = gcd(ell, h)
                assert residues == {i: g * step // h for i in range(0, h, step)}
                assert (len(residues) == 1) == (ell % h == 0)
                cases += 1
    return cases


def check_kernels():
    cases = 0
    for N in range(1, 41):
        # Count differences directly in the square of the geometric sum.
        coeff = Counter(i - j for i in range(N) for j in range(N))
        for u in range(1, 46):
            L = F(N, u)
            b, theta = divmod(L, 1)
            for a in range(-b-2, b+3):
                value = L * F(coeff[a*u], N)
                rhs = ((1-theta) * max(0, b-abs(a))
                       + theta * max(0, b+1-abs(a)))
                assert value == rhs == max(0, L-abs(a))
                cases += 1
    return cases


def norm2(S, plus=None):
    coeff = [1]
    for u in S:
        sign = 1 if u == plus else -1
        new = coeff + [0] * u
        for i, a in enumerate(coeff):
            new[i+u] += sign * a
        coeff = new
    return sum(a*a for a in coeff)


def check_parity():
    counts = Counter()
    for m in range(1, 10):
        for S in combinations(range(1, 10), m):
            even, odd = set(), set()
            for j in range(m+1):
                (odd if j % 2 else even).update(map(sum, combinations(S, j)))
            mixed = bool(even & odd)
            counts[mixed] += 1
            B = norm2(S)
            for u in S:
                Q = norm2(S, plus=u)
                reduced = norm2(tuple(w for w in S if w != u))
                assert B + Q == 4 * reduced
                if not mixed:
                    assert Q <= B
    assert counts[False] and counts[True] and sum(counts.values()) == 511
    return counts[False], counts[True]


def check_constants():
    for n, alpha, c, upper in (
        (400, F(1, 3), 9, F(269, 270)),
        (300, F(2, 5), 16, F(99, 100)),
        (700, F(1, 7), 5, F(244, 245)),
    ):
        slope = F(4, c) + F(20, n)
        assert slope < 2
        assert 2*alpha + (1-alpha)*slope == upper < 1


def uniform_cost(q, h, x):
    """Upper bound (10), x = p*L. All arguments are integers or fractions."""
    delta, rho = x % 1, F(2*h, q) % 1
    return F(2, q) + (min(delta, rho) - delta*rho)/(h*x)


def integrated_cost(q, h, start, x):
    # Integrate H on [start,start+x] by clipping each interval centered
    # at an integer in the x coordinate. Count overlaps with multiplicity.
    radius = F(h, q)
    end = start + x
    total = sum(min(end, i+radius) - max(start, i-radius)
                for i in range(ceil(start-radius), floor(end+radius)+1))
    return total / (h*x)


def check_intervals():
    cases = 0
    for q in range(3, 22):
        for h in range(1, 16):
            for x in (F(1, 23), F(1, 2), F(1), F(7, 5), F(5), F(38, 7)):
                upper = uniform_cost(q, h, x)
                assert upper <= F(ceil(F(2*h, q)), h)
                assert upper <= F(2, q) * (1 + (1-F(2, q))/x)
                # An extra point first enters at start = -h/q (mod 1).
                assert integrated_cost(q, h, -F(h, q), x) == upper
                for i in range(7):
                    assert integrated_cost(q, h, F(i, 7), x) <= upper
                    cases += 1
    return cases


def exact_measure(q, V):
    intervals = sorted((F(q*j-1, q*v), F(q*j+1, q*v))
                       for v in V for j in range(v+1))
    right = answer = F(0)
    for left, end in intervals:
        answer += max(0, left-right)
        right = max(right, end)
    assert right >= 1
    return answer


def order(q, k):
    assert 0 < 2*k < q
    b = 2
    while 3**b * (q-2*k) < 4*q:
        b += 1
    return b


def prefix_case(g, B, T):
    q, k = B + len(T) + 1, len(T)
    V = list(range(g, g*B+1, g)) + list(T)
    assert len(set(V)) == q-1
    L = F(q-1-B, q*B)
    b = order(q, k)
    lifted = [F(v, g).as_integer_ratio() for v in T]
    # Use pi > 3 in (9).
    err = sum((b / (3*p*L))**b for p, h in lifted)
    smooth = L/b * max(0, 1-F(2*k, q)-F(8, q)*err)
    flat = L * max(0, 1-sum(uniform_cost(q, h, p*L) for p, h in lifted))
    exact = exact_measure(q, V)
    assert max(smooth, flat) <= exact
    W = min(p for p, h in lifted)
    if W*L >= b:
        assert exact > L/b * (1-F(2*k, q))**2
    if W*L > F(2*k, q-2*k) * (1-F(2, q)):
        assert flat > 0
    return exact, smooth, flat


def check_examples():
    count = positive = 0
    for q in range(4, 14):
        for g in (1, 2, 5):
            for k in range(1, (q-1)//2+1):
                B = q-1-k
                for a in (B+1, 2*B, 5*B, 10*B):
                    D, smooth, flat = prefix_case(g, B, [g*(a+i) for i in range(k)])
                    if a == B+1:
                        assert D == smooth == flat == 0
                    positive += max(smooth, flat) > 0
                    count += 1
    assert 0 < positive < count
    D, smooth, flat = prefix_case(30, 4, [37, 41, 43, 47])
    assert D >= smooth > F(1, 2916)
    print(f"Prefix tests: {positive} positive certificates in {count} cases.")
    print(f"q=9 example: D={D}, smoothed bound={smooth}, uniform bound={flat}.")
    # (5) with A_u <= 2 since the retained speeds are odd.
    S = list(range(1, 58, 2))
    T = list(range(1000, 1011))
    N, n = min(T), len(S) + len(T)
    cost = F(2*len(T), n) + F(20*len(S), n*n) + F(4*sum(S), N*n)
    assert exact_measure(n, S+T) >= (1-cost)/N > 0


def check_slow_intervals():
    """Check (18) at points on the boundary of the smaller feasible set."""
    counts = Counter()
    for m in range(3, 8):
        for S in combinations(range(1, 10), m):
            for j in range(S[-1]):
                s = (j + F(1, m+1))/S[-1]
                phases = {u: (s*u) % 1 for u in S}
                if min(min(x, 1-x) for x in phases.values()) < F(1, m+1):
                    continue
                for k in range(1, m-1):
                    q = m+k+1
                    r = F(1, q)
                    left, a = min(((x-r)/u, u) for u, x in phases.items())
                    right, b = min(((1-r-x)/u, u) for u, x in phases.items())
                    length = left + right
                    gap = F(k, q*(q-k))
                    assert length >= 2*gap/S[-1]
                    if a == b:
                        assert length == (1-2*r)/a >= (1-2*r)/S[-1]
                    else:
                        assert length >= gap*(F(1, S[-1])+F(1, S[-2]))
                    counts[a == b] += 1
    assert min(counts[True], counts[False]) > 0
    return counts[True], counts[False]


def check_growth():
    # Raise the midpoint product to the fourth power for an integer test.
    for q in range(4, 601):
        K = (q-1)//2
        ks = range(1, K, 2)
        assert prod(2*q-k for k in ks)**4 * 3**(3*q) <= (
            prod(ks)**4 * 4**(4*q))
    groups = 0
    for q in (256, 625, 1296, 4096, 6561, 10000, 20736, 65536, 83521):
        H = isqrt(isqrt(q))
        assert H**4 == q
        eta, K = F(1, H), (q-1)//2
        assert F(2*H, q) + F(12*H*H, 8*q)/eta <= 2*eta
        assert (q-2)*(1-2*eta) > (1-8*eta)*q
        for pattern in range(3):
            # Synthetic candidate endpoints, including isolated and dense runs.
            first = [k for k in range(1, K, 2)
                     if k+1 >= H and k <= (F(1, 2)-4*eta)*q]
            assert K-2*len(first) <= H+4*eta*q+4
            ends = [k+1 for k in first if (k % 7) >= 2*pattern]
            num = 0
            while ends:
                j = ends[-1]
                while ends and ends[-1]-1 >= j-H:
                    ends.pop()
                assert not ends or ends[-1] <= j-H
                num += 1
            assert num <= 1+F(q, H)
            groups += num
    assert groups > 0
    return groups


def main():
    print("Lift counts:", check_lifts())
    print("Kernel coefficient identities:", check_kernels())
    print("Sets without/with odd relations:", check_parity())
    check_constants()
    print("Exact integrals:", check_intervals())
    check_examples()
    print("Same/different boundary speeds:", check_slow_intervals())
    print("Dense groups tested:", check_growth())


if __name__ == "__main__":
    main()
