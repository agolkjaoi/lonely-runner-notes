"""Finite certificates for notes/endpoint-210.md, including the supplied 1/250 controls.

All decisions use integer or rational arithmetic. Decimals in output are for display.
The continuous reductions, extremization and counting arguments need separate review.
"""
from fractions import Fraction as F
from itertools import combinations
from math import ceil, floor, gcd, isqrt, prod

INV = 210
OMEGA = F(69, 500)
X = 100_000
P = 90
N_MIN = 170_000
RHO = F(448, 1000)
LOW = F(505, 1000)
HIGH = F(502, 1000)


def verify(test, label="certificate"):
    if not test:
        raise ArithmeticError(label)


def root_floor(x, n):
    """Floor of x**(1/n), verified independently after Newton iteration."""
    if x == 0:
        return 0
    # Narrow the initial bracket before Newton steps with large n.
    y = 1 << ((x.bit_length()+n-1)//n)
    lo = y//2
    for _ in range(n.bit_length()):
        if y-lo <= 1:
            break
        mid = (lo+y)//2
        if mid**n <= x:
            lo = mid
        else:
            y = mid
    while True:
        z = ((n-1)*y + x//y**(n-1))//n
        if z >= y:
            verify(y**n <= x < (y+1)**n, "integer root")
            return y
        y = z


def sieve(x):
    a = bytearray([1])*(x+1)
    for i in range(2, isqrt(x)+1):
        if a[i]:
            a[i*i::i] = bytes((x-i*i)//i+1)
    return [i for i in range(2, x+1) if a[i]]


def cap(x, r, s):
    m = (1+r)/2
    B = m+s*r
    out = F(0)
    for j in range(1, floor(B/x)+1):
        y = j*x
        z = min(1, 1/(s*r), (y-(r-1)/2)/(s*r), (B-y)/(s*r))
        out += max(0, z-max(0, (m-y)/r))
    return out*x


def check_geometry_width(s):
    """Use actual covers by multiples of 1,...,size with extra speeds."""
    rows = pairs = excluded = 0
    for size in range(4, 14):
        N = F(size+1, 2)
        for mult, extra in [(1, ()), (2, (1, 3, 31)), (3, (2, 8, 28))]:
            V = [mult*i for i in range(1, size+1)]+list(extra)
            total = F(0)
            for v in V:
                L = 1/(N*v)
                pieces = {w: [F(0)]*v for w in V if w != v}
                overlaps = []
                for j in range(v):
                    b = F(j, v)+L/2
                    end = b+s*L
                    crossing = []
                    for w, row in pieces.items():
                        M = 1/(N*w)
                        for k in range(ceil((b-M/2)*w), floor((end+M/2)*w)+1):
                            lo = F(k, w)-M/2
                            hi = lo+M
                            if lo <= b < hi:
                                crossing.append((hi, lo, w))
                            elif lo > b:
                                row[j] += max(0, min(end, hi)-lo)/(s*L)
                    hi, lo, w = max(crossing)
                    u = min(1, (b-lo)/L)
                    overlaps.append(u)
                    pieces[w][j] += max(0, (min(end, hi)-b)/(s*L)-u)
                    verify(sum(row[j] for row in pieces.values()) >= 1-u)
                total += sum(overlaps)/v
                for p in [1]+[t for t in sieve(v) if v % t == 0]:
                    rows += 1
                    rhs = F(0)
                    for w, row in pieces.items():
                        r = F(w, v)
                        h = v//gcd(v, w)
                        x = N*p/h if h % p == 0 else N/h
                        c = cap(x, r, s)
                        verify(N*sum(row[::p]) <= c*(v//p), "pair capacity")
                        verify(c <= ((1+r)/2 if r <= 1 else 1+(1-1/r)/(2*s)))
                        if r <= 1 and s == F(1, 2):
                            verify(c <= max(x, F(3, 4)))
                            verify(1-min(1, x) <= 4*(1-c))
                        if p > 1 and h % p == 0 and h*max(1, r) <= 4*N/3:
                            if s == F(1, 2) or p >= 3:
                                verify(c == 0, "conditional exclusion")
                                excluded += 1
                        rhs += c
                        pairs += 1
                    verify(N*((v//p)-sum(overlaps[::p])) <= rhs*(v//p))
            verify(total <= len(V)-N, "overlap budget")
    print("Width", s, "rows, pairs, exclusions:", rows, pairs, excluded)
    return rows, pairs, excluded


def check_geometry():
    verify(check_geometry_width(F(1)) == (747, 7997, 728))
    verify(check_geometry_width(F(1, 2)) == (747, 7997, 1361))


def check_loss():
    """Compute both orientations using W, even outside the one-term range."""
    close = total = 0
    for i in range(1, 41):
        lam = F(i, 40)
        d = 1-lam
        m = (1+lam)/2
        grid = {F(j, 40) for j in range(2, 65)}
        grid.update([m, m+lam/2, m+F(1, 2), (1+d)/2])
        for x in sorted(grid):
            total += 1
            half = F(1, 2)
            loss = 1-(cap(x, lam, half)+cap(x/lam, 1/lam, half))/2+2*d/3
            verify(loss >= 5*d/12, "pair loss")
            w = max(0, 1-5*loss)
            if w:
                close += 1
                verify(lam > F(3, 5) and x >= 1-loss, "localization")
                for ratio in (1/x, lam/x):
                    z = abs(ratio-1)
                    verify(z <= loss/(1-loss), "numerator or denominator")
                    verify(w <= (1-4*z)/(1+z), "strengthened tent")
            for p in (2, 3, 5):
                # For a prime dividing h, test each possible direction of (G8).
                verify(w <= m-cap(p*x, lam, F(1)), "descending conditional loss")
                verify(w <= 1+d/2-cap(p*x/lam, 1/lam, F(1)),
                       "ascending conditional loss")
    verify(0 < close < total, "loss coverage")
    print("Direct loss tests:", total, "positive weights:", close)


def polynomial_cost(pr, inv, cutoff, weighted):
    """Distribution of the sum of j_p X_p. All probabilities have denominator Q."""
    grid = 1000 if weighted else 1
    count, denom, gamma = [1], 1, F(0)
    for p in pr:
        if p >= cutoff:
            break
        j = p*grid
        if weighted and p >= 7:
            j -= root_floor(j**6*p//cutoff, 6)
        gamma += F(j, p*grid)
        nxt = [0]*(len(count)+j)
        for i, u in enumerate(count):
            nxt[i] += (p-1)*u
            nxt[i+j] += u
        count = nxt
        denom *= p
    verify(sum(count) == denom, "distribution mass")
    verify(sum(i*u for i, u in enumerate(count)) == denom*grid*gamma,
           "distribution mean")
    tail = num = 0
    for i in range(len(count)-1, 0, -1):
        tail += count[i]
        num += min(denom, inv*tail)
    return gamma, F(num, denom*grid)


def polynomial_product(a, b):
    out = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            out[i+j] += x*y
    return out


def partitions(n, bound):
    """All multiplicity patterns of n prime factors."""
    if not n:
        yield ()
    for i in range(min(n, bound), 0, -1):
        for tail in partitions(n-i, i):
            yield (i,)+tail


def divisor_widths(pr):
    # Enumerate exponent patterns, assigning the smallest available primes
    # to the largest exponents. Distinct labels on the two sides are required.
    small = [p for p in pr if p >= 17][:8]
    verify(17**5 > F(5, 4)*N_MIN, "at most four factors per side")
    patterns = [pat for n in range(1, 5) for pat in partitions(n, n)]
    for cap_n, expected in ((3930, 6), (100000, 20), (N_MIN, 26)):
        best = 0
        for left in patterns:
            for right in patterns:
                sizes = []
                # Choose the positions of primes allocated to the left.
                for chosen in combinations(range(len(left)+len(right)), len(left)):
                    rest = [i for i in range(len(left)+len(right)) if i not in chosen]
                    m = max(prod(small[i]**j for i, j in zip(chosen, left)),
                            prod(small[i]**j for i, j in zip(rest, right)))
                    sizes.append(m)
                if min(sizes) > F(5, 4)*cap_n:
                    continue
                poly = [1]
                for e in left+right:
                    poly = polynomial_product(poly, [1]*(e+1))
                best = max(best, max(poly))
        verify(best <= expected, "divisor antichain")
        print("Up to n =", cap_n, "maximum rank count:", best, "<=", expected)


def check_minimum(pr):
    L, U = F(3, 4), F(5, 4)
    verify(F(5, 12)*F(12, 25) == F(1, 5))
    verify(F(2, 3)+F(5, 8)*F(3, 10)**2 < F(3, 4))
    verify(F(1, 4)+F(12, 25)*(F(2, 3)-F(75, 104)) > F(1, 5))
    verify((U/L)**3 < 17 and U/L < 2)
    verify(17**3 > 3930*U)
    verify(17**2*19*23 > 100000*U and 19**4 > 100000*U)
    verify(17*19*23*29 > N_MIN*U and 19**2*23*29 > N_MIN*U)
    divisor_widths(pr)
    for n, K, N, A, B, C in (
        (INV-50, 6, 159, F(62, 1000), F(11, 10), F(3, 5)),
        (3931, 20, 3912, F(9, 1000), F(3, 2), F(8, 3)),
        (100001, 26, 99500, F(1, 1000), F(172, 100), F(356, 100)),
    ):
        verify(n*INV >= N*(INV+1))
        verify(F(8, 3*n)+(K-2)*F(16, 9*n) <= A, "constant term")
        verify(F(2, 3)+(K-2)*F(4, 9)/L*(F(17, N)+U/17) <= B, "linear term")
        verify((K-2)/(9*L) <= C, "quadratic term")
        area = (1-A)/5-B/40-C/240
        verify(area > F(14, 100), "area")
        print("K =", K, "integrated separation:", area)

    count, lam = polynomial_cost(pr, INV, 17, False)
    eta = 2*(count+lam)/INV
    verify(count == 6 and eta < F(345, 1000), "cross-class loss")
    R = (10+F(1, 10)*2*(2+2+3))/INV
    verify(R < F(543, 10000))
    verify((1-F(345, 1000)-F(50, INV))*F(14, 100) > R, "largest class")
    slope = F(68, 1000)
    verify(F(7, 100)-F(2, 10)**2/40*2 >= slope)
    verify(F(543, 10000)/slope < F(4, 5))
    verify(1-F(345, 1000)-10*F(543, 10000) == F(112, 1000))
    verify(F(112, 1000) > (F(4, 5)-10*slope)*F(4, 5), "class contradiction")
    print("Cross-class loss <", 0.345, "so n >", N_MIN)


def finite_deletions(pr, omega):
    a, b = (6*omega).as_integer_ratio()
    h, t = 10**7, 10**8
    total = peak = 0
    for p in pr:
        if p < 7:
            continue
        v = root_floor(p**a*t**b, b)
        den = P*(v-t)**2
        num = min(p, P)*t*v
        verify(den*56**6 > num*100**6, "median coefficient")

        def good(j):
            return den*j**6*(h**4-j**4)**6 > num*(h**6-j**6)**5

        lo, hi = 0, 4*h//5
        while lo+1 < hi:
            mid = (lo+hi)//2
            if good(mid):
                hi = mid
            else:
                lo = mid
        verify(0 < hi and good(hi) and 2*hi**6 < h**6, "verified median cutoff")
        peak = max(peak, hi)
        total += hi**10
    print("Maximum finite cutoff z:", float(F(peak, h)**6))
    return F(2*total, h**10)


def arithmetic(pr):
    gamma, lam = polynomial_cost(pr, INV, P, True)
    lower = 1-(50+2*(gamma+lam))/INV
    verify(gamma < F(578, 100) and lam < F(2119, 100), "prime cost")
    verify(1-(50+2*(F(578, 100)+F(2119, 100)))/INV > LOW)
    verify(lower > LOW)
    print("Prime mass, Lambda, normalized lower bound:", float(gamma), float(lam),
          float(lower))
    verify(F(156, 100)**3 < 4, "common median")
    finite = finite_deletions(pr, OMEGA)
    verify(finite < F(429, 1000))
    d = F(102, 100)
    for exponent, bound in ((4*OMEGA, 500), (6*OMEGA, 10000)):
        a, b = exponent.as_integer_ratio()
        verify(bound**b < X**a, "power bound in tail")
    verify(d**6/10000 < F(1, 2))
    verify(1 < d*(1-d**4/500)*(1-F(1, 10000)))
    verify(F(1, 10000) < F(56, 100)**6*(1-F(1, 10000))**2)
    verify(10*OMEGA-1 == F(19, 50))
    verify(sum(gcd(i, 210) == 1 for i in range(210)) == 48)
    verify(X**19*F(126, 10000)**50 > 1)
    tail = 2*d**10*(F(48, 210)*F(50, 19)+F(16, X))*F(126, 10000)
    verify(tail < F(19, 1000) and finite+tail < RHO)
    print("Finite and infinite bounds on deletion:", float(finite), float(tail))


def matrices():
    residues = [m for m in range(30) if gcd(m, 30) == 1]
    doubled = residues+[m+30 for m in residues]
    err = max(F(j+1)-F(4, 15)*(doubled[i+j]-doubled[i])
              for i in range(8) for j in range(8))
    verify(err == F(28, 15) < 2 and len(residues) == 8)
    for x in (7, 90):
        verify((F(4, 75)+F(4, 3*x))**2*F(x, P) < F(7, 100)**2)
    inner = F(5, 3)*F(7, 100)**2
    verify(inner < F(49, P)*F(2, 75))
    # Chord for (1+z)^(-3) and the integral of (1-4z)^3*(1-1.9z).
    verify(F(4, 5)**3 < 1-F(19, 40))
    integral = F(8, 5)*(F(1, 16)-F(19, 10)*F(1, 320))
    verify(integral == F(905, 10000))
    small_primes = (7, 11, 13, 17, 19)
    density = F(4, 15)*prod(1-F(1, p)+F(1, P) for p in small_primes)
    error = 2*prod(2-F(p, P) for p in small_primes)
    slope = F(165, 10000)
    verify(error < 44 and density*integral < slope and inner < slope)
    print("Star block constant and slope:", float(error), float(density*integral))
    n = N_MIN
    verify(1-6*OMEGA == F(43, 250))
    verify(F(1, n**43) < HIGH**750, "small T")
    big = F(276, 1000)
    verify(2*OMEGA*750 == 207 and (F(1, 3)-2*OMEGA)*750 == 43)
    for T in map(F, (7, 90, 5000, 5*n//4)):
        candidates = []
        if T <= 5000:
            candidates.append(min(1, T/P)*(2+2*T/75))
        if T >= 5000:
            candidates.append(44+slope*T)
        for B in candidates:
            verify((F(5, 4)/T)**207*B**250 < n**43*big**750, "large T")
    verify(HIGH*big < HIGH**2*(1-RHO/8)**2, "mixed coordinates")
    verify(big/(1-RHO) == F(1, 2) < HIGH < LOW, "final contradiction")
    print("Normalized upper bound <", HIGH, "<", LOW, "< normalized lower bound")


def source_controls(pr):
    # Reproduce the numbers in the 1/250 manuscript with its own parameters.
    gamma, lam = polynomial_cost(pr, 250, 90, True)
    lower = 1-(50+2*(3+gamma+lam))/250
    finite = finite_deletions(pr, F(7, 50))
    tail = F(102, 100)**10*(F(2, 10**7)+F(5, 200))
    verify(finite < F(375, 1000) and finite+tail < F(41, 100))
    small, big, rho = F(745, 1000), F(568, 1000), F(41, 100)
    n = 65000
    verify(F(1, n**2) < small**75)
    for T in (F(7), F(90), F(5*n, 4)):
        B = min(1, T/P)*(2+2*T/75)
        verify((F(5, 4)/T)**21*B**25 < n**4*big**150)
    upper = max(small**2, small*big/(1-rho/8), big**2/(1-rho))
    verify(upper < F(556, 1000) < F(557, 1000) < lower)
    print("Source 1/250 controls, lower and upper:", float(lower), float(upper))


if __name__ == "__main__":
    primes = sieve(X)
    verify(len(primes) == 9592 and primes[-1] == 99991)
    source_controls(primes)
    check_geometry()
    check_loss()
    check_minimum(primes)
    arithmetic(primes)
    matrices()
    print("Finite certificates and regression tests passed.")
