"""Exact numerical certificates for notes/endpoint.md (Python 3.10+).

The prime tail is bounded by a finite sieve and an elementary integral.
No floating point or external packages are used.
"""

from fractions import Fraction as F
from math import ceil, floor, gcd, isqrt

P = 1100
LIMIT = 10**6
SCALE = 10**12
C = F(1, 30000)
D = F(11, 1000)
W = F(23, 100)
N0 = 29000


def require(value, label):
    if not value:
        raise ArithmeticError(label)


def primes_through(n):
    flag = bytearray(b"\x01") * (n+1)
    flag[:2] = b"\0\0"
    for p in range(2, isqrt(n)+1):
        if flag[p]:
            flag[p*p::p] = bytes((n-p*p)//p+1)
    return [p for p in range(2, n+1) if flag[p]]


def capacity(x, ratio, tau):
    left = F(1, 2)+(F(1, 2)-tau)*ratio
    right = F(1, 2)+ratio
    return x*sum((min(1, 2/ratio, 2*(right-x*i)/ratio)
                  for i in range(ceil(left/x), floor(right/x)+1)), F(0))


def check_geometry():
    """Use genuine covers at the equality radius and add extra speeds."""
    require(capacity(F(2, 5), F(4, 5), F(1, 4)) == F(1, 2), "multiple contacts")
    rows = tests = excluded = 0
    for size in range(3, 14):
        N = F(size+1, 2)
        for multiplier, extra in [(1, ()), (2, (1, 3, 31)), (3, (2, 8, 28))]:
            V = [multiplier*i for i in range(1, size+1)] + list(extra)
            # The first size speeds already cover by the circular pigeonhole argument.
            for tau in (F(1, 2), F(1, 4)):
                bad_mean = F(0)
                for v in V:
                    length = 1/(N*v)
                    bad = set()
                    pieces = {}
                    for w in V:
                        if w == v:
                            continue
                        width = 1/(N*w)
                        pieces[w] = [F(0)]*v
                        for j in range(v):
                            end = F(j, v)+length/2
                            stop = end+length/2
                            for k in range(ceil((end-width/2)*w), floor((stop+width/2)*w)+1):
                                lo, hi = F(k, w)-width/2, F(k, w)+width/2
                                if lo <= end-tau*length and hi > end:
                                    bad.add(j)
                                pieces[w][j] += max(0, min(hi, stop)-max(lo, end))*2/length
                    bad_mean += F(len(bad), v)
                    conditions = [1]
                    if tau == F(1, 2):
                        conditions += [p for p in primes_through(v) if v % p == 0]
                    for p in conditions:
                        rows += 1
                        good = [j for j in range(0, v, p) if j not in bad]
                        total = F(0)
                        for w, shares in pieces.items():
                            ratio = F(w, v)
                            h = v//gcd(v, w)
                            x = N*p/h if h % p == 0 else N/h
                            cap = capacity(x, ratio, tau)
                            require(N*sum(shares[j] for j in good) <= cap*(v//p),
                                    "contact by one speed")
                            bound = (1+ratio)/2 if ratio <= 1 else 1+F(3, 2)*(1-1/ratio)
                            require(cap <= bound, "capacity bound")
                            if tau == F(1, 4) and ratio <= 1:
                                require(cap <= max(x, F(3, 4)), "slow partner")
                                require(1-min(1, x) <= 4*(1-cap), "height loss")
                            if p > 1 and h % p == 0 and h*max(1, ratio) <= 4*N/3:
                                require(cap == 0, "conditional exclusion")
                                excluded += 1
                            total += cap
                            tests += 1
                        require(N*len(good) <= total*(v//p), "sum of contacts")
                require(tau*bad_mean <= len(V)-N, "overlap budget")
    require((rows, tests, excluded) == (1108, 11503, 1366), "geometry coverage")
    print("Cover rows:", rows, "pair tests:", tests, "conditional exclusions:", excluded)


def root_floor(x, k):
    """Integer floor of the kth root by bisection."""
    lo, hi = 0, 1 << ((x.bit_length()+k-1)//k)
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**k <= x:
            lo = mid
        else:
            hi = mid
    return lo


def power_upper(x, a, b):
    """Round a positive rational to the power a/b upward."""
    y = F(x)**a
    return F(1+root_floor(SCALE**b*y.numerator//y.denominator, b), SCALE)


def exp_upper(x):
    require(0 <= x <= 4, "range for Taylor series")
    term = F(1)
    total = term
    for k in range(1, 25):
        term *= x/k
        total += term
    return total + term*x/25 / (1-F(4, 26))


def check_contact_cost(primes):
    # Rational upper bounds on gamma_p and the logarithmic moment.
    mass = moment = F(0)
    for p in primes:
        if p >= P:
            break
        gamma = F(1) if p < 61 else 1-F(isqrt(p*SCALE**2//P), SCALE)
        mass += gamma
        moment += (exp_upper(p*gamma/50)-1)/p
    require(mass < 72 and moment < 6, "prime penalties")
    term = total = F(1)
    for k in range(1, 21):
        term *= F(10, k)
        total += term
    require(total > 15000, "log(15000) < 10")
    require((1-256*C)/C == 29744 > N0, "minimum n")
    credit = F(994, 1000)
    require(1-D/2 >= credit, "loss on short pairs")
    loss = 8*32*C + 2*(72*19*C + 50*16*2*C)/credit + 36*C*(1+D)/D
    require(1-loss == F(1331829, 1952500) > F(68, 100), "lower bound")
    print("Prime mass < 72, log moment < 6, graph density >=", 1-loss)


def check_concentration():
    r, t = F(39, 100), F(1, 5)
    require(61**23 * r**100 > 1 and P**23 * t**100 > 1, "prime powers")
    require(8*t*t/(1-r*r+4*t*t) < F(32, 100), "coarse z bound")
    require(2/(1-r**4) < F(6, 5)**4, "Holder coefficient")
    for cap, z0, factor in [(t, F(16, 1000), 30),
                            (F(16, 100), F(55, 10000), 24),
                            (F(1, 8), F(2, 1000), 21)]:
        for z in (z0, F(32, 100)):
            lower = F(3, 2)-z/2-power_upper(z, 1, 2)
            require(lower > 0 and z*lower**4 > (F(12, 5)*cap)**4,
                    "concavity endpoint")
            if z == z0:
                require((F(12, 5)/lower)**6 < factor, "deviation coefficient")
    print("Prime concentration and all three deviation coefficients verified")


def check_tail(primes):
    scale50 = SCALE**50
    # D_p^6 = min(p,P)^3/P^3 for p >= 61.  Use a common denominator.
    den = SCALE*P**3
    total = 0
    for p in primes:
        if p < 61:
            continue
        y = 1+root_floor(scale50//p**69, 50)
        # Independent validity check for the rounded power.
        require(y**50*p**69 >= scale50, "prime tail rounding")
        num = y*min(p, P)**3
        if num*8**6 <= den:
            factor = 21
        elif num*25**6 <= den*4**6:
            factor = 24
        else:
            factor = 30
        total += factor*num
    finite = F(total, den)
    wheel = 30030
    phi = sum(gcd(i, wheel) == 1 for i in range(wheel))
    require(phi == 5760 and F(phi, wheel) < F(192, 1000), "wheel density")
    require(LIMIT**23 > 8**100, "infinite tail uses coefficient 21")
    tail = 21*(F(192, 380)+F(64, LIMIT))*power_upper(LIMIT, -19, 50)
    require(finite < F(60, 100) and tail < F(56, 1000), "two tail terms")
    require(finite+tail < F(66, 100), "loss from double deviations")
    print("Primes through", LIMIT, ":", len(primes), "finite < 0.60, tail < 0.056")


def check_packing():
    a = power_upper(N0, -1, 50)
    b = power_upper(D, 23, 100)/(1-W)

    def bound(s):
        first = a*power_upper(s, -3, 4)
        if s == 1:
            return first
        if s == 2:
            return first*(1+b)
        return first+power_upper(F(s, N0), 1, 50)*b

    small, big = F(82, 100), F(47, 100)
    require(all(bound(s) < small for s in (1, 2, 3, N0)), "all side sizes")
    require(all(bound(s) < big for s in (32, N0)), "large side sizes")
    require(2*F(16, 1000)*31 < 1, "no deviations on a small side")
    require(max(small**2, big**2/F(34, 100)) < F(68, 100), "contradiction")
    print("Packing bounds < 0.82 and < 0.47, graph density < 0.68")


if __name__ == "__main__":
    check_geometry()
    primes = primes_through(LIMIT)
    check_contact_cost(primes)
    check_concentration()
    check_tail(primes)
    check_packing()
