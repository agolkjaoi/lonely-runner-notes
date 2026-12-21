"""Finite certificates for notes/endpoint-81.md (Python 3.10 or later).

The geometric and matrix routines shared with endpoint-84 are imported
directly. Run both scripts for all dependencies, or use the root check.py.
All comparisons use exact arithmetic. Floating point only proposes a lower
bound checked by powering, or formats a number for display.
"""
from fractions import Fraction as F
from itertools import product
from math import comb, gcd, isqrt, prod

if __package__:
    from . import endpoint_84 as base
else:
    import endpoint_84 as base


def check(condition, label):
    if not condition:
        raise ArithmeticError(label)


BANDS = (
    (170000, 190000, 1244, 1510),
    (190000, 220000, 1248, 1510),
    (220000, 330000, 1253, 1525),
    (330000, 700000, 1266, 1455),
    (700000, 1800000, 1289, 1317),
    (1800000, 8000000, 1314, 1178),
    (8000000, 16000000, 1347, 214),
    (16000000, 250000000, 1360, 150),
    (250000000, None, 1404, 0),
)
GRID = {
    170000: (3877, 8341589, 2225),
    190000: (3919, 8522014, 2250),
    220000: (4153, 9565153, 2464),
    330000: (4085, 9261097, 2281),
    700000: (3643, 7365509, 1752),
    1800000: (3341, 6194292, 1425),
}
BETA = F(5872, 10000)
LIMIT = F(361, 1000)
GRID_CAP = F(56, 100)
ORDINARY = F(1, 4)
ZMAX = F(11, 100)
SMALL = (4490, 1450, 464, 1590)


def geometry():
    # Section 1. For x <= 1/12 check 5D_s - 2 I_1 > 1.
    a, b, c, d = SMALL
    a -= 2000
    y0 = F(6, 11)

    def rough(r):
        return F(1, 2) - (1+1/r)*y0/4 - (1+r)/24

    check((1-y0)/2 - F(1, 12) > F(1, 10), "coarse I_1")
    check(a*F(1, 10)+b*rough(F(6, 5))+c*rough(F(15))+d*(1-y0) > 1000,
          "small lambda")
    for y in (y0, F(1)):
        def smooth(r):
            return r/(2*(r+1)) - (2*r+1)/(1152*y)

        check(a*smooth(F(1))+b*smooth(F(6, 5))+c*smooth(F(15))+d*(1-y) > 1000,
              "concave bound")
    base.whole_cert(weights=SMALL, scale=2000, check_far=False)


def scalar_bounds():
    c = F(1, 81)
    e = c/(1+c)
    a, b = (c+e)/(1+c), 4*(c+2*e)/(1+c)
    check((a, b) == (F(163, 6724), F(244, 1681)), "averages")
    diagonal = F(sum(SMALL[:3]), 1000)
    slope = F(SMALL[3], 1000)
    cost = diagonal*a + slope*b
    check(cost == F(648923, 1681000), "small-n geometry")
    check((1+c)**2*(1-cost+(diagonal-1+4*slope)/60) > 60*c,
          "common centers")
    small = cost - 2*a + (2*c+5*e)/(1+c)
    check(small == F(709673, 1681000) < F(1, 2)-F(5, 2)*F(31, 1000),
          "small-n contradiction")
    big = 1 - F(2725, 1000)*a - F(1505, 1000)*b
    big -= 2*(F(319, 1000)*c + e)/((1+c)*F(8995, 100000))
    check(big == F(873714011, 2419295200) > F(3611, 10000) > LIMIT,
          "weighted lower bound")
    # phi(1/2) = 2 (1 - 2^(-2/3)) exceeds .74. Keep the .27 credit.
    check(F(63, 100)**3 > F(1, 4), "class inequality")
    check(LIMIT*F(74, 100) < F(27, 100), "check the class credit separately")
    cross = 2*(3*c+10*e)/(1+c)
    check(cross == F(528,1681) < F(315,1000), "mass across classes")
    check(LIMIT*(1-F(74,100)*F(32,100))+F(27,100)*F(315,1000) < LIMIT,
          "widely split classes")
    h, j = F(4,5), F(1,5)
    u, v = F(862,1000), F(342,1000)
    check(h*h < u**3 and j*j < v**3 and (1-u)/j+(1-v)/h > F(3,2),
          "phi at 4/5 and 1/5")
    check(LIMIT*F(3,4) > F(27,100), "dominant class")
    print("Small-n upper and adjusted lower", float(small), float(big))


def power(poly, n):
    result = [F(1)]
    for _ in range(n):
        row = [F(0)]*(len(result)+len(poly)-1)
        for i, a in enumerate(result):
            for j, b in enumerate(poly):
                row[i+j] += a*b
        result = row
    return result


def bernstein(poly, left, right):
    """Bernstein coefficients of a power-basis polynomial on [left,right]."""
    n = len(poly)-1
    h = right-left
    a = [h**i * sum(poly[j]*comb(j, i)*left**(j-i) for j in range(i, n+1))
         for i in range(n+1)]
    return [sum(a[j]*F(comb(i, j), comb(n, j)) for j in range(i+1))
            for i in range(n+1)]


def tilt():
    # w=t^3. Cubing the right side of the two-level inequality.
    q = [F(0)]*14
    q[0], q[3], q[5], q[8], q[10], q[13] = 1, F(9, 5), -1, -F(8, 5), 1, -F(1, 5)
    check(min(bernstein(q, F(0), F(12, 25))) > 0, "positive right side")
    poly = power(q, 3)
    for i, v in enumerate(power([1, 0, 0, 1, 0, 0, -1], 5)):
        poly[i] -= v
    coefficients = bernstein(poly, F(0), F(12, 25))
    check(coefficients[:3] == [0]*3 and min(coefficients[3:]) > 0,
          "degree-39 tilt polynomial")
    t = F(4792, 10000)
    check(ZMAX < t**3 < F(12, 25)**3, "cube root")
    check((1+BETA)**3 < 4 and ZMAX*(1-t*t)**6 > BETA**6*(1-ZMAX)**5,
          "coarse median bound")
    check(1+4*ZMAX-5*t*t > 0, "increasing tail comparison")
    check(F(5, 3)-F(8, 15)*ZMAX > F(8, 5), "derivative of h")
    check((F(8, 5))**3 > 4 and F(5, 6)*t/(1-ZMAX) < F(1, 2), "asymmetry")
    check(16*ZMAX**3 < (1-ZMAX/5)*(1-ZMAX**4), "one small coordinate")
    print("Tilt polynomial, positive coefficients", len(coefficients)-3)


def exchange_bound(r):
    return (1+r)**2/4 - r*(1-r)*max(0, 2-3*r)/11


def exchange_examples():
    # Section 5.4. For products p_ij=(4/5)*7^(i+j), only 00 is retained.
    labels = ((0,0), (0,1), (1,0))
    cycles = 0
    for k in range(2,9):
        for seq in product(labels, repeat=k):
            original = prod(4*7**(i+j) for i,j in seq)
            shifted = prod(4*7**(seq[t][0]+seq[(t+1)%k][1]) for t in range(k))
            check(shifted == original, "cycle product with denominators cleared")
            cycles += 1
    # Also allow 11 to have mass. Test (E8) with integer tables scaled by n.
    tables = 0
    for n in range(1,21):
        for a in range(1,n+1):
            for b in range(n-a+1):
                for c in range(n-a-b+1):
                    d = n-a-b-c
                    r = F(a,n)
                    independent = F((a+b)*(a+c), n*n)
                    corr_ok = 25*(a*d-b*c)**2 <= (a+b)*(a+c)*(b+d)*(c+d)
                    check(independent <= (1+r)**2/4, "triangle bound on a table")
                    if d == 0 and b == c:
                        check(independent == (1+r)**2/4, "sharp example")
                        check(corr_ok == (3*a >= 2*n), "correlation threshold")
                    if corr_ok:
                        check(independent <= exchange_bound(r), "correlation correction")
                        tables += 1
    print("Cyclic exchanges and tables satisfying (E4)", cycles, tables)


def exchanges():
    # Deleted edges have product > 21/5. Retained edges have product in (3/5,1).
    check(F(5, 21) < F(3, 5) and F(3, 5)**2*F(21, 5) > 1, "two-step path")
    check(F(5, 3) < F(21, 5), "rectangle")
    # On [0,2/3], Z = (1+r)^2/4 - r(1-r)(2-3r)/11.
    # For larger r the second term vanishes.
    for p, lo, hi in [
        ([F(1, 4), F(1, 2)-F(2, 11), F(1, 4)+F(5, 11), -F(3, 11)], F(0), F(2, 3)),
        ([F(1, 4), F(1, 2), F(1, 4)], F(2, 3), F(1))
    ]:
        check(min(bernstein([i*p[i] for i in range(1, len(p))], lo, hi)) > 0,
              "Z increasing")
        check(min(bernstein([(3-2*i)*p[i] for i in range(len(p))], lo, hi)) > 0,
              "Z^(2/3)/r decreasing")
    r = ORDINARY/GRID_CAP
    tri = (1+r)**2/4
    z = exchange_bound(r)
    check(r == F(25,56) and z == F(981719,1931776), "published crossover")
    check(GRID_CAP**3*z**2 < F(357, 1000)**3 < LIMIT**3, "multi-edge estimate")
    check(GRID_CAP**3*tri**2 > F(363, 1000)**3, "triangle-only comparison")
    print("Exchange bound at crossover", z, float(GRID_CAP)*float(z)**(2/3))


def prime_tail(last, bound, omega, lam):
    if last:
        d = F(102, 100)
        check(omega >= F(7, 50) and bound == 100000 and lam == 0, "last row")
        check(bound**14 > 500**25 and bound**21 > 10000**25, "large primes")
        check(d**6/10000 < ZMAX and 1 < d*(1-d**4/500)*(1-F(1, 10000)), "last tail")
        check(F(1, 10000) < BETA**6*(1-F(1, 10000))**2, "last median")
        check(sum(gcd(i,210)==1 for i in range(210)) == 48, "residues")
        return 2*d**10*(F(48,210)*F(5,2)+F(16,bound))*F(1,100)

    d = F(1043, 1000)
    check(omega >= F(1244,10000) and bound >= 1024, "finite rows")
    check(1024**(4*1244) > 31**10000 and 1024**(6*1244) > 150**10000,
          "tail powers")
    check(F(150,149**2) < BETA**6 and d**6/150 < ZMAX, "tail cutoff")
    check((d*(1-d**4/31))**3*(1-F(1,150)) > 1, "tail median")
    coeff = d**4/(2*(1-d**4/31))
    check(coeff*F(26,25) < F(64,100), "tail C")
    check((10**7)**3 < F(26,25)**1250, "finite grid p^.0024")
    check(F(64,100) < isqrt(bound)*lam*base.loglo(bound), "no tail in L")
    return F(0)


def deletion(n1, omega, lam, weighted):
    last = n1 is None
    bound = 100000 if last else 1024 if weighted else 4096
    cap = 0 if last else 2*lam*(base.loglo(5*n1//4)+F(1,256))
    check(0 <= cap < F(3,5), "M")
    loss = prime_tail(last, bound, omega, lam)
    weights = {}
    a, b = (6*omega).as_integer_ratio()
    scale, t = 10**7, 10**8
    tb = t**b
    for p in base.primes(bound):
        v = int(p**(a/b)*t)-1
        check(v > t and v**b <= p**a*tb, "prime power")
        den = 80*(v-t)**2
        num = min(p,80)*t*v
        check(den*BETA**6 > num, "coarse median")

        # Raise the improved one-variable inequality to the sixth power.
        def good(j):
            h = 5*scale**10-5*j**4*scale**6+j**10
            return den*j**6*h**6 > num*(5*scale**6)**6*(scale**6-j**6)**5

        lo, hi = 0, 4*scale//5
        while lo+1 < hi:
            mid = (lo+hi)//2
            if good(mid):
                hi = mid
            else:
                lo = mid
        y = F(hi, scale)
        check(good(hi) and 0 < y**6 < ZMAX, "median tail")
        q = y**4*(1-y**6/5)
        cp = q/(2*(1-q))
        loss += 2*y**6*q*max(0, 1-lam*base.loglo(p)/cp)
        if weighted:
            upper = min(cp, lam*(base.loglo(p)+F(1,256)))
            weights[p] = base.ceil(base.unit*upper/(1-cap))
    check(cap+loss < F(4,5), "total deletion")
    if not weighted:
        check(cap+loss < F(51,100), "last three rows")
    print("n1, M, L, M+L", n1, float(cap), float(loss), float(cap+loss), flush=True)
    return cap, loss, weights


def arithmetic():
    check(BANDS[0][0] == 170000 and BANDS[-1][1] is None, "band endpoints")
    check(all(a[1] == b[0] for a,b in zip(BANDS, BANDS[1:])), "bands")
    check(F(28,100)*LIMIT < (LIMIT*F(9,10))**2, "one small coordinate")
    check(F(204,1000)*F(28,100) < ORDINARY**2, "residual block")
    check(ORDINARY < GRID_CAP*F(49,100), "unweighted rows")
    base.matrix_bounds(BANDS, LIMIT, F(81,82))
    for n,m,w,l in BANDS:
        omega, lam = F(w,10000), F(l,100000)
        weighted = n < 8000000
        cap, loss, weights = deletion(m, omega, lam, weighted)
        if weighted:
            check(5*m//4 <= 10**7, "grid length")
            cert = base.grid(n, m, omega, cap, loss, weights, ceiling=GRID_CAP)
            check(cert == GRID[n], "published matrix table")


def main():
    scalar_bounds()
    tilt()
    exchanges()
    exchange_examples()
    geometry()
    arithmetic()
    print("All additional finite checks passed for 1/81.")


if __name__ == "__main__":
    main()
