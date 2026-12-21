"""Exact local checks for triples.md and triple-support.md, Python 3.10+."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations
from math import gcd, isqrt, lcm
from random import Random


def height(u, v):
    return max(u, v) // gcd(u, v)


def triple_counts(V, L):
    """Count signed relations for unordered supports, then include all 6 orders."""
    coef = [x for x in range(-L, L+1) if x]
    counts = {}
    for i, j, k in combinations(range(len(V)), 3):
        u, v, w = V[i], V[j], V[k]
        hits = 0
        for a in coef:
            for b in coef:
                value = -a*u - b*v
                if value and value % w == 0 and abs(value) <= L*w:
                    hits += 1
        counts[i, j, k] = 6*hits
    return counts


def matching(V, cutoff):
    n = len(V)
    b = [[cutoff//height(u, v) if i != j else 0
          for j, v in enumerate(V)] for i, u in enumerate(V)]
    friends = [max((j for j in range(n) if j != i), key=row.__getitem__)
               for i, row in enumerate(b)]
    group = [min(i, j) if friends[j] == i else i for i, j in enumerate(friends)]
    return b, group


def check_stars(rng, tally):
    for n in range(3, 10):
        for step in range(16):
            V = sorted(rng.sample(range(1, 4*n), n))
            cutoff = 1 + step//2
            counts = triple_counts(V, 2*cutoff)
            T = sum(counts.values())
            b, group = matching(V, cutoff)
            stars = sum(b[i][j]*b[i][k] for i, j, k in permutations(range(n), 3))
            r = [sum(row)-max(row) for row in b]
            assert sum(x*x for x in r) <= stars <= T
            residual = sum(b[i][j] for i in range(n) for j in range(n)
                           if group[i] != group[j])
            assert residual <= 2*sum(r)
            for (i, j, k), count in counts.items():
                H = max(height(V[i], V[j]), height(V[j], V[k]), height(V[k], V[i]))
                assert count <= 6*4*cutoff*(1+F(4*cutoff, H))
                tally["triple_counts"] += 1
            tally["stars"] += 1


def check_changes(V, phases, tally):
    """Sweep all endpoints of both indicator families on a common integer scale."""
    q = len(V)
    shift = 20*sum(V)
    # The second time is t + 1/shift. All phases have denominator 17.
    assert all(q*v <= 2*shift for v in V)
    den = lcm(shift, *(17*q*v for v in V))
    points = {0, den}
    for v, phase in zip(V, phases):
        unit = den // (17*q*v)
        for j in range(v):
            for side in (-1, 1):
                x = ((j*17*q-phase*q+side*17)*unit) % den
                points.update((x, (x-den//shift) % den))
    ordered = sorted(points)
    _, labels = matching(V, 20000*q)
    blocks = [[i for i in range(q) if labels[i] == a] for a in sorted(set(labels))]
    assert max(map(len, blocks)) <= 2
    m = [0]*q
    active = [0]*len(blocks)
    pairs = Counter()
    one = outside = 0
    for left, right in zip(ordered, ordered[1:]):
        weight = right-left
        vals = []
        for mid in (left+right, left+right+2*(den//shift)):
            residues = [(mid*v+phase*(2*den//17)) % (2*den)
                        for v, phase in zip(V, phases)]
            vals.append([min(z, 2*den-z)*q <= 2*den for z in residues])
        delta = [int(y)-int(x) for x, y in zip(*vals)]
        used = [i for i, x in enumerate(delta) if x]
        for i in used:
            m[i] += weight
        for i, j in combinations(used, 2):
            pairs[i, j] += weight
        changed = [k for k, block in enumerate(blocks) if sum(delta[i] for i in block)]
        for k in changed:
            active[k] += weight
        if len(changed) == 1:
            assert abs(sum(delta)) in (1, 2)
            one += weight
        outside += weight * (sum(vals[0]) not in (1, 4))
        tally["event_intervals"] += 1
    assert sum(m)*10 == den
    assert 2*outside >= one
    for k, block in enumerate(blocks):
        assert 5*active[k] >= sum(m[i] for i in block)
        tally["block_changes"] += 1
    for i, j in combinations(range(q), 2):
        H = height(V[i], V[j])
        assert pairs[i, j]*den*q*H <= m[i]*m[j]*q*H + 8*den**2
        tally["pair_changes"] += 1
    assert one >= sum(active)-2*sum(n for (i, j), n in pairs.items()
                                    if labels[i] != labels[j])
    tally["sweeps"] += 1


def check_cubic(rng, tally):
    """Test the centered third moment and coefficient cancellation for unequal means."""
    for n in range(3, 11):
        triples = list(permutations(range(n), 3))
        for _ in range(10):
            # Row values are in tenths. Use a mixture of small nonbinary entries.
            rows = [[rng.randrange(11) if rng.random() < 2/n else 0
                     for _ in range(n)] for _ in range(13)]
            L = len(rows)
            totals = [sum(col) for col in zip(*rows)]
            p = [F(t, 10*L) for t in totals]
            mu = sum(p)
            a = 1+3*mu/2
            G = sum((F(sum(r), 10)-1)*(F(sum(r), 10)-a)**2 for r in rows)/L
            err = F(sum(v*(10-v) for row in rows for v in row), 100*L)
            U = sum((L*r[i]-totals[i])*(L*r[j]-totals[j])*(L*r[k]-totals[k])
                    for r in rows for i, j, k in triples)
            U = F(U, 1000*L**4)
            raw = sum(r[i]*r[j]*r[k] for r in rows for i, j, k in triples)
            products = F(sum(totals[i]*totals[j]*totals[k] for i, j, k in triples),
                         (10*L)**3)
            cross = sum((mu-p[i]-p[j])*F(sum(r[i]*r[j] for r in rows), 100*L)
                        for i, j in permutations(range(n), 2))
            assert F(raw, 1000*L) == U+3*cross-2*products
            assert G <= U+a*a*(mu-1)-2*products+(2*a+1)*err
            assert a*a*(mu-1)-2*mu**3 == (mu-2)*(mu*mu+5*mu+2)/4
            tally["cubic_expansions"] += 1


def check_components(rng, tally):
    """Test component normalizations and the lift of two pair relations."""
    for _ in range(80):
        V = sorted(rng.sample(range(1, 100), 18))
        K = rng.randrange(2, 8)
        unused = set(V)
        components = []
        while unused:
            stack = [unused.pop()]
            group = set(stack)
            while stack:
                v = stack.pop()
                for u in list(unused):
                    if height(u, v) <= K:
                        unused.remove(u)
                        group.add(u)
                        stack.append(u)
            scale = gcd(*group)
            assert max(group)//scale <= K**(len(group)-1)
            components.append((scale, max(group)//scale))
            tally["components"] += 1
        cutoff = 10
        for (a, r), (b, s), (c, t) in combinations(components, 3):
            x, y = b//gcd(a, b), a//gcd(a, b)
            z, w = c//gcd(a, c), a//gcd(a, c)
            lifted = set()
            for i in range(1, cutoff//max(x, y)+1):
                for j in range(1, cutoff//max(z, w)+1):
                    coeff = ((i*x+j*z)*s*t, -i*y*r*t, -j*w*r*s)
                    assert sum(U*V for U, V in zip(coeff, (a*r, b*s, c*t))) == 0
                    assert max(map(abs, coeff)) <= 2*cutoff*max(r, s, t)**2
                    assert coeff not in lifted
                    lifted.add(coeff)
                    tally["lifted_relations"] += 1


def check_constants():
    q = 100000
    T = F(1, 10000)
    S = (1+2*F(1, 100))/10000
    lower = (F(1, 50)-F(1, 100)-8*S)/2
    upper = 17*T+8*T+F(58, 50000)+F(48, q)
    assert lower > upper
    print(f"P lower={lower}, P upper={upper}, difference={lower-upper}")
    # Substitute the worst admissible q for each decreasing error in the second proof.
    for B in (1, 2, 10, 10**6):
        Z = 10**8*(1+isqrt(B-1))
        q = Z**8
        s, K = Z, Z**6
        assert F(6*(B+1), s*(s-1)) <= F(1, 10**12)
        D = F(1, 10000)+F(2, 10**12)
        exceptional = 6*B*(s*s*(F(4, q)+F(2, K))+F(4*s, Z**6)+F(16*s**3, q*q))
        assert F(8, Z**7)+exceptional <= F(1, Z)
        err = F(2, Z**5)
        assert F(1, Z)+F(48*s, q)+9*err <= F(2, Z)
        assert 2-F(4, Z)-32*(D+err) > F(199, 100)
        assert 17*D+20*err+F(2, Z) < F(2, 1000)
        assert (4*s+F(4*s, Z**3))/(1-F(1, Z**3))-4*s <= F(10, Z**2)
        bound = F(5, Z**5)
        assert bound**2 > F(1, Z**10)+F(6*B, K*K)+bound/K
        assert F(1, 2)-(F(1, 2)+F(10, Z**2))**2-50*s*s*bound > F(24, 100)


def run():
    rng = Random(20261221)
    tally = Counter()
    check_constants()
    check_stars(rng, tally)
    for n in (10, 13, 16, 19, 22):
        for scale in (1, 2, 5):
            V = sorted(rng.sample(range(1, scale*n+1), n))
            check_changes(V, [0]*n, tally)
            check_changes(V, [rng.randrange(17) for _ in V], tally)
    check_cubic(rng, tally)
    check_components(rng, tally)
    print(dict(sorted(tally.items())))


if __name__ == "__main__":
    run()
