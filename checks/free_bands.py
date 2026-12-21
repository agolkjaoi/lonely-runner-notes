"""Check the finite steps in notes/free-bands.md. Run with Python >=3.10.

No third-party packages. The SAT search generates a proof. A separate, simpler
verifier checks every clause by reverse unit propagation from the actual CNF.
"""
from collections import defaultdict
from itertools import combinations, product
from math import gcd


def check_prime_fibers():
    """In an order-p fiber the unit set is either F_p or F_p minus zero."""
    for p in (7, 11, 13):
        R = set(range(p))
        for W in (R, R-{0}):
            # By translation in a full fiber, or scaling in a punctured one,
            # a specified free point can be called 1.
            count = 0
            for size in (1, 2, 3):
                for rest in combinations(sorted(W-{1}), size-1):
                    A = {1, *rest}
                    other = sorted(W-A)
                    for flags in product((0, 1), repeat=len(other)):
                        B = {r for r, flag in zip(other, flags) if flag}
                        H = W-A-B
                        count += 1
                        if any((2*h-b)%p in A for h in H for b in B):
                            continue
                        possible = R-{(a-b)%p for a in A for b in B}
                        possible -= {(2*a-2*h)%p for a in A for h in H}
                        if all(any(j*r%p in possible for j in (1,2,3,4)) for r in R):
                            raise ArithmeticError((p, A, B, H))
            print(f"p={p}, unit points={len(W)}: excluded {count} assignments")


def clauses(multiplier):
    names = {}
    cnf = set()

    # Symbols refer to formal integer labels. We impose no periodicity on r.
    # k = 0,...,7 denotes 0+, 1-, 1+, 2-, 2+, 3-, 3+, 4- respectively.
    def cell(k, r):
        if k < 0:
            k,r = -1-k,-r
        if k not in range(8):
            raise ValueError((k,r))
        return names.setdefault((k,r), len(names)+1)

    def add(*lits):
        s = set(lits)
        if not any(-x in s for x in s):
            cnf.add(tuple(sorted(s)))

    def row(e,r,a):
        return {j:cell(4*j+e,r+j*a) for j in (-2,-1,0,1)}

    labels = range(-14,15)
    add(-cell(3,1))
    add(-cell(7,2))
    for a in labels:
        if gcd(a,30)!=1:
            continue
        guard = (cell(3,a),cell(7,2*a)) if a!=1 else ()
        for r in labels:
            X,Y = row(0,r,a),row(1,r,a)
            Xminus,Yminus = row(0,-r,a),row(1,a-r,a)
            for z in (X,Y):
                add(*guard,*z.values())
                for v,w in combinations(z.values(),2):
                    add(*guard,-v,-w)
            for j in X:
                for k in X:
                    if j<k:
                        add(*guard,-X[j],-Y[k])
                    if j+k>0:
                        add(*guard,-X[j],-Xminus[k])
                    if j+k < -1:
                        add(*guard,-Y[j],-Yminus[k])
    for r in labels:
        add(*(cell(0,j*r) for j in (1,2,3,4)))
        add(*(cell(2*j-1,j*r) for j in (1,2,3,4)))
        for s in labels:
            if gcd(30,r,s)!=1:
                continue
            add(cell(0,s),*(cell(3,r+j*s) for j in (-1,0,1)),
                *(cell(7,2*r+j*s) for j in (-1,0,1)))
            for e in (0,1):
                add(cell(3,r),cell(7,2*r),*row(e,s,r).values())

    # Negation of the asserted conclusion for this multiplier.
    add(cell(3,multiplier),cell(7,2*multiplier))
    return sorted(cnf)


def verify_rup(base, proof):
    """Verify by unit propagation, with no use of the search's watched lists."""
    all_clauses = []
    where = defaultdict(list)
    units = []

    def insert(c):
        i = len(all_clauses)
        all_clauses.append(c)
        for v in c:
            where[v].append(i)
        if len(c)==1:
            units.append(c[0])

    def conflict(c):
        # Assume every literal in the proposed new clause false.
        stack = units + [-x for x in c]
        known = set()
        remaining = {}
        while stack:
            x = stack.pop()
            if -x in known:
                return True
            if x in known:
                continue
            known.add(x)
            for i in where[-x]:
                clause = all_clauses[i]
                left = remaining.get(i,len(clause))-1
                remaining[i] = left
                if left==0:
                    return True
                if left==1:
                    stack.append(next(t for t in clause if -t not in known))
        return False

    for c in base:
        insert(c)
    if not proof or proof[-1]!=():
        raise ArithmeticError("No empty clause")
    for i,c in enumerate(proof):
        if not conflict(c):
            raise ArithmeticError(("RUP failed",i,c))
        insert(c)


def refute(clauses):
    # All newly inferred clauses are checked by literal propagation alone.
    base=sorted(set(tuple(sorted(set(c))) for c in clauses))
    def engine():
        val=set()
        why={}
        level={}
        trail=[]
        watch=defaultdict(list)
        score=defaultdict(float)
        vs=sorted(set(abs(l) for c in base for l in c))
        def enqueue(l,c):
            if -l in val: return c
            if l not in val:
                val.add(l);why[l]=c;level[l]=depth;trail.append(l)
            return None
        def propagate(start):
            while start<len(trail):
                bad=-trail[start];start+=1
                lst=watch[bad]
                i=0
                while i<len(lst):
                    c=lst[i]
                    if c[0]==bad:c[0],c[1]=c[1],c[0]
                    if c[0] in val:
                        i+=1;continue
                    for j in range(2,len(c)):
                        if -c[j] not in val:
                            c[1],c[j]=c[j],bad
                            watch[c[1]].append(c)
                            lst[i]=lst[-1];lst.pop()
                            break
                    else:
                        if enqueue(c[0],c)!=None:return c
                        i+=1
            return None
        def add(c):
            watch[c[0]].append(c);watch[c[1]].append(c)
        depth=0
        for c in base:
            if len(c)<=1:
                if not c or enqueue(c[0],c)!=None:
                    yield ();return
            else:add(list(c))
        start=0
        bump=1
        while True:
            conflict=propagate(start)
            start=len(trail)
            if conflict is None:
                if len(trail)==len(vs): raise ArithmeticError("satisfiable")
                v=max((x for x in vs if x not in val and -x not in val),key=lambda x:score[x])
                depth+=1;enqueue(-v,None);continue
            if depth==0:
                yield ();return
            learnt=set(conflict)
            for x in reversed(trail):
                if sum(level[-y]==depth for y in learnt)<=1:break
                if -x in learnt:
                    learnt.remove(-x)
                    learnt.update(i for i in why[x] if i!=x)
                    score[abs(x)]+=bump
            c=sorted(learnt,key=lambda y:(-level[-y],y))
            yield tuple(c)
            for y in c:score[abs(y)]+=bump
            bump*=1.05
            depth=level[-c[1]] if len(c)>1 else 0
            while trail and level[trail[-1]]>depth:
                val.remove(trail.pop())
            start=len(trail)
            if len(c)>1:add(c)
            enqueue(c[0],c)
    return list(engine())

check_prime_fibers()
for multiplier in (7,11):
    cnf = clauses(multiplier)
    learnt = refute(cnf)
    verify_rup(cnf,learnt)
    if len(cnf) != 7088:
        raise ArithmeticError(("Unexpected number of clauses", multiplier, len(cnf)))
    print(f"Multiplier {multiplier}: {len(cnf)} clauses, {len(learnt)} RUP steps verified")

# Final modulus-12 classification
R = range(12)
U = (1,5,7,11)
# On 0<x<1 the four choices of lift j have positive-speed residues below.
def residue(j,r,a):
    return {0:r, -1:a-r, 1:a+r, -2:2*a-r}[j] % 12

def states():
    # Enumerate the assignment for a=1, with pruning by uniqueness for other a.
    # The bits in each occupied[a] encode which r already have a chosen term.
    masks = {j:set() for j in (0,-1,1,-2)}
    occupied = {a:set() for a in U}
    def search(r):
        if r==12:
            yield tuple(frozenset(masks[j]) for j in (0,-1,1,-2))
            return
        for j in masks:
            v = residue(j,r,1)
            targets = {a:(r+j*(1-a))%12 for a in U}
            if any(targets[a] in occupied[a] for a in U):
                continue
            masks[j].add(v)
            for a in U:
                occupied[a].add(targets[a])
            yield from search(r+1)
            for a in U:
                occupied[a].remove(targets[a])
            masks[j].remove(v)
    yield from search(0)

def indices(X):
    ans = {}
    for a in U:
        for r in R:
            choices = [j for j,m in zip((0,-1,1,-2),X) if residue(j,r,a) in m]
            if len(choices)!=1:
                raise ArithmeticError("invalid state")
            ans[r,a]=choices[0]
    return ans

def initial(X):
    L,B,T,H=X
    if not all(any(k*r%12 in L for k in (1,2,3,4)) for r in R):
        return False
    return all(s in L or any((r+j*s)%12 in B or (2*r+j*s)%12 in H
                            for j in (-1,0,1))
               for r in R for s in R if gcd(r,s,12)==1)

def near_one(X,Y):
    L,B,T,H=X
    l,b,t,h=Y
    return all(r in l or 2*r%12 in B or 3*r%12 in t or 4*r%12 in H for r in R)

S=list(states())
J={X:indices(X) for X in S}
G=[X for X in S if all(J[X][r,a]+J[X][(a-r)%12,a]>=-1 for a in U for r in R)]
pairs=[(X,Y) for X in G if initial(X) for Y in G
       if near_one(X,Y) and all(J[X][k]>=J[Y][k] for k in J[X])]
def template(k):
    m=frozenset(range(0,12,k))
    return tuple(m if j<k else frozenset() for j in range(4))
expected={(template(k),template(k)) for k in (1,2,3,4)}
if len(S)!=400 or len(J)!=400 or len(G)!=83 or len(pairs)!=4 or set(pairs)!=expected:
    raise ArithmeticError((len(S),len(G),len(pairs)))
print("400 states, 83 after reflection, 4 pairs")
for k in (1,2,3,4):
    print(k, [sorted(m) for m in template(k)])
