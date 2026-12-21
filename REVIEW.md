# Lonely Runner research notes · Independent review guide

**Status as of 2026-12-21** — These are my research notes on the Lonely Runner conjecture. I use AI to develop and check the arguments. The general conjecture is unresolved in these notes. The arguments have not undergone independent peer review or formal verification. No priority claim is made.

The detailed notes are in Japanese. This guide states the claims in English, distinguishes their dependencies, and identifies places where a proof review could be most useful. The section and equation numbers below refer to the individual source files.

## Problem and conventions

Fix one runner as stationary. The other runners start at the same point with distinct positive integer speeds $V$, with $q=|V|+1$. Write $\|x\|$ for the distance to the nearest integer. The target is

$$
M(V)=\max_{t\in[0,1]}\min_{v\in V}\|vt\|\ge1/q.
$$

For any subset $A$ use the **original** threshold $1/q$ and define $D_q(A)$ as the measure of times in $[0,1]$ when all speeds in $A$ have distance strictly greater than $1/q$. Only the two notes about triples also allow arbitrary initial phases. Some earlier notes use $n=q-1$. Symbols such as $B$, $C$ and $k$ are local to each note.

- $D_q(V)=0$ covers both equality and a counterexample. A counterexample requires a strict upper bound $M(V)<1/q$.
- In the ordinary integer setting an exact finite test can evaluate all times $t=j/(u+v)$ with $u,v\in V$, allowing $u=v$, and $0\le j\le u+v$. At a maximum the piecewise linear lower envelope changes from a positive to a negative slope. This test can be expensive for large speeds.
- Use $V=\{1,\dots,q-1\}$ as a control for equality. An argument purporting to prove strict separation for every input must fail on this family.

## Uniform bound using exchanges among three edges

[endpoint-81.md](notes/endpoint-81.md) proposes (A81), $M(V)>(1+1/81)/(2n)=41/(81n)$ for $n=q-1\ge2$ with zero initial phases. The proof uses parts of [endpoint-84.md](notes/endpoint-84.md). Its opening table lists the dependencies. To review the exchange argument on its own, start with (E3)–(E4) and §5.

1. In §§1–2 check which geometric inequalities are used with the new coefficients for $n\le170000$. For larger $n$, check both orientations of (P1) and the bound on $\mathbb E[W I_{<7}]$. The old grouping estimate alone is insufficient because $0.361\cdot0.74<0.27$.
2. In §§3–4 vary both marginals at the maximizer. Check the correlation bound $1/5$ in (E4), the degree-39 polynomial for (E5) and the reduction from two unequal tail masses in (E6) to one variable in (E7).
3. In §5 check the two-step path obstruction, the weighted triangle count and the rectangle around each retained edge. Verify when the lower estimate for (E10) is increasing in both variables. A failed exchange between retained edges is counted twice in the integral of $u_k$. Section 5.4 gives an abstract example attaining the triangle bound under the product constraints alone.
4. In §§6–7 check the prime tail for the first two bands where $8\omega<1$. Keep the factor $N/n=81/82$ for small coordinates. When both coordinates exceed 7, compare the bounds at $r=25/56$. The triangle restriction alone gives about $0.363533$, and (E8) lowers this to about $0.356622$. The contradiction requires an upper bound below $0.361$ in every case.

## Uniform bound using three widths

[endpoint-84.md](notes/endpoint-84.md) proposes $M(V)>(1+1/84)/(2n)=85/(168n)$ for $n=q-1\ge2$ and zero initial phases. The first draft used $1/92$. The argument stands on its own. Section 14 compares the two drafts and identifies which checks are finite.

1. Start with (G1)–(G3). Check why the same overlap can be subtracted at all three widths $1,5/6,1/15$ and how the conditional average changes under $p\mid j$. In §5 derive (G7a) in both orientations, then match the five inequalities to the polynomial tests, including $x=1/12$ and the boundary $\lambda=0$ after clearing denominators.
2. For $n\le170000$, check the coprimality restrictions, the interchange of complementary divisors and the pruning bound in (S3). In §7 check $Y_0=5D$ within each class and $Y_0\ge1/2$ across classes, especially when the valuations at both 2 and 3 change. The resulting lower bound is $0.4225$ and the upper bound is $609357/1445000$.
3. For §8 check the conditional law defining $C_F$. The coefficient of $L-C$ is $\kappa=2.4r$ for $R\le20$. For larger $R$ the estimate uses a separate $0.009L$ term. Check (P1) when just one orientation crosses the cutoff and verify that subtracting $4.8I_1$ is justified. In (3) subtract the exact rational values before rounding.
4. For §§9–13 check the normalization in (4), both marginal distributions, the transfer of the deletion estimate in (8a) and the exchange of partners in (9a). Verify the direct sum of matrix blocks, the minimum in the two star blocks and the upper sums for (14). The two upper estimates in §13 must apply to the same retained mass. The normalized maximum is forced above $0.38350$ and below $0.380$.

## Earlier uniform bound from endpoint overlaps

[endpoint-210.md](notes/endpoint-210.md) proposes $M(V)>(1+1/210)/(2n)=211/(420n)$ for $n=q-1\ge2$ and zero initial phases. The first draft of this argument gave a relative improvement of $1/250$. The argument is self-contained. The earlier $1/30000$ proof and its correction are preserved separately.

1. In (G1)–(G3), retain the crossing interval with the furthest right endpoint and subtract the overlap once. Check the two widths, the cases in (G5), and the reciprocal orientation in §5. For (G8), the prime 2 may still contribute at full width. Check the two one-term bounds before summing over rows.
2. In §6, derive the cancellation factor $ab$ and the interval of incomparable divisors. Check the symmetric chain decomposition and how repeated prime factors limit the number of choices to 6, 20 or 26. In §7 the mismatch penalty contains $W$. Check the tail integral, the lower bound in (1) and the allocation of cross-class losses outside the largest class. These steps would force $n>170000$.
3. Verify the weighted tail calculation in (G9)–(G11) and (3) without assuming independence between the overlap and the indicators. At the maximum in §9, check that the edge marginals coincide with the optimized distributions. In §10 check the common median, both tails, the exponent $207/250$ and the integral beyond $10^5$.
4. For (9)–(13), verify cancellation on retained edges, the factor $1/(1+z)$ in the matrix entries before taking powers, and both signs in the count modulo 30 used for (12a). Check both estimates at $T=5000$. Section 13 returns to the measure before deleting edges. For this revised choice of weights and exponents, the lower bound exceeds $0.505$ and the upper bound is below $0.502$. The original constants are listed in §14 for comparison.

## Splitting the speeds with no upper bound on their size

[scale-separation.md](notes/scale-separation.md) writes $V=gS\sqcup T$ with $k=|T|$ and $n=q-1$. Write $v/g=p_v/h_v$ in lowest terms for each $v\in T$. Check how the random lift in (2) separates the roles of the numerator and denominator. The speeds in $T$ need not be the largest.

1. If $n\ge400$, $k\le n/3$ and every $p_v$ is at least nine times the mean of $S$, then $M(V)\le1/n$ would force an odd-support relation on $S$ with coefficients in $\{-1,0,1\}$. Check the interpolation of the Fejér kernels in §2, the small-distance case of (6), and the coefficient norms in (7).
2. If $S$ is the initial segment through $\lfloor q/2\rfloor$ and $q\ge4$, the explicit numerator threshold in (13) and the following display is $O(q\log q)$. Verify the separate probability laws in (9) and (10) and the rounding when $2h_v/q$ is integral. For arbitrary $S$ of this size, (13a) uses [endpoint.md](notes/endpoint.md). Applying [endpoint-210.md](notes/endpoint-210.md) gives the factor 105 in (13b). Applying [endpoint-84.md](notes/endpoint-84.md) gives the factor 42 in (13c). Assuming (A81) from [endpoint-81.md](notes/endpoint-81.md) gives the factor $81/2$ in (13d).
3. Section 4 assumes a counterexample with the fewest runners. Check that the strict failure of separation gives a longer interval for the tail cover at the original threshold. The resulting strict inequalities (14) and (15) concern every split with $1\le k<q/2$. They need not apply to tight sets.
4. Section 5 assumes strict failure and separation for the prefixes of size at least $\lfloor q/2\rfloor$ and less than $n$. It bounds $v_n/v_{\lfloor q/2\rfloor}$ by $(4/3^{3/4})^q\exp(O(q^{3/4}\log q))$. Review the two boundary cases in (18), the component count and the reciprocal sum in §5.2. In §5.3 check which pairs of successive steps can use (20), the grouping from the right and the direction of the midpoint inequality. See (17) and (21) for finite bounds.

## A nearly full lower half at height $13q/4$

[height-13-4.md](notes/height-13-4.md) proposes that if $A\subseteq\{1,\ldots,\lfloor 13q/4\rfloor\}$, $|A|=q+o(q)$, $D_q(A)\to0$ and the number of holes through $\lfloor q/2\rfloor$ divided by $q$ has upper limit at most $1/3000$, then $|A\setminus\{1,\ldots,q-1\}|=o(q)$. This argument changes the assignment in §8 of the single-grid draft. It is independent of the band classification. The separation and measure corollaries use Proposition A and Proposition C respectively.

1. Check the one-sided shift in (3)–(4) and the order of limits for the sieve in §2.2. In (6), include holes whose smallest available multiplier exceeds four. Check all five rows in §3.1 and the jump in the cumulative length used in (10).
2. Distinguish the sets of unused speeds in (6) and (14). Check why a marked speed for an odd denominator in §5 forces a missing even integer, and why the restriction to half the interval for multiples of three prevents double counting.
3. For (19), check the factor of two for the second residue when the denominator is even. For $d/q<1/7$, check the product of the count of units and the fraction of the shift interval. The numerical test for (20) does not establish these analytic reductions.
4. Section 7 gives an independent separation argument when every speed is in the scaled range. Check the use of strict covering at the shift $1/2$, the exact accounting of marks and the short-interval estimate following (23). This part does not use Proposition A. The time $1/(gq)$ is obtained under the counterexample assumption only.

## Stability from one denominator near $q$ or $2q$

[single-grid.md](notes/single-grid.md) proposes the following sufficient condition. For some absolute $\epsilon>0$ and all sufficiently large $q$, suppose at most $\epsilon q$ speeds exceed $4q$. One integer $d$ satisfying

$$
\min(|d/q-1|,|d/q-2|)<\epsilon,\qquad
\varphi(d)/d>1-\epsilon,\qquad d,2d,3d\notin V
$$

would imply $M(V)\ge1/q$. The argument gives no numerical value for $\epsilon$. A counterexample without such a denominator is outside this test.

1. [free-bands.md](notes/free-bands.md) supplies the stability argument. After discarding $o(q)$ speeds above $4q$, a denominator is free if none of its positive multiples remains. Under $D_q(V)\to0$ and the positive proportion hypothesis (C), the proposed conclusion is proximity within $o(q)$ replacements to some $k\{1,\ldots,q-1\}$ for $1\le k\le4$. Fix the sieve and band width before taking the limit in $q$. Check the uniform lower bound (2), the energy argument in (3)–(4), the one-sided derivative (8), and the translation of (9), (12), (13), (16) into clauses. The two SAT refutations have separate unit-propagation checks. The logical translation still requires mathematical review.
2. In [single-grid.md](notes/single-grid.md) §3, the **first** denominator uses $M(V)\le1/q$ to cover every perturbed grid point. Later denominators only require $D_q\to0$. Check (6) at both scales, the uniform second moment (8), and (9) when the multiplier is a nonunit. For $d/q\to1$ also check the direction of the shift in (Q8) and the contradiction in §6.5. Passing from stability to separation uses Proposition A of [outliers.md](notes/outliers.md). The measure bound (11) is independent of that proposition.
3. Section 8 has a separate claim. If $D_q(V)\to0$ and only $o(q)$ speeds exceed $3q$, let $L_0$ count the missing integers through $\lfloor q/2\rfloor$. The proposed bound on speeds at least $q$ coprime to 30 is $6L_0+o(q)$. The first draft used the coefficient $2184/59$. Check the extra length $(x-1/2)/20$ for type II, the two cases modulo 5, and the averaging over all integers in (10a). The deduction of stability when $L_0=o(q)$ also uses the band argument.
4. Section 7 exhibits an obstruction to discarding arbitrary exceptions on a single grid after rescaling. Under the distance assumption of §10.1, §10.2 extends the prime count to families of composite denominators. Check the lower bound (15), the order of summation leading to (16) and the maximum multiplicity $R$ of a shared prime. The prime-sized estimate (14) additionally needs a power lower bound on every prime factor.

## Earlier uniform lower bound from interval endpoints

[endpoint.md](notes/endpoint.md) proposes $M(V)>(1+1/30000)/(2n)$ for every set of $n\ge2$ distinct positive integer speeds, with all initial phases zero. The first draft of this note used a relative improvement of $10^{-8}$. It is self-contained and still falls short of $1/(n+1)$. There is no claim of formal verification or priority.

**Correction to §6.** The previous derivation of $z<0.32$ dropped a factor of two after Cauchy–Schwarz. The revised (16a) counts both signs of the valuation difference. Check the maximum at the real cutoff $P=1100$, the bound $\kappa_p^2<1/12$, and the two separate concavity arguments for $F_p(z)$ and $\Psi(y^4)$. The new cutoff $z<0.42$ suffices for the same table after (17). The test $F_{1103}(0.40)>1$ concerns the scalar inequality alone.

The proof assumes the forbidden intervals cover the entire line. The intervals beginning near a right endpoint must then cover the next half-length. A weighted graph on pairs of speeds measures how often such contacts can occur. The two bounds on its weight are incompatible. Suggested checks are as follows.

1. In (2)–(4), rederive the determinant and the floor integral. Multiple positive multiples can lie in the contact window. The auxiliary estimate uses $\max(x,3/4)$, since a bound of $x$ fails already at $N=2,v=5,w=4$. Check that (7) still gives (8).
2. For (10)–(13), only count valuation differences on sufficiently close pairs. The charge per ordered pair is $0.994$. Verify the independence of the divisibility indicators before conditioning on a bad endpoint, and the loss from the random shift of the logarithmic partition.
3. In (14)–(18), the objective is maximized over arbitrary vertex subsets on both sides as well as fixed valuations. The vertices use uniform counting measure, while the edge distribution is weighted. Distinguish the one-sided estimate (15) from the restriction to two subsets in (16).
4. Check the cancellation of $J$ and $K$ in (19)–(20), including rational denominators and the case of a side of size one. The lower bound for the total weight divided by $n^2$ is $1331829/1952500$. The upper bound is $0.6724$, leaving a gap of $4742/488125$.

## Three additions to the first public version

The [supplement](notes/supplement.md) revisits the first public version (112a171). Its three parts can be reviewed separately. All phases are zero and $n=q-1$.

1. **A relation among the slower runners.** If $M(V)\le 1/n$ and $n\ge400$, §1 proposes that deleting the fastest $\lfloor n/15\rfloor$ runners leaves a relation with coefficients in $\{-1,0,1\}$ and odd support. This improves the order of the deletion bound in [prefix.md](notes/prefix.md). Check the local covering estimate (1), the slow-runner integral (3) and the Parseval argument (4). The additional argument in §1.4 enlarges the interval to give $\lfloor n/14\rfloor$ deletions for $n\ge1500$. Check the endpoint at distance $1/2$ and the weight $1-4kr$ in (4a). The argument concerns the largest speeds only.
2. **A limitation of triple counts.** For the Erdős–Turán Sidon family in §2, all but $O(p^{5/2+o(1)})$ unordered triples have a relation with three nonzero coefficients bounded by $3p$ in absolute value. The sumset has maximum size and one explicit time gives $M(V)>1/p$. This example tests what can follow from counting triples alone.
3. **A conditional density estimate.** Under the signed sumset hypothesis in B, put $h=\min_{g\ge1}|V\setminus g\{1,\ldots,q\}|$ for integer $g$. For fixed $0<\alpha<1$ and $h\ge q^\alpha$, §3 proposes $D_q(V)\ge c(h/q)^2$. It relies on the measure estimates in the original proofs, the Dumitru–Nacu stability theorem and Proposition C. Check the subsequence argument in (6), the cases that reach Corollary B, and the completion to exactly $q-1$ normalized speeds. Existence of a single time at distance at least $1/q$ does not imply the measure estimate.

## A. Sparse relations and changes in multiplicity

Start with [triples.md](notes/triples.md). Let $T_L$ count ordered distinct speeds $u,v,w$ together with nonzero integer coefficients of absolute value at most $L$ satisfying $au+bv+cw=0$. Signs and multiples count separately. The proposed implication for $q\ge100000$ is

$$
T_{100000q}(A)\le 10^{-4}q^3
\quad\Longrightarrow\quad D_q(A)>10^{-4},\qquad |A|\le q.
$$

The argument groups runners into pairs or singletons and estimates how often exactly one group changes its count under a fixed time shift. A smoothed third moment of $(X-1)(X-4)^2$ gives an opposing bound, where $X$ counts the runners within distance $1/q$ of the origin. Check §§3–5, especially the injection into triples, the conditional probability of opposite changes within a pair, and the errors in (8)–(11).

[triple-support.md](notes/triple-support.md) asks how many **different unordered sets of three runners** must support a relation. Its proposed consequence for $D_q(V)=0$ and each fixed $\varepsilon>0$ is a lower bound

$$
c_\varepsilon q\left(\frac{\log q}{\log\log q}\right)^2
$$

for the number of such sets with coefficient bound $q^{1+\varepsilon}$, for sufficiently large $q$. The quantitative statement also allows an exceptional family of triples. Check the normalization by the gcd of each connected component, the lifting of frequency relations to representative speeds, and the uniformity of all constants when the size of the exceptional family grows. The two notes share the smoothing kernel and counting arguments. The second does not require the numerical conclusion of the first as an axiom.

## B. Structured speed sets

Read these files in order. A link labelled “previous note” inside a file can also be historical. The dependencies below concern the mathematical claims.

1. [outliers.md](notes/outliers.md) proposes separation when all but a sufficiently small fixed fraction of speeds lie in $g\{1,\ldots,q\}$ for some positive integer $g$. The exceptional speeds have no height bound. Check the zero case of (5), the conditional probability in (8), the passage from a congruence to equality in §4, and the order of choosing the constants in §§5–6. Corollary B additionally uses the external stability theorem linked in §7. The external classification invoked in §8 is separate.
2. [density.md](notes/density.md) uses the same windows. For fixed $0<\alpha<1$ and $q^\alpha\le k\le\delta q$, where $k$ is the number outside that progression, it proposes a lower bound of order $(k/q)^2$ for $D_q(V)$ and exhibits examples of the same order. Check disjointness of the intervals in (C1) and both cases of the residual count in §2.
3. [dilations.md](notes/dilations.md) proposes an estimate for the measure of a union of inverse images under integer dilations. The main proof obligation is the comparison of ranks and measures across changes of scale in (3)–(7). The translated progression result uses Corollary B from the first file.
4. [two-progressions.md](notes/two-progressions.md) treats two progressions with the same common difference and total length at most $(1+\delta)q$, allowing at most $\delta q$ exceptional speeds. Check the uniformity in the second starting point and denominator, the endpoint case in §5, and the sign changes in §8. The proposed sumset criterion in §7 further depends on the precise hypotheses of the cited Freiman and Jin structure theorems.

The sumset criterion would give separation if, after removing at most $\varepsilon q$ speeds and choosing signs, the remaining set $A$ satisfied $|A+A|\le(3+\varepsilon)|A|$ for a sufficiently small absolute $\varepsilon>0$ and sufficiently large $q$.

## C. Earlier approaches

[resonance.md](notes/resonance.md) and [prefix.md](notes/prefix.md) use signed subset sums and cotangent correlations. The latter proposes that an odd-support relation with coefficients in $\{-1,0,1\}$ must survive the removal of a specified number of largest speeds when $M(V)\le1/q$. Check the definition of $n$, the ranges of $k$, and the distinction between a sufficient certificate and an inconclusive test.

[schanuel-lonely-runner.md](notes/schanuel-lonely-runner.md) and [atg-lonely-runner.md](notes/atg-lonely-runner.md) document exploratory arguments. Treat the external transcendence statements as inputs requiring separate verification. The waiting-time condition still contains the original conjecture. The proposed results in A and B do not rely on Schanuel’s conjecture or Arithmetic Tensor Geometry.

## Where the argument stops

The two principal lines of attack impose different conditions. Many short three-speed relations can coexist with many distinct pair sums. No argument here proves that those two features are incompatible with $M(V)<1/q$. In the moment method, taking absolute values of Fourier terms loses their signs. The distinction between tight sets and genuine counterexamples remains essential in any proposed next step.

## Reproducing the checks

From the repository root, use Python 3.10 or newer and run `python -B check.py`. The scripts use the standard library and assertions. Run individual commands without `-O`.

| Command | Scope |
|---|---|
| `python -B checks/endpoint_81.py` | Checks the revised geometry, the polynomial in (E5), exchange bounds, prime sums and matrices in nine bands. For (A81), run the next script as well. |
| `python -B checks/endpoint_84.py` | Checks 198 area examples, 5,319 polygons, truncated divisor sums, 256 conditional masks, 935 cutoffs, prime sums, matrix bounds and the first draft's two scalar comparisons. |
| `python -B checks/endpoint_210.py` | Reproduces the original $1/250$ comparison and checks the $1/210$ constants, including 30 covers at two widths, 2,580 pair tests, divisor counts, prime distributions, both tails and matrix bounds. |
| `python -B checks/scale_separation.py` | Checks 23,400 lift counts, 14,682 kernel coefficients, 511 subset parity examples and 11,970 integrals. Compares bounds with exact interval unions in 422 examples. Tests 2,148 boundary cases, the grouping of step indices and the midpoint product. |
| `python -B checks/height_13_4.py` | Checks the affine pieces, 17 breakpoints after averaging over 5, moment bounds and the final inequalities. Also tests 70,158 upper-window incidences and 274,040 lower-window cases. |
| `python -B checks/free_bands.py` | Enumerates fibers of orders 7, 11 and 13, verifies both SAT refutations and reduces the 400 states modulo 12 to four endpoint pairs. |
| `python -B checks/single_grid.py` | Checks (4) on 22,143 vectors, the multiplier sets and 89,100 shared-factor examples. Enumerates 4,626 assignments and checks 190 residue and breakpoint pairs, the seven positive breakpoints of the two bounds and the product estimate. |
| `python -B checks/endpoint.py` | Enumerates contacts in 33 actual covers and checks the exponential moment, the original bound in (16a), the regression at $p=1103$, the prime tail and the gap between the final bounds. |
| `python -B checks/triples.py` | Counts relations, sweeps all breakpoints for sample shifts, checks cubic expansions and numerical inequalities. |
| `python -B checks/dilations.py` | Checks ranks, unions of inverse images, and candidate times in the progression cases. |
| `python -B checks/outliers.py --check` | Checks rational windows, zero and nonzero events, and selected density calculations. |
| `python -B checks/resonance.py --check` | Compares finite subset-sum expansions and checks a 28-speed example. |
| `python -B checks/resonance.py --survey` | Compares two criteria on a fixed family of 600 speed sets. |
| `python -B checks/prefix.py --check` | Checks finite Fourier inequalities, count thresholds and candidate grid times. |
| `python -B checks/supplement.py` | Checks both rational margins, slow and fast windows, subset parity, the Sidon examples, and density bounds under completion. |

The scripts test local identities and selected finite examples. They do not verify the asymptotic arguments, the external sources, or every calculation in the early exploratory notes. The subset-sum routines can use exponential space on arbitrary input.

## Suggested independent review

> Choose one claim and restate its quantifiers. Trace the lemmas it actually needs. Verify the inequalities at their endpoints and the order in which constants are fixed. Report the first unsupported step by file, section and equation. Give a concrete obstruction or corrected argument where possible. Separate numerical evidence, external dependencies, and deductions that have been proved. If the argument survives, explain exactly which cases remain outside it.
