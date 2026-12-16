"""Appendix K - The method under the classical tests.

The questions a reader trained on the continuum asks of any method for Burgers' equation, each put to the boundary
calculation with an exact reference. Counts and ratios only: no float decides a verdict in this protocol.
Units: positions in position counts (parcel i at 2i+1, cell edges at even counts, spacing 2), stage k a ratio,
displacement per stage U/Q.

 K.0 The example worked by hand in the method section: five parcels, U = (6, 2, 0, -4, 2) at Q = 2, read at stage 2.
 K.1 Riemann problem, shock (uL > uR). Classical reference: one shock from the jump at speed (uL+uR)/2.
 K.2 Riemann problem, rarefaction (uL < uR). Classical reference: the fan u = (x - x0)/t. No meeting may occur
     (no expansion shock), no content stands in the gap, and the straight line between the two bounding contents
     stays within D/(2 + kD) of the fan, D = (UR - UL)/Q, a bound attained at the fan's two edges.
 K.3 Two shocks that merge (states 2, 1, 0). Classical reference: speeds 3/2 and 1/2, then 1 after the merge.
 K.4 A shock overtaken by a rarefaction (pulse 0, 1, 0 of width L). Classical reference: xb + t/2 while t <= 2L,
     then xa + sqrt(2 L t). The square root is compared by exact squares.
 K.5 Lemma 5.3(i)-(ii), directly on every aggregate, and the Rankine-Hugoniot bound that follows from it.
     For every aggregate with a neighbour on each side, its displacement per stage differs from
     the mean of its two outermost members' asserted displacements by less than max(g_first, g_last)/(2k), where g is
     the free-address spacing at that edge. Derivation (Lemma 5.3): the first member's free address is at or above
     the aggregate's address and the neighbour before it is below; likewise at the far edge. The signed-count ledger
     is exact.
 K.6 The forced calculation against the postulated model. On adversarial integer instances the RL arrival
     (rl_core.arrive), the RL reading (Appendix G, rl_read) and the classical sticky-particle model (methods.py,
     which imports no RL module, run on exact rationals) return identical addresses, displacements and aggregates.
 K.7 Injected faults: each must be caught.
Standard library only. Exits non-zero on any failure."""
import sys
from fractions import Fraction as F
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))   # sibling modules resolve from any directory
import methods, rl_core
from G_solvers import rl_read
from common import assert_data, mutant_core, report

MAP = [('K.0', 'Method', 'worked example', 'the example worked by hand in the method section, by all three routes'),
       ('K.1', 'Sec 6', 'Prop 6.3(i)', 'Riemann shock: displacement, address and membership equal the classical shock exactly'),
       ('K.2', 'Sec 6', 'Prop 6.3(ii)', 'Riemann rarefaction: no meeting, empty gap, bounding line within D/(2+kD) of the fan'),
       ('K.3', 'Sec 6', 'Prop 6.3(v)', 'two shocks merge at the classical stage and address, exactly'),
       ('K.4', 'Sec 6', 'Prop 6.3(v)', 'shock overtaken by a rarefaction: exact, then within 1/20 spacing of sqrt(2Lt)'),
       ('K.5', 'Sec 6', 'Prop 6.3(iii)', 'Rankine-Hugoniot within the derived bound; ledger exact'),
       ('K.6', 'Sec 6', 'Prop 6.3(iv)', 'arrival, reading and the classical sticky-particle model agree exactly'),
       ('K.7', 'App H', 'mutation', 'inertia dropped, orientation reversed, elastic rule, bound halved: each caught')]

# Workloads. (UL, UR, Q): states as signed unit counts at resolution Q.
SHOCKS = [(10, 0, 10), (30, 10, 10), (0, -20, 10), (20, -20, 10), (7, 2, 10), (-1, -6, 3), (10**12, -3*10**11, 10**12)]
FANS = [(0, 10, 10), (-10, 10, 10), (-3, 4, 10), (10, 30, 10), (-6, -1, 3), (-3*10**11, 10**12, 10**12)]
PLATEAUS = [(30, 10, 60), (30, 11, 60), (25, 7, 80), (40, 1, 50)]          # (left count, middle count, right count)
PULSES = [(20, 10, 400), (20, 11, 400), (15, 25, 900), (10, 1, 300)]        # (left count, pulse count, right count)
SMOOTH = [(kind, M, t) for kind in ('sin', 'asym') for M in (64, 256, 1024) for t in (1.5, 3.0, 6.0)]
N_RANDOM = 400
EDGE = [([5], 1, F(3)), ([4, 4, 4, 4], 1, F(9)), ([1, 2, 3, 4, 5], 1, F(7)), ([5, 4, 3, 2, 1], 1, F(7)),
        ([3, -3, 3, -3, 3, -3], 2, F(5, 2)), ([9, -9], 1, F(0)), ([10**30, 0, -10**30], 10**15, F(1, 10**14)),
        ([0, 0, 7, 0, 0, -7, 0, 0], 1, F(11, 3)), ([2, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0], 1, F(40))]

def lcg(seed):
    s = seed
    while True:
        s = (6364136223846793005*s + 1442695040888963407) % 2**64
        yield s >> 33

def cluster_of(ents, i):
    for e in ents:
        if i in e['mem']: return e

def addr(e, k): return e['x0'] + e['v']*k

def riemann_shock(core, UL, UR, Q, M=200):
    """Returns (comparisons, failures). Classical: shock at x0 + k s, s = (UL+UR)/(2Q), from x0 = 2m."""
    m = M//2; P = [2*i + 1 for i in range(M)]; U = [UL]*m + [UR]*(M - m)
    k1 = F(2*Q, UL - UR); s = F(UL + UR, 2*Q); x0 = F(2*m); n = bad = 0
    for j in range(0, 4*40 + 1):
        k = k1*F(j, 4); ev, ents = core.arrive(P, U, Q, k); xs = x0 + k*s; n += 1
        if k < k1:
            ok = not ev and P[m-1] + k*F(UL, Q) < xs < P[m] + k*F(UR, Q)
        else:
            e = cluster_of(ents, m - 1); members = 2*int((k/k1 + 1)//2)
            ok = (e['v'] == s and addr(e, k) == xs and len(e['mem']) == members and e['mem'] == list(range(m - members//2, m + members//2))
                  and all(len(o['mem']) == 1 and addr(o, k) == P[o['mem'][0]] + k*F(U[o['mem'][0]], Q) for o in ents if o is not e))
        bad += not ok
    return n, bad

def riemann_fan(core, UL, UR, Q, M=200, samples=64):
    """Returns (stages, failures, meetings, largest bound, bound decreasing)."""
    m = M//2; P = [2*i + 1 for i in range(M)]; U = [UL]*m + [UR]*(M - m)
    uL, uR = F(UL, Q), F(UR, Q); D = uR - uL; x0 = F(2*m); n = bad = meetings = 0; prevB = None; dec = True; top = 0
    for j in range(1, 301):
        k = F(j, 3); ev, ents = core.arrive(P, U, Q, k); n += 1; meetings += len(ev)
        ok = not ev and all(len(e['mem']) == 1 and addr(e, k) == P[e['mem'][0]] + k*F(U[e['mem'][0]], Q) for e in ents)
        xL, xR = P[m-1] + k*uL, P[m] + k*uR; B = D/(2 + k*D); top = max(top, B)
        ok &= not any(xL < addr(e, k) < xR for e in ents)                       # no content in the gap
        pts = [xL + (xR - xL)*F(i, samples) for i in range(samples + 1)] + [x0 + k*uL, x0 + k*uR]
        for x in pts:
            lin = uL + D*(x - xL)/(xR - xL)
            cls = uL if x <= x0 + k*uL else (uR if x >= x0 + k*uR else (x - x0)/k)
            ok &= abs(lin - cls) <= B
        ok &= abs(uL + D*(x0 + k*uL - xL)/(xR - xL) - uL) == B and abs(uL + D*(x0 + k*uR - xL)/(xR - xL) - uR) == B
        ok &= B < 1/k
        if prevB is not None: dec &= B < prevB
        prevB = B; bad += not ok
    return n, bad, meetings, top, dec

def plateaus(m1, mid, tail, Q=10):
    m2 = m1 + mid; M = m2 + tail; P = [2*i + 1 for i in range(M)]; U = [2*Q]*m1 + [Q]*mid + [0]*tail
    xA, xB = F(2*m1), F(2*m2); ts = xB - xA; xs = xA + F(3, 2)*ts; n = bad = 0; after = 0
    for j in range(0, 600):
        k = F(j, 3)
        if k > 2*m1 - 4 or k > tail: break
        ev, ents = rl_core.arrive(P, U, Q, k)
        if k < ts:
            for i, ref in ((m1 - 1, xA + F(3, 2)*k), (m2 - 1, xB + F(1, 2)*k)):
                if k >= 2: n += 1; bad += addr(cluster_of(ents, i), k) != ref
        else:
            e = cluster_of(ents, m1 - 1); n += 1; after += 1
            bad += not (addr(e, k) == xs + (k - ts) and e is cluster_of(ents, m2 - 1) and (k == ts or e['v'] == 1))
    return n, bad, after

def pulse(m0, m, tail, Q=10, tol=F(1, 10)):
    M = m0 + m + tail; P = [2*i + 1 for i in range(M)]; U = [0]*m0 + [Q]*m + [0]*tail
    xa, xb = F(2*m0), F(2*(m0 + m)); L = xb - xa; n1 = n2 = bad = 0; worst = F(0)
    for j in range(6, 3000, 7):
        k = F(j, 3); ev, ents = rl_core.arrive(P, U, Q, k); e = cluster_of(ents, m0 + m - 1); x = addr(e, k)
        if max(e['mem']) >= M - 2: break
        if k <= 2*L:
            n1 += 1; bad += x != xb + k/2
        else:
            n2 += 1; y = x - xa                                   # |y - sqrt(2Lk)| <= tol, by squares
            bad += not (y > tol and (y - tol)**2 <= 2*L*k <= (y + tol)**2)
            lo, hi = F(0), tol                                    # the measured deviation, bracketed to 1e-6
            for _ in range(20):
                mid_ = (lo + hi)/2
                if (y - mid_)**2 <= 2*L*k <= (y + mid_)**2: hi = mid_
                else: lo = mid_
            worst = max(worst, hi)
    return n1, n2, bad, worst

def rankine_hugoniot(P, U, Q, k, ents, shrink=1):
    """Returns (aggregates tested, violations, largest deviation/bound as a ratio)."""
    M = len(P); n = bad = 0; top = F(0)
    for e in ents:
        i, j = e['mem'][0], e['mem'][-1]
        if len(e['mem']) < 2 or i == 0 or j == M - 1 or k == 0: continue
        g = max(2 + k*F(U[i] - U[i-1], Q), 2 + k*F(U[j+1] - U[j], Q)); bound = g/(2*k)/shrink
        dev = abs(e['v'] - F(U[i] + U[j], 2*Q)); n += 1; bad += not dev < bound; top = max(top, dev/(g/(2*k)))
    return n, bad, top

def runs(P, U, Q, k, ents):
    """Lemma 5.3(i)-(ii), directly. Returns (aggregates tested, failures): the address of an aggregate is the centre
    of its members' free addresses; every leading run has a centre at or above it; every trailing run at or below."""
    n = bad = 0
    for e in ents:
        if len(e['mem']) < 2: continue
        X = [P[i] + k*F(U[i], Q) for i in e['mem']]; x = addr(e, k); n += 1; tot = sum(X); ok = tot == x*len(X); s = F(0)
        for j in range(len(X) - 1):
            s += X[j]
            ok &= s >= x*(j + 1) and tot - s <= x*(len(X) - j - 1)
        bad += not ok
    return n, bad

def ledger(U, ents):
    return sum(e['R'] for e in ents) == sum(U) and sum(e['paired'] for e in ents) + sum(abs(e['R']) for e in ents) == sum(abs(u) for u in U)

def instances():
    g = lcg(20261215)
    for _ in range(N_RANDOM):
        M = 1 + next(g) % 24; Q = (1, 2, 3, 7, 10)[next(g) % 5]
        yield [next(g) % 19 - 9 for _ in range(M)], Q, F(next(g) % 61, 1 + next(g) % 7)
    for U, Q, k in EDGE: yield U, Q, k

def three_routes(U, Q, k, model=methods.sticky_particles):
    """True when the arrival, the reading and the classical model return the same configuration exactly."""
    M = len(U); P = [2*i + 1 for i in range(M)]
    ev, ents = rl_core.arrive(P, U, Q, k); a_pos = rl_core.positions(ents, k, M)
    a_v = [None]*M
    for e in ents:
        for i in e['mem']: a_v[i] = e['v']
    r_pos = rl_read(P, U, Q, k, [0, 0, 0])
    c_pos, c_v, c_cl, _, _ = model([F(p) for p in P], [F(u, Q) for u in U], k)
    same_clusters = sorted(map(tuple, c_cl)) == sorted(tuple(e['mem']) for e in ents)
    return a_pos == r_pos == c_pos and a_v == c_v and same_clusters, P, ents

def elastic(x, v, t):
    """A classical model with the sticking rule replaced: particles that touch exchange velocities. A fault."""
    N = len(x); x = list(x); v = list(v); now = F(0)
    while True:
        c = [((x[j+1] - x[j])/(v[j] - v[j+1]), j) for j in range(N - 1) if v[j] > v[j+1]]
        if not c: break
        dt, j = min(c)
        if now + dt > t: break
        x = [x[i] + v[i]*dt for i in range(N)]; now += dt; v[j], v[j+1] = v[j+1], v[j]
    x = [x[i] + v[i]*(t - now) for i in range(N)]
    return x, v, [[i] for i in range(N)], 0, 0

def main():
    out = []; chk = lambda n, o, d='': out.append((n, bool(o), d))
    chk('workload: every list of the protocol is non-empty', all([SHOCKS, FANS, PLATEAUS, PULSES, SMOOTH, N_RANDOM > 0, EDGE]),
        f'{len(SHOCKS)} shocks, {len(FANS)} fans, {len(PLATEAUS)} merges, {len(PULSES)} pulses, {len(SMOOTH)} smooth rows, {N_RANDOM} random and {len(EDGE)} edge instances')
    # K.0
    Uw, Qw, kw = [6, 2, 0, -4, 2], 2, F(2); okw, Pw, entsw = three_routes(Uw, Qw, kw)
    evw, _ = rl_core.arrive(Pw, Uw, Qw, kw); aggw = cluster_of(entsw, 0)
    chk('K.0 worked example: free addresses 7, 5, 5, 3, 11 read as addresses 5, 5, 5, 5, 11 by the arrival, the reading and the classical model',
        okw and [Pw[i] + kw*F(Uw[i], Qw) for i in range(5)] == [7, 5, 5, 3, 11] and rl_core.positions(entsw, kw, 5) == [5, 5, 5, 5, 11])
    chk('K.0 worked example: one aggregate of four with signed count 4 and displacement 1/2; meetings at stages 1, 1 and 4/3, passed over by the reading',
        aggw['mem'] == [0, 1, 2, 3] and aggw['R'] == 4 and aggw['v'] == F(1, 2) and sorted(e['k'] for e in evw) == [1, 1, F(4, 3)]
        and sum(e['paired'] for e in entsw) == 8)
    # K.1
    for UL, UR, Q in SHOCKS:
        n, bad = riemann_shock(rl_core, UL, UR, Q)
        chk(f'K.1 shock UL={UL} UR={UR} Q={Q}: displacement (UL+UR)/(2Q), address and membership exact at every stage', n > 0 and bad == 0, f'{n} stages, speed {F(UL + UR, 2*Q)}')
    # K.2
    for UL, UR, Q in FANS:
        n, bad, meetings, top, dec = riemann_fan(rl_core, UL, UR, Q)
        chk(f'K.2 fan UL={UL} UR={UR} Q={Q}: no meeting, empty gap, bounding line within D/(2+kD) of the fan (attained at its edges)',
            n > 0 and bad == 0 and meetings == 0, f'{n} stages, {meetings} meetings, largest bound {float(top):.4f}')
        chk(f'K.2 fan UL={UL} UR={UR} Q={Q}: the bound is below 1/k and decreases at every stage', dec)
    # K.3
    for m1, mid, tail in PLATEAUS:
        n, bad, after = plateaus(m1, mid, tail)
        chk(f'K.3 merge, middle count {mid}: both shocks, the merge stage and the merged shock exact', n > 0 and after > 0 and bad == 0, f'{n} comparisons, {after} after the merge')
    # K.4
    for m0, m, tail in PULSES:
        n1, n2, bad, worst = pulse(m0, m, tail)
        chk(f'K.4 pulse of {m} parcels: exact while t <= 2L; within 1/20 spacing of xa + sqrt(2Lt) after', n1 > 0 and n2 > 0 and bad == 0,
            f'{n1} stages exact, {n2} stages after, largest deviation {float(worst)/2:.4f} of a spacing')
    # K.5
    tot = viol = 0; top = F(0); led = True; run_n = run_bad = 0
    for kind, M, t in SMOOTH:
        a, P, U = assert_data(kind, M, 10**12); k = F(t*2/a).limit_denominator(10**9)
        ev, ents = rl_core.arrive(P, U, 10**12, k); n, bad, r = rankine_hugoniot(P, U, 10**12, k, ents)
        tot += n; viol += bad; top = max(top, r); led &= ledger(U, ents)
        nr, br = runs(P, U, 10**12, k, ents); run_n += nr; run_bad += br
    chk('K.5 smooth data: every aggregate within the derived Rankine-Hugoniot bound', tot > 0 and viol == 0, f'{tot} aggregates over {len(SMOOTH)} rows, largest deviation/bound {float(top):.3f}')
    chk('K.5 smooth data: the signed-count ledger is exact at every row', led)
    # K.6 with K.5 on the adversarial instances
    n_inst = agree = tot = viol = 0; top = F(0); led = True; halved = 0; multi = 0
    for U, Q, k in instances():
        ok, P, ents = three_routes(U, Q, k); n_inst += 1; agree += ok; led &= ledger(U, ents)
        n, bad, r = rankine_hugoniot(P, U, Q, k, ents); tot += n; viol += bad; top = max(top, r)
        halved += rankine_hugoniot(P, U, Q, k, ents, shrink=2)[1]; multi += any(len(e['mem']) > 2 for e in ents)
        nr, br = runs(P, U, Q, k, ents); run_n += nr; run_bad += br
    chk('K.6 arrival, reading and the classical sticky-particle model agree exactly on every instance', n_inst > 0 and agree == n_inst,
        f'{n_inst} instances, {multi} with an aggregate of three or more')
    chk('K.5 adversarial instances: every aggregate within the derived Rankine-Hugoniot bound', tot > 0 and viol == 0, f'{tot} aggregates, largest deviation/bound {float(top):.3f}')
    chk('K.5 adversarial instances: the signed-count ledger is exact on every instance', led)
    chk('K.5 Lemma 5.3(i)-(ii) directly: every aggregate stands at the centre of its members\' free addresses; every leading run at or above it, every trailing run at or below',
        run_n > 0 and run_bad == 0, f'{run_n} aggregates, smooth and adversarial')
    # K.7
    inert = mutant_core([('v = Fraction(R, Q * len(mem))', 'v = Fraction(R, Q)')])
    chk('K.7 fault caught: aggregate displaced R/Q (inertia per member dropped) fails K.1', riemann_shock(inert, *SHOCKS[0])[1] > 0)
    rev = mutant_core([("if e1['v'] > e2['v']:", "if e1['v'] < e2['v']:")])
    chk('K.7 fault caught: orientation reversed forms an expansion shock and fails K.2', riemann_fan(rev, *FANS[0])[2] > 0)
    chk('K.7 fault caught: the classical model with an elastic rule disagrees with the arrival',
        any(not three_routes(U, Q, k, model=elastic)[0] for U, Q, k in instances()))
    chk('K.7 fault caught: the Rankine-Hugoniot bound halved is violated (the bound is not slack by two)', halved > 0, f'{halved} violations')
    ok = report('K', MAP, out); sys.exit(0 if ok else 1)

if __name__ == '__main__':
    main()
