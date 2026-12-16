"""Appendix B - The forced relational weights and the solved state of each meeting.

B.1 Encoding (TB Thm 6.8) on the asserted parcels at every meeting stage, exact:
    X_ij = (x_i - x_j)(x_i - x_c), x_c the harmonic projection (mean, YM Sec 26.23);
    unique split X = D + S, D symmetric, S antisymmetric (YM Prop 9.1);
    D_ij = 1/2 (x_i - x_j)^2, centre cancels (TB Lemma 7.1); S_ij = 1/2 (x_i - x_j)(x_i + x_j - 2 x_c) (TB Lemma 9.1);
    invariant under a uniform shift (P1 Thm 16.1).
B.2 No coincidence: before a meeting every adjacent positional Diamond is positive (Theorem 1; P1 Thm 26.3(i));
    at the meeting stage the meeting contents' positional Diamond is exactly zero.
B.3 Operator from radius-one weights (P1 Thm 16.2, Thm 24.4; YM Thm 26.1): symmetric, energy identity, kernel the
    uniform mode (P1 Thm 39.1), rows sum to zero (the uniform mode is the kernel, P1 Thms 24.4, 39.1) - for the weights from D and for uniform weights.
    The arrival law uses the asserted counts only (P1 Cor 14.2, Def 21.1), so it does not depend on the weight values.
B.4 The Shadow does no work: v^T S v = 0 exactly (TB Thm 10.3).
B.5 Solved state of each meeting (PvNP Def 4.1, Lemma 4.1): A(P',N') = t(P'), A(N',P') = t(N');
    D - |S| = matched units, 2|S| = residual, S = 0 iff exhaustion; parts recounted from the asserted units
    (P1 Lemma 19.1).
B.6 Primitive lysis at unit level (P1 Def 13.1, Thm 18.5): eldest unpaired unit paired with a reversal; pairings =
    matched, unpaired = |residual|, nothing removed; independent of order (Lemma 19.1).
Primitive tier exact (Fractions). Standard library only. Exits non-zero on any failure."""
import math, random, sys
from fractions import Fraction as F
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))   # sibling modules resolve from any directory
import rl_core

def data(kind, M, Q):
    a = 2*math.pi/M
    f = (lambda x: math.sin(x)) if kind == 'sin' else (lambda x: math.sin(x) + 0.5*math.sin(x/2))
    return a, [2*i + 1 for i in range(M)], [round(Q*f((2*i + 1)*a/2)) for i in range(M)]

def encode(x):
    n = len(x); xc = sum(x, F(0))/n
    X = [[(x[i] - x[j])*(x[i] - xc) for j in range(n)] for i in range(n)]
    D = [[(X[i][j] + X[j][i])/2 for j in range(n)] for i in range(n)]
    S = [[(X[i][j] - X[j][i])/2 for j in range(n)] for i in range(n)]
    return X, D, S, xc

def laplacian(w):
    n = len(w)
    return [[(sum(w[i][m] for m in range(n) if m != i) if i == j else -w[i][j]) for j in range(n)] for i in range(n)]

def free_positions(P, U, Q, k):
    return [F(P[i]) + F(U[i], Q)*k for i in range(len(P))]

def main():
    out = []; chk = lambda nme, ok, d='': out.append((nme, bool(ok), d))
    rng = random.Random(3)
    for kind in ('sin', 'asym'):
        M, Q = 64, 10**12
        a, P, U = data(kind, M, Q)
        ev, ents = rl_core.arrive(P, U, Q, F(10**9))
        chk(f'{kind}: workload nonempty ({len(ev)} meetings)', len(ev) > 0)
        # stages: just before the first meeting, at each of the first meetings
        k0 = ev[0]['k']
        x = free_positions(P, U, Q, k0*F(999, 1000))
        X, D, S, xc = encode(x)
        n = len(x)
        chk(f'{kind}: B.1 X = D + S with D symmetric, S antisymmetric (exact)',
            all(X[i][j] == D[i][j] + S[i][j] and D[i][j] == D[j][i] and S[i][j] == -S[j][i] for i in range(n) for j in range(n)))
        chk(f'{kind}: B.1 D_ij = 1/2 (x_i - x_j)^2, centre cancels (TB Lemma 7.1)',
            all(D[i][j] == (x[i] - x[j])**2/2 for i in range(n) for j in range(n)))
        chk(f'{kind}: B.1 S_ij = 1/2 (x_i - x_j)(x_i + x_j - 2x_c) (TB Lemma 9.1)',
            all(S[i][j] == (x[i] - x[j])*(x[i] + x[j] - 2*xc)/2 for i in range(n) for j in range(n)))
        c = F(rng.randint(1, 10**6), rng.randint(1, 10**6))
        _, D2, S2, _ = encode([xi + c for xi in x])
        chk(f'{kind}: B.1 D and S invariant under a uniform shift', D2 == D and S2 == S)
        chk(f'{kind}: B.2 before the first meeting every adjacent positional Diamond is positive',
            all(D[i][i+1] > 0 for i in range(n - 1)))
        # at each meeting stage, the meeting contents' positional Diamond is exactly zero
        okz = True
        for e in ev:
            xk = rl_core.positions(rl_core.arrive(P, U, Q, e['k'])[1], e['k'], M)
            first = [p[1][0] for p in e['parts']]; last = [p[1][-1] for p in e['parts']]
            for p_, q_ in zip(last[:-1], first[1:]):
                okz &= (xk[p_] - xk[q_]) == 0
        chk(f'{kind}: B.2 at every meeting stage the meeting contents coincide in address: positional D = 0', okz)
        # B.3 operator on radius-one weights
        for wname in ('from D', 'uniform'):
            w = [[F(0)]*n for _ in range(n)]
            for i in range(n - 1):
                w[i][i+1] = w[i+1][i] = (D[i][i+1] if wname == 'from D' else F(1))
            L = laplacian(w)
            sym = all(L[i][j] == L[j][i] for i in range(n) for j in range(n))
            rows = all(sum(L[i]) == 0 for i in range(n))
            u = [F(rng.randint(-50, 50)) for _ in range(n)]
            Lu = [sum(L[i][j]*u[j] for j in range(n)) for i in range(n)]
            energy = sum(u[i]*Lu[i] for i in range(n)) == sum(w[i][i+1]*(u[i] - u[i+1])**2 for i in range(n - 1))
            # kernel: L u = 0 forces u uniform on a connected chain (forward substitution, exact)
            kern = all(w[i][i+1] > 0 for i in range(n - 1))
            chk(f'{kind}: B.3 operator ({wname}): symmetric, rows sum to zero, energy identity, connected (kernel = uniform)',
                sym and rows and energy and kern)
        # B.4 Shadow does no work
        v = [F(U[i], Q) for i in range(n)]
        chk(f'{kind}: B.4 the Shadow does no work: v^T S v = 0 exactly (TB Thm 10.3)',
            sum(v[i]*S[i][j]*v[j] for i in range(n) for j in range(n)) == 0)
        # B.5 solved state of every meeting
        ok_count = ok_id = ok_zero = True
        for e in ev:
            for R_e, mem in e['parts']:
                ok_count &= (R_e == sum(U[m] for m in mem))                     # Lemma 19.1 recount
            tP = sum(sum(U[m] for m in mem) for R_e, mem in e['parts'] if R_e > 0)
            tN = -sum(sum(U[m] for m in mem) for R_e, mem in e['parts'] if R_e < 0)
            Dm, Sm = F(tP + tN, 2), F(tP - tN, 2)                               # PvNP Def 4.1, two aggregates
            ok_id &= (Dm - abs(Sm) == e['matched']) and (2*abs(Sm) == abs(e['R']))
            ok_zero &= ((Sm == 0) == (e['R'] == 0))
        chk(f'{kind}: B.5 every part recounted from the asserted units (Lemma 19.1)', ok_count, f'{len(ev)} meetings')
        chk(f'{kind}: B.5 D - |S| = matched units and 2|S| = residual at every meeting (PvNP Lemma 4.1)', ok_id)
        chk(f'{kind}: B.5 S = 0 exactly where the meeting exhausts (YM Prop 10.4)', ok_zero,
            f'{sum(e["R"] == 0 for e in ev)} exhaust, {sum(e["R"] != 0 for e in ev)} carry a residual')
    # B.6 primitive lysis at unit level (resolution small enough to hold every unit)
    for kind in ('sin', 'asym'):
        a, P, U = data(kind, 64, 10**3)
        ev, _ = rl_core.arrive(P, U, 10**3, F(10**9))
        ok = ok_order = True
        for e in ev:
            units = []
            for R_e, mem in e['parts']:
                if R_e == 0: continue
                sgn = 1 if R_e > 0 else -1
                units += [(sgn, len(units) + r) for r in range(abs(R_e))]         # eldest first
            def lysis(us):
                pos = [u for u in us if u[0] > 0]; neg = [u for u in us if u[0] < 0]
                pairs = 0
                while pos and neg:
                    pos.pop(0); neg.pop(0); pairs += 1                               # eldest with a reversal
                return pairs, len(pos) + len(neg), 2*pairs + len(pos) + len(neg)
            p, unp, total = lysis(units)
            ok &= (p == e['matched'] and unp == abs(e['R']) and total == len(units))
            us = units[:]; rng.shuffle(us); p2, unp2, _ = lysis(us)
            ok_order &= (p2 == p and unp2 == unp)
        chk(f'{kind}: B.6 unit-level lysis: pairings = matched, unpaired = |residual|, nothing removed', ok, f'{len(ev)} meetings')
        chk(f'{kind}: B.6 unit-level lysis independent of the order of the units', ok_order)
    # faults
    a, P, U = data('asym', 64, 10**12); ev, _ = rl_core.arrive(P, U, 10**12, F(10**9))
    e = next(e for e in ev if e['R'] != 0)
    tP = sum(R for R, _ in e['parts'] if R > 0); tN = -sum(R for R, _ in e['parts'] if R < 0)
    Dbad, Sbad_ = F(tP + tP, 2), F(tP - tP, 2)            # fault: one side's count read for both orientations
    chk('fault caught: reading one orientation for both sides breaks Lemma 4.1',
        Dbad - abs(Sbad_) != e['matched'] or 2*abs(Sbad_) != abs(e['R']))
    x = [F(i) for i in range(5)]; X, D, S, xc = encode(x)
    Sbad = [[(x[i] - x[j])*(x[i] + x[j])/2 for j in range(5)] for i in range(5)]               # centre dropped
    c = F(7); xs = [xi + c for xi in x]
    Sbad2 = [[(xs[i] - xs[j])*(xs[i] + xs[j])/2 for j in range(5)] for i in range(5)]
    chk('fault caught: dropping the centre x_c breaks shift invariance of S', Sbad != Sbad2)
    for nme, ok, d in out: print(('[PASS] ' if ok else '[FAIL] ') + nme + (f'  ({d})' if d else ''))
    n_ok = sum(o for _, o, _ in out); print(f'{n_ok}/{len(out)} checks pass')
    sys.exit(0 if n_ok == len(out) else 1)

if __name__ == '__main__':
    main()
