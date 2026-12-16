"""Appendix A.2 - The accuracy gap: the finite problem against the continuum and its computation.

The problem is the finite assertion: M parcels, position counts P_i = 2i+1 (units a/2), signed unit counts U_i
(u0 = sin x + sin(x/2)/2 asserted at resolution Q), stage k. Its answer (the ground truth) is fixed by two
independent exact routes that share no code: rl_core.arrive (the arrival) and the order projection of Appendix E
(pool adjacent violators); both must agree exactly, and the ledger must close against the asserted counts.
Against that ground truth three resolutions are measured, all in the rendering tier (x = P a/2, t = k a/2):
  the continuum idealization - the exact entropy solution of the PDE on the real function u0 (characteristics
    before the fold; Lax-Oleinik feet solved by Newton to machine precision after it);
  the continuum computed - Godunov, Lax-Friedrichs, MUSCL (methods.py, which imports no RL module);
  RL - the arrival itself.
Axes: stage (time), positional count M (space: the assertion carries extent and spacing as one count, so in the
assertion they are a single axis), and value resolution Q. Standard library only. Exits non-zero on any failure."""
import bisect, math, sys
from fractions import Fraction as F
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))   # sibling modules resolve from any directory
import methods, rl_core
from common import assert_data, lax_oleinik
from E_moving import projection

u0 = lambda x: math.sin(x) + 0.5*math.sin(x/2)
du0 = lambda x: math.cos(x) + 0.25*math.cos(x/2)
U0 = lambda x: 2 - math.cos(x) - math.cos(x/2)

def stage(t, a):
    return F(t*2/a).limit_denominator(10**12)

def truth(P, U, Q, k):
    """The finite answer by two independent exact routes; returns positions, entities, events, verdicts."""
    ev, ents = rl_core.arrive(P, U, Q, k)
    pos = rl_core.positions(ents, k, len(P))
    same = pos == projection(P, U, Q, k)
    ledger = sum(e['paired'] for e in ents) + sum(abs(e['R']) for e in ents) == sum(abs(u) for u in U)
    cons = sum(e['R'] for e in ents) == sum(U) and sum(e['v']*len(e['mem']) for e in ents) == F(sum(U), Q)
    return pos, ents, ev, same and ledger and cons

def newton_feet(t, A, B):
    for _ in range(100):
        g1 = (A + t*u0(A)) - (B + t*u0(B))
        g2 = (U0(A) + t*u0(A)**2/2) - (U0(B) + t*u0(B)**2/2)
        pa, pb = 1 + t*du0(A), 1 + t*du0(B)
        J = [[pa, -pb], [u0(A)*pa, -u0(B)*pb]]
        det = J[0][0]*J[1][1] - J[0][1]*J[1][0]
        dA = (g1*J[1][1] - g2*J[0][1])/det; dB = (J[0][0]*g2 - J[1][0]*g1)/det
        A, B = A - dA, B - dB
        if abs(dA) + abs(dB) < 1e-16: break
    res = abs((A + t*u0(A)) - (B + t*u0(B))) + abs((U0(A) + t*u0(A)**2/2) - (U0(B) + t*u0(B)**2/2))
    return A, B, res

def fold():
    """The continuum's gradient catastrophe: t* = 1/max(-u0') and its foot."""
    lo, hi = 3.0, 3.5
    for _ in range(200):
        mid = (lo + hi)/2
        if (math.sin(mid) + math.sin(mid/2)/8) > 0: lo = mid      # -u0' still rising
        else: hi = mid
    x = (lo + hi)/2
    return -1/du0(x), x

def continuum(t):
    """Exact entropy solution after the fold: shock address and feet (A, B)."""
    _, fa, fb = lax_oleinik('asym', t)
    A, B, res = newton_feet(t, fa, fb)
    return A + t*u0(A), A, B, res

def continuum_window(t, x0):
    """Just after the fold: feet from the fold points (cubic normal form), then Newton."""
    g = lambda x: 1 + t*du0(x)
    def root(lo, hi):
        s = g(lo)
        for _ in range(200):
            mid = (lo + hi)/2
            if (g(mid) > 0) == (s > 0): lo = mid
            else: hi = mid
        return (lo + hi)/2
    fm, fp = root(x0 - 0.5, x0), root(x0, x0 + 0.5)
    c, h = (fm + fp)/2, (fp - fm)/2
    A, B, res = newton_feet(t, c - math.sqrt(3)*h, c + math.sqrt(3)*h)
    return A, B, res

def interp(xs, u, x):
    j = bisect.bisect_right(xs, x) - 1
    if j < 0: return u[0]
    if j >= len(xs) - 1: return u[-1]
    return u[j] + (u[j+1] - u[j])*(x - xs[j])/(xs[j+1] - xs[j])

SCHEMES = (('Godunov', methods.godunov), ('Lax-Friedrichs', methods.lax_friedrichs), ('MUSCL', methods.muscl))

def main():
    out = []; chk = lambda n, o, d='': out.append((n, bool(o), d))
    Q = 10**12
    a, P, U = assert_data('asym', 64, Q)
    chk('A2.0 workload: the asserted contents are nonempty, carry both orientations, and are asymmetric',
        len(P) > 0 and any(u > 0 for u in U) and any(u < 0 for u in U) and any(U[len(U)-1-i] != -U[i] for i in range(len(U))))
    tstar, xfold = fold()

    # ---------- close in: before the first meeting ----------
    print('Table A3 - close in (t = 0.5, before any meeting): every resolution against the finite answer')
    print(f'  {"M":>5s} {"meetings":>8s} {"continuum max dev":>18s} {"Godunov":>10s} {"Lax-Fr.":>10s} {"MUSCL":>10s} {"RL":>6s}')
    for M in (256, 1024):
        a, P, U = assert_data('asym', M, Q); xs = [(2*i + 1)*a/2 for i in range(M)]; t = 0.5; k = stage(t, a)
        pos, ents, ev, ok = truth(P, U, Q, k)
        chk(f'A2.1 M={M}, t={t}: ground truth by two independent exact routes; ledger closes', ok)
        xr = [float(p)*a/2 for p in pos]
        cdev = max(max(abs((xs[i] + t*u0(xs[i])) - xr[i]), abs(u0(xs[i]) - U[i]/Q)) for i in range(M))
        sdev = []
        for name, fn in SCHEMES:
            u, _, _ = fn([v/Q for v in U], a, t)
            sdev.append(max(abs(interp(xs, u, xr[i]) - U[i]/Q) for i in range(M)))
        print(f'  {M:5d} {len(ev):8d} {cdev:18.1e} ' + ' '.join(f'{d:10.1e}' for d in sdev) + f' {"exact":>6s}')
        chk(f'A2.2 M={M}, t={t}: anchored - the continuum equals the finite answer at every parcel (rendering precision)',
            len(ev) == 0 and cdev < 1e-9, f'max {cdev:.1e}')
        chk(f'A2.2 M={M}, t={t}: every computed continuum already departs from the finite answer', all(d > 1e-6 for d in sdev),
            ', '.join(f'{n} {d:.1e}' for (n, _), d in zip(SCHEMES, sdev)))

    # ---------- the fold: where the continuum uses the limit ----------
    print(f'Table A4 - the fold. Continuum gradient catastrophe t* = {tstar:.12f} (foot {xfold:.6f}); finite first meeting t_m')
    print(f'  {"M":>5s} {"t_m":>16s} {"window t_m - t*":>16s} {"continuum jump in window":>25s} {"finite meetings":>16s}')
    for M in (64, 256, 1024, 4096):
        a, P, U = assert_data('asym', M, Q)
        km = min(F(P[i+1] - P[i])/F(U[i] - U[i+1], Q) for i in range(M - 1) if U[i] > U[i+1])
        tm = float(km)*a/2
        ev_star = rl_core.arrive(P, U, Q, stage(tstar, a))[0]
        jump = ''
        if M <= 256:
            tw = (tstar + tm)/2; A, B, res = continuum_window(tw, xfold); ev_w = rl_core.arrive(P, U, Q, stage(tw, a))[0]
            jump = f'{u0(A) - u0(B):.3e} (t={tw:.9f})'
            chk(f'A2.3 M={M}: inside the window the continuum holds a shock of finite jump; the finite problem holds none',
                res < 1e-12 and u0(A) - u0(B) > 1e-2 and len(ev_w) == 0, f'jump {u0(A) - u0(B):.3e}, finite meetings {len(ev_w)}')
        print(f'  {M:5d} {tm:16.12f} {tm - tstar:16.3e} {jump:>25s} {len(ev_star):16d}')
        chk(f'A2.3 M={M}: the finite problem has no meeting at the continuum catastrophe t*; first meeting strictly later',
            tm > tstar and len(ev_star) == 0, f't_m - t* = {tm - tstar:.3e}')

    # ---------- further out in time, across the positional count ----------
    print('Table A5 - further out in time (stage) and across the positional count M: deviation of the shock address')
    print('  from the finite answer; continuum = exact entropy solution of the idealization; disagreement = parcels the')
    print('  continuum places in the shock that the finite answer leaves free, or the reverse')
    print(f'  {"M":>5s} {"t":>4s} {"finite shock":>14s} {"members":>7s} {"continuum":>10s} {"disagree":>8s} '
          f'{"Godunov":>10s} {"Lax-Fr.":>10s} {"MUSCL":>10s} {"RL":>6s} | max value dev at free parcels (God / LF / MUSCL)')
    TS = (1.5, 3.0, 4.5, 6.0, 7.5)
    rows = {}
    for M in (64, 256, 1024, 4096):
        a, P, U = assert_data('asym', M, Q); xs = [(2*i + 1)*a/2 for i in range(M)]
        for t in TS:
            k = stage(t, a); pos, ents, ev, ok = truth(P, U, Q, k)
            chk(f'A2.1 M={M}, t={t}: ground truth by two independent exact routes; ledger closes', ok, f'{len(ev)} meetings')
            agg = max(ents, key=lambda e: len(e['mem'])); xf = float(agg['x0'] + agg['v']*k)*a/2
            xc, A, B, res = continuum(t)
            cab = {i for i in range(M) if A < xs[i] < B}; dis = len(cab ^ set(agg['mem']))
            free = [i for i in range(M) if i not in cab and i not in agg['mem']]
            cfree = max((abs((xs[i] + t*u0(xs[i])) - float(pos[i])*a/2) for i in free), default=0.0)
            sd, vd = [], []
            if M in (256, 1024):
                xr = [float(p)*a/2 for p in pos]; frees = [i for i in range(M) if i not in agg['mem']]
                for name, fn in SCHEMES:
                    u, _, _ = fn([v/Q for v in U], a, t); xsh, _ = methods.shock_from_field(xs, u)
                    sd.append(xsh - xf); vd.append(max(abs(interp(xs, u, xr[i]) - U[i]/Q) for i in frees))
            rows[(M, t)] = (xc - xf, sd, a, dis)
            scol = ' '.join(f'{d:+10.2e}' for d in sd) if sd else f'{"":>10s} {"":>10s} {"":>10s}'
            vcol = ' / '.join(f'{d:.1e}' for d in vd) if vd else ''
            print(f'  {M:5d} {t:4.1f} {xf:14.9f} {len(agg["mem"]):7d} {xc - xf:+10.2e} {dis:8d} {scol} {"exact":>6s} | {vcol}')
            chk(f'A2.4 M={M}, t={t}: anchored away from the shock - the continuum equals the finite answer at every free parcel',
                res < 1e-12 and cfree < 1e-9, f'{len(free)} free, max {cfree:.1e}')
    # verdicts on the time axis
    for M in (256, 1024):
        sd = [rows[(M, t)][1] for t in TS]
        chk(f'A2.5 M={M}: every computed continuum departs from the finite shock at every stage after the first meeting',
            all(abs(d) > 1e-5 for s in sd for d in s))
        for j, (name, _) in enumerate(SCHEMES[:2]):
            first, last = abs(sd[0][j]), abs(sd[-1][j])
            chk(f'A2.5 M={M}: {name} (first order) departure grows further out in time (t=7.5 vs t=1.5, at least 3x)',
                last >= 3*first, f'{first:.2e} -> {last:.2e}')
    chk('A2.5 the continuum idealization departs from the finite shock at every row (it is never the finite answer)',
        all(abs(rows[r][0]) > 1e-10 for r in rows))
    worst = {M: max(abs(rows[(M, t)][0]) for t in TS) for M in (64, 256, 1024, 4096)}
    chk('A2.6 across the positional count: the idealization departure is largest at the coarsest count and shrinks as M grows',
        worst[64] > worst[256] > worst[1024] > worst[4096], ', '.join(f'M={M}: {v:.1e}' for M, v in worst.items()))
    chk('A2.6 the idealization departure stays within 0.2 a^2 at every row (set by the count, not by the stage)',
        all(abs(rows[r][0]) <= 0.2*rows[r][2]**2 for r in rows))
    gw = {M: max(abs(rows[(M, t)][1][0]) for t in TS) for M in (256, 1024)}
    chk('A2.6 across the positional count: the computed continuum (Godunov) departure shrinks as M grows', gw[256] > gw[1024],
        ', '.join(f'M={M}: {v:.1e}' for M, v in gw.items()))

    # ---------- further out in value resolution ----------
    print('Table A6 - value resolution Q (M = 1024): the finite answer moves with the asserted resolution; the')
    print('  continuum cannot carry Q and stays where it is')
    print(f'  {"t":>4s} {"Q":>7s} {"finite shock":>14s} {"members":>7s} {"continuum":>10s} {"Godunov":>10s} {"RL":>6s}')
    M = 1024; a, P0, _ = assert_data('asym', M, Q); xs = [(2*i + 1)*a/2 for i in range(M)]
    for t in (1.5, 3.0, 6.0):
        xc = continuum(t)[0]; g = {}
        for q in (10, 10**2, 10**3, 10**4, 10**6, 10**12):
            _, P, U = assert_data('asym', M, q); k = stage(t, a); pos, ents, ev, ok = truth(P, U, q, k)
            chk(f'A2.1 M={M}, t={t}, Q={q:.0e}: ground truth by two independent exact routes; ledger closes', ok)
            agg = max(ents, key=lambda e: len(e['mem'])); xf = float(agg['x0'] + agg['v']*k)*a/2
            u, _, _ = methods.godunov([v/q for v in U], a, t); xg, _ = methods.shock_from_field(xs, u)
            g[q] = xc - xf
            print(f'  {t:4.1f} {q:7.0e} {xf:14.9f} {len(agg["mem"]):7d} {xc - xf:+10.2e} {xg - xf:+10.2e} {"exact":>6s}')
        chk(f'A2.7 t={t}: the idealization departure at the coarsest resolution (Q=10) is at least 10x that at Q=1e12',
            abs(g[10]) >= 10*abs(g[10**12]), f'{abs(g[10]):.2e} vs {abs(g[10**12]):.2e}')

    # ---------- faults: the ground truth cannot be faked ----------
    a, P, U = assert_data('asym', 256, Q); k = stage(3.0, a)
    from common import mutant_core
    mut = mutant_core([('v = Fraction(R, Q * len(mem))', 'v = Fraction(R, Q * 2)')])
    e2 = mut.arrive(P, U, Q, k)[1]
    chk('A2.8 fault caught: an arrival with a wrong aggregate law disagrees with the independent route',
        mut.positions(e2, k, len(P)) != projection(P, U, Q, k))
    blocks = []                                   # the same projection carried in floats
    for p, u in zip(P, U):
        blocks.append([p + (u/Q)*float(k), 1])
        while len(blocks) > 1 and blocks[-2][0]*blocks[-1][1] > blocks[-1][0]*blocks[-2][1]:
            s_, c_ = blocks.pop(); blocks[-1][0] += s_; blocks[-1][1] += c_
    fl = [F(s_/c_) for s_, c_ in blocks for _ in range(c_)]
    chk('A2.8 fault caught: the same route carried in floats is not the exact finite answer',
        fl != rl_core.positions(rl_core.arrive(P, U, Q, k)[1], k, len(P)))
    xc = continuum(3.0)[0]; pos = rl_core.positions(rl_core.arrive(P, U, Q, k)[1], k, len(P))
    chk('A2.8 fault caught: the continuum shock reported as the finite answer fails exactness',
        F(xc*2/a) not in set(pos))

    for nme, ok, d in out: print(('[PASS] ' if ok else '[FAIL] ') + nme + (f'  ({d})' if d else ''))
    n = sum(o for _, o, _ in out); print(f'{n}/{len(out)} checks pass')
    sys.exit(0 if n == len(out) else 1)

if __name__ == '__main__':
    main()
