"""Appendix F - Resolution (Theorem 5): the data resolution and the stage depth are fixed by the assertion,
and per-stage transport is bounded by the substrate speed sqrt(2s) (rendered correspondence P1 Thms 47.2, 61.3(ii); s^2 + s = 1, Thm 25.1),
checked exactly with the Fibonacci brackets of Thm 25.3 (integer arithmetic, no float)."""
import math, sys
from fractions import Fraction as F
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))   # sibling modules resolve from any directory
import rl_core
from common import assert_data, report

MAP = [('F.1', 'Sec 5', 'Theorem 5(i)', 'the first meeting is resolved only above a resolution fixed by the data'),
       ('F.2', 'Sec 5', 'Theorem 5(i)', 'predicted threshold Q* separates unresolved from resolved'),
       ('F.3', 'Sec 5', 'Theorem 5(ii); P1 Def 15.2', 'every meeting on an integer stage; stage depth finite'),
       ('F.4', 'Sec 5', 'Theorem 5(iii); P1 Thms 25.1-25.3', 'per-stage transport within sqrt(2s), exactly'),
       ('F.5', 'App H', 'mutation', 'a stage coarser than the bound is caught')]

def brackets(order=60):
    """Thm 25.3: c_k : c_k+1 misses s^2 + s = 1 by exactly one count, alternating. The defect's sign places each
    ratio below or above s (f(r) = r^2 + r - 1 is increasing for r > 0). Returns the tightest lower and upper."""
    c = [1, 1]
    while len(c) < order + 2: c.append(c[-1] + c[-2])
    lo = hi = None
    for k in range(order):
        d = c[k]**2 + c[k]*c[k+1] - c[k+1]**2
        r = F(c[k], c[k+1])
        if d < 0: lo = r
        else: hi = r
    return lo, hi

def within(disp, lo):            # disp^2 <= 2 s_lo implies disp <= sqrt(2s)
    return disp*disp <= 2*lo

def exceeds(disp, hi):           # disp^2 > 2 s_hi implies disp > sqrt(2s)
    return disp*disp > 2*hi

def main():
    out = []; chk = lambda n, o, d='': out.append((n, bool(o), d))
    M = 1024; a = 2*math.pi/M; tm = (a/2)/math.sin(a/2)
    Qstar = tm/(2*math.sin(a/2)*(tm - 1))
    res = {}
    for Q in (10**6, 10**9, 10**12):
        _, P, U = assert_data('sin', M, Q)
        ev, _ = rl_core.arrive(P, U, Q, F(10**12))
        mem = sorted(m for _, ms in ev[0]['parts'] for m in ms); t0 = float(ev[0]['k'])*a/2
        res[Q] = (mem == [M//2 - 1, M//2] and t0 > 1, mem, t0)
    chk('F.1 M=1024: resolution 1e6 does not resolve the first meeting',
        not res[10**6][0], f'{len(res[10**6][1])} parcels meet first, t = {res[10**6][2]:.9f}')
    chk('F.1 M=1024: resolutions 1e9 and 1e12 resolve it (the straddling pair, t > 1)',
        res[10**9][0] and res[10**12][0], f't = {res[10**9][2]:.12f}, {res[10**12][2]:.12f}; t_m = {tm:.12f}')
    chk('F.2 predicted threshold Q* = t_m / (2 sin(a/2) (t_m - 1)) separates the two', 10**6 < Qstar < 10**9, f'Q* = {Qstar:.3e}')
    lo, hi = brackets()
    chk('F.4 Fibonacci brackets enclose s: s_lo^2 + s_lo < 1 < s_hi^2 + s_hi (exact)', lo*lo + lo < 1 < hi*hi + hi,
        f's_lo = {lo.numerator}/{lo.denominator}, s_hi = {hi.numerator}/{hi.denominator}')
    for kind in ('sin', 'asym'):
        Q = 10**12; _, P, U = assert_data(kind, 64, Q)
        ev, _ = rl_core.arrive(P, U, Q, F(10**12))
        L = 1
        for e in ev: L = L*e['k'].denominator//math.gcd(L, e['k'].denominator)
        chk(f'F.3 {kind}: every meeting falls on an integer stage at stage unit 1/L; L finite',
            all((e['k']*L).denominator == 1 for e in ev), f'{len(ev)} meetings, L has {len(str(L))} digits')
        umax = max(abs(u) for u in U)
        for name, dk in (('stage of the data (1/L)', F(1, L)), ('rendering stage (1)', F(1))):
            disp = F(umax, Q)*dk/2                                              # adjacency steps per stage
            chk(f'F.4 {kind}: per-stage transport within sqrt(2s) at the {name}', within(disp, lo))
        coarse = F(3*Q, umax)                                                   # 1.5 adjacency steps per stage
        chk(f'F.5 {kind}: fault caught: a stage coarser than the bound exceeds sqrt(2s)', exceeds(F(umax, Q)*coarse/2, hi))
    ok = report('F', MAP, out); sys.exit(0 if ok else 1)

if __name__ == '__main__':
    main()
