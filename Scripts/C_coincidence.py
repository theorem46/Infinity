"""Appendix C - No coincidence, and the first meeting (Theorem 1).
Primitive tier exact (Fractions); the rendering compares t_m with (a/2)/sin(a/2) and with the classical t* = 1."""
import math, sys
from fractions import Fraction as F
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))   # sibling modules resolve from any directory
import rl_core
from common import assert_data, report

MAP = [('C.1', 'Sec 5', 'P1 Cor 14.2, Def 21.1', 'constant displacement per stage (rendered: Thm 59.1): x_next + x_prior = 2x for every parcel, integer stages'),
       ('C.2', 'Sec 5', 'Theorem 1; P1 Thm 26.3(i)', 'every adjacent separation positive before the first meeting'),
       ('C.3', 'Sec 5', 'Theorem 1', 'first meeting: the pair straddling pi, at the address of pi; two routes'),
       ('C.4', 'Sec 5', 'Theorem 1 (rendering)', 't_m within the data-resolution bound of (a/2)/sin(a/2), > 1'),
       ('C.5', 'Sec 2', 'Postulate 43.1 (R1)', '(t_m - 1) M^2 -> pi^2/6: t* = 1 only in the limit a -> 0')]

def main():
    out = []; chk = lambda n, o, d='': out.append((n, bool(o), d))
    Q = 10**12; prev = None; scaled = []
    for M in (64, 256, 1024, 4096):
        a, P, U = assert_data('sin', M, Q)
        chk(f'C.1 M={M}: inertia law exact for every parcel', all(2*(P[i]*Q + U[i]*s) == (P[i]*Q + U[i]*(s+1)) + (P[i]*Q + U[i]*(s-1))
                                                                for i in range(M) for s in (1, 7)))
        ev, _ = rl_core.arrive(P, U, Q, F(10**12))
        k0 = ev[0]['k']
        free = [F(P[i]) + F(U[i], Q)*k0*F(999999, 1000000) for i in range(M)]
        chk(f'C.2 M={M}: every adjacent separation positive before the first meeting', all(free[i+1] - free[i] > 0 for i in range(M-1)))
        mem = sorted(m for _, ms in ev[0]['parts'] for m in ms)
        brute = min(F(P[j]-P[i])*Q/(U[i]-U[j]) for i in range(M-1) for j in (i+1,) if U[i] > U[j])
        chk(f'C.3 M={M}: first meeting is the pair straddling pi, at the address of pi, by two routes',
            mem == [M//2-1, M//2] and ev[0]['x'] == M and brute == k0)
        t0 = float(k0)*a/2; tm = (a/2)/math.sin(a/2); bound = tm/(2*Q*math.sin(a/2) - 1)
        chk(f'C.4 M={M}: t_m = {t0:.12f} vs (a/2)/sin(a/2) = {tm:.12f}', abs(t0 - tm) <= bound and t0 > 1, f'bound {bound:.1e}')
        scaled.append((M, (tm - 1)*M**2))
    target = math.pi**2/6
    errs = [abs(s - target) for _, s in scaled]
    chk('C.5 (t_m - 1) M^2 approaches pi^2/6 monotonically: t* = 1 is the limit a -> 0, not a stage',
        all(errs[i+1] < errs[i] for i in range(len(errs)-1)) and errs[-1] < 1e-6,
        ', '.join(f'M={M}: {s:.8f}' for M, s in scaled) + f'; pi^2/6 = {target:.8f}')
    # fault: a resolution that lets two parcels coincide (meeting at stage 0) is caught by C.2
    a, P, U = assert_data('sin', 64, Q); Pb = P[:]; Pb[32] = Pb[31]
    chk('fault caught: coincident contents at genesis violate C.2', not all(Pb[i+1] - Pb[i] > 0 for i in range(63)))
    ok = report('C', MAP, out); sys.exit(0 if ok else 1)

if __name__ == '__main__':
    main()
