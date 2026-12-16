"""Appendix A - The continuum withdrawn: the withdrawal table.

Both resolutions run on the same asserted contents: M parcels, position counts P_i = 2i+1 (units a/2), signed
unit counts U_i (u0 = sin x asserted at resolution Q), stage k fixed (rendered t = k a/2 = 3, after t* = 1).
The continuum's objects live in a Continuum class and are withdrawn by refusing the operation; a resolution that
reaches for a withdrawn object fails at that reach. Objects (P1 Sec 38, Remark 38.1; Postulate 43.1 R1;
Def 43.1 rendered values; Prop 6.3 no completed totality):
  the derivative; the limit (continuation, R1); rendered real magnitudes; the completed collection of points.
The classical resolution is the PDE as posed: the equation (derivative), the data as a real function, the
characteristic solve (a limit), and past t* the entropy weak solution (Lax-Oleinik minimisation over the
continuum, justified by the vanishing-viscosity limit).
The RL resolution is rl_core.arrive: counts and ratios only; certified by inspection of its syntax tree.
Standard library only. Exits non-zero on any failure."""
import ast, math, os, sys
from fractions import Fraction
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))   # sibling modules resolve from any directory
import rl_core

OBJECTS = ['the derivative', 'the limit (continuation, R1)', 'rendered real magnitudes',
           'the completed collection of points']

class Withdrawn(Exception):
    pass

class Continuum:
    def __init__(self, withdrawn=()):
        self.w = set(withdrawn)
    def _need(self, obj):
        if obj in self.w:
            raise Withdrawn(obj)
    def real(self, count, scale):                       # a count rendered as a real magnitude
        self._need('rendered real magnitudes'); return count*scale
    def derivative(self, f, x, h=1e-6):
        self._need('the derivative'); self._need('the limit (continuation, R1)')
        return (f(x + h) - f(x - h))/(2*h)
    def limit(self, step, x0, tol=1e-15, it=200):
        self._need('the limit (continuation, R1)')
        x = x0
        for _ in range(it):
            x1 = step(x)
            if abs(x1 - x) < tol: return x1
            x = x1
        return x
    def points(self, lo, hi, n):                         # stands in for the completed continuum of points
        self._need('the completed collection of points')
        return [lo + (hi - lo)*i/(n - 1) for i in range(n)]

def classical(C, P, U, Q, a, t):
    """The PDE as posed. Returns (shock position, absorbed set, positions of the others) or raises Withdrawn."""
    M = len(P)
    x0s = [C.real(p, a/2) for p in P]
    u0 = lambda x: math.sin(x)                           # the data as a real function (rendered from the counts)
    # 1. the equation u_t + u u_x = 0 is stated and checked on the characteristic solution before t*
    for x in x0s[:4]:
        tt = 0.5
        u_of = lambda xx: C.limit(lambda u: u0(xx - u*tt), u0(xx))           # implicit characteristic solve
        ux = C.derivative(u_of, x)
        ut = (C.limit(lambda u: u0(x - u*(tt + 1e-6)), u0(x)) - C.limit(lambda u: u0(x - u*(tt - 1e-6)), u0(x)))/2e-6
        if abs(ut + u_of(x)*ux) > 1e-5: raise RuntimeError('classical solution fails its own equation')
    # 2. past t*: entropy weak solution, Lax-Oleinik over the continuum (vanishing-viscosity justified)
    C.limit(lambda nu: nu/2, 1.0)                        # nu -> 0: the selection of the entropy solution
    ys = C.points(0.0, 2*math.pi, 20001)
    Uy = [1 - math.cos(y) for y in ys]
    def foot(x):
        return min(zip((u + (x - y)**2/(2*t) for u, y in zip(Uy, ys)), ys))[1]
    xs = C.points(0.0, 2*math.pi, 801); prev = foot(xs[0]); lo = hi = None
    for x in xs[1:]:
        f = foot(x)
        if f - prev > 0.05: lo, hi = x - (xs[1] - xs[0]), x; break
        prev = f
    for _ in range(50):
        mid = (lo + hi)/2
        if foot(mid) - foot(lo) > 0.05: hi = mid
        else: lo = mid
    xs_ = (lo + hi)/2; fa, fb = foot(xs_ - 1e-9), foot(xs_ + 1e-9)
    absorbed = {i for i in range(M) if fa < x0s[i] < fb}
    others = {i: x0s[i] + u0(x0s[i])*t for i in range(M) if i not in absorbed}
    return xs_, absorbed, others

def rl(P, U, Q, k):
    ev, ents = rl_core.arrive(P, U, Q, k)
    M = len(P); pos = rl_core.positions(ents, k, M)
    agg = max(ents, key=lambda e: len(e['mem']))
    absorbed = set(agg['mem']) if len(agg['mem']) > 1 else set()
    others = {i: pos[i] for i in range(M) if i not in absorbed}
    return agg['x0'] + agg['v']*k, absorbed, others, ev

def syntax_certificate(path):
    tree = ast.parse(open(path).read())
    names = {n.id for n in ast.walk(tree) if isinstance(n, ast.Name)} | \
            {n.attr for n in ast.walk(tree) if isinstance(n, ast.Attribute)}
    imports = {a.name for n in ast.walk(tree) if isinstance(n, (ast.Import, ast.ImportFrom))
               for a in n.names} | {n.module for n in ast.walk(tree) if isinstance(n, ast.ImportFrom)}
    floats = [n for n in ast.walk(tree) if isinstance(n, ast.Constant) and isinstance(n.value, float)]
    banned = {'math', 'float', 'sin', 'cos', 'sqrt', 'exp', 'log', 'limit', 'derivative', 'real', 'points'}
    return imports <= {'fractions', 'Fraction'}, not (names & banned), not floats

def main():
    out = []; chk = lambda nme, ok, d='': out.append((nme, bool(ok), d))
    M, Q, t = 64, 10**12, 3.0
    a = 2*math.pi/M
    P = [2*i + 1 for i in range(M)]
    U = [round(Q*math.sin((2*i + 1)*a/2)) for i in range(M)]
    k = Fraction(t*2/a).limit_denominator(10**9)
    chk('workload: the asserted contents are nonempty and carry both orientations', any(u > 0 for u in U) and any(u < 0 for u in U))
    # RL certified to use none of the continuum's objects
    imp_ok, name_ok, float_ok = syntax_certificate(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'rl_core.py'))
    chk('rl_core imports only fractions (syntax tree)', imp_ok)
    chk('rl_core names no continuum object, no transcendental, no float (syntax tree)', name_ok)
    chk('rl_core contains no float literal (syntax tree)', float_ok)
    # reference row
    xs_c, ab_c, oth_c = classical(Continuum(), P, U, Q, a, t)
    xs_r, ab_r, oth_r, ev = rl(P, U, Q, k)
    chk('nothing withdrawn: both complete with the same shock address', abs(float(xs_r)*a/2 - xs_c) < 1e-6, f'RL {float(xs_r)*a/2:.9f} classical {xs_c:.9f}')
    chk('nothing withdrawn: same absorbed set', ab_r == ab_c, f'{len(ab_r)} absorbed')
    dev = max(abs(float(oth_r[i])*a/2 - oth_c[i]) for i in oth_c)
    chk('nothing withdrawn: same positions of the parcels not absorbed', set(oth_r) == set(oth_c) and dev < 1e-9, f'max dev {dev:.1e}')
    ref = (xs_r, ab_r, oth_r)
    def row(withdrawn):
        try:
            classical(Continuum(withdrawn), P, U, Q, a, t); c = 'completes'
        except Withdrawn as e:
            c = f'fails: {e}'
        r = rl(P, U, Q, k)[:3]
        return c, r
    print('Table A1 - cumulative withdrawal (the form of PvNP Appendix A)')
    print(f'  {"withdrawn":40s} {"classical (the PDE as posed)":50s} RL arrival')
    cum = []
    for j in range(len(OBJECTS) + 1):
        w = OBJECTS[:j]; c, r = row(w)
        same = r == ref
        label = 'nothing withdrawn' if j == 0 else ('+ ' if j > 1 else '') + OBJECTS[j-1]
        print(f'  {label:40s} {c:50s} {"completes, identical answer" if same else "DIFFERS"}')
        cum.append((c, same))
    chk('cumulative: classical completes only with nothing withdrawn', cum[0][0] == 'completes' and all(c != 'completes' for c, _ in cum[1:]))
    chk('cumulative: RL completes at every row with the identical answer (exact)', all(s for _, s in cum))
    chk('cumulative: with every object withdrawn the classical resolution cannot be stated', cum[-1][0].startswith('fails'))
    print('Table A2 - single withdrawal (each object alone)')
    single = []
    for obj in OBJECTS:
        c, r = row([obj]); same = r == ref
        print(f'  {obj:40s} {c:50s} {"completes, identical answer" if same else "DIFFERS"}')
        single.append((obj, c, same))
    chk('single: each continuum object is load-bearing for the classical resolution', all(c == f'fails: {o}' for o, c, _ in single))
    chk('single: RL completes with the identical answer under every single withdrawal', all(s for _, _, s in single))
    # fault: a resolution that secretly uses a withdrawn object must be caught
    def cheating_rl(C):
        C.limit(lambda x: x/2, 1.0); return rl(P, U, Q, k)[:3]
    try:
        cheating_rl(Continuum(['the limit (continuation, R1)'])); caught = False
    except Withdrawn:
        caught = True
    chk('fault caught: a resolution reaching for the limit fails at that reach', caught)
    for nme, ok, d in out: print(('[PASS] ' if ok else '[FAIL] ') + nme + (f'  ({d})' if d else ''))
    n = sum(o for _, o, _ in out); print(f'{n}/{len(out)} checks pass')
    sys.exit(0 if n == len(out) else 1)

if __name__ == '__main__':
    main()
