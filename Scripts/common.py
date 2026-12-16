"""Shared by Appendices C-F: the assertion, the rendering-tier classical references, the protocol printer.
The assertion: M parcels, position counts P_i = 2i+1 (units a/2, a = 2pi/M), data asserted at resolution Q as
signed unit counts. Rendering: x = P a/2, u = U/Q, t = k a/2. Floats appear only in the rendering tier."""
import math

DATA = {'sin':  (lambda x: math.sin(x), lambda x: 1 - math.cos(x)),
        'asym': (lambda x: math.sin(x) + 0.5*math.sin(x/2), lambda x: 2 - math.cos(x) - math.cos(x/2))}

def assert_data(kind, M, Q):
    f = DATA[kind][0]; a = 2*math.pi/M
    return a, [2*i + 1 for i in range(M)], [round(Q*f((2*i + 1)*a/2)) for i in range(M)]

def foot(kind, x, t, ys, Uy):
    return min(zip((u + (x - y)**2/(2*t) for u, y in zip(Uy, ys)), ys))[1]

def lax_oleinik(kind, t, n=20001):
    """Classical entropy solution (rendering tier): shock position and its two feet."""
    ys = [2*math.pi*i/(n - 1) for i in range(n)]; Uy = [DATA[kind][1](y) for y in ys]
    F_ = lambda x: foot(kind, x, t, ys, Uy)
    xs = [2*math.pi*i/800 for i in range(801)]; prev = F_(xs[0]); lo = hi = None
    for x in xs[1:]:
        f = F_(x)
        if f - prev > 0.05: lo, hi = x - xs[1], x; break
        prev = f
    for _ in range(50):
        mid = (lo + hi)/2
        if F_(mid) - F_(lo) > 0.05: hi = mid
        else: lo = mid
    xs_ = (lo + hi)/2
    return xs_, F_(xs_ - 1e-9), F_(xs_ + 1e-9)

def report(title, mapping, out):
    print(f'Table {title}1 - protocol mapping')
    for p, sec, target, mech in mapping:
        print(f'  {p:6s} | {sec:10s} | {target:34s} | {mech}')
    n = sum(o for _, o, _ in out)
    print(f'Table {title}2 - structural outputs and verdicts. {"All" if n == len(out) else n} of {len(out)} checks pass.')
    for nme, ok, d in out:
        print(('  [PASS] ' if ok else '  [FAIL] ') + nme + (f'  ({d})' if d else ''))
    return n == len(out)

def mutant_core(replacements):
    """A copy of rl_core with source replacements: used only to show that the checks can fail."""
    import os, types
    src = open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'rl_core.py')).read()
    for old, new in replacements:
        assert src.count(old) == 1, old
        src = src.replace(old, new)
    mod = types.ModuleType('rl_core_mutant'); exec(compile(src, 'rl_core_mutant', 'exec'), mod.__dict__)
    return mod
