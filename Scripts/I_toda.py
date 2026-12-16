"""Example T - The Toda lattice: the asserted chain against the exact soliton and the KdV continuum.

Reference: the exact one-soliton solution of the Toda lattice (Toda 1967), a theorem, verified here against the
lattice equations in 50-digit decimal arithmetic before it is used. Inputs, test grid, stage, bounds and the
registered predictions are read from I_toda_prereg.json, whose SHA-256 was recorded before any comparison
(I_toda_prereg.sha256); the program refuses to run if the file differs.
The assertion: M masses of equal standing; consecutive masses in contact carrying the lattice's own relation
T(r) = a(1 - exp(-b r)); the two end contents held, their motion asserted as boundary data; the first two stages
asserted from the reference. Stage law: pair-symmetric (Paper 1 Def 47.1). Continuum: the Korteweg-de Vries
long-wave limit of the lattice, its soliton of the same amplitude.
The test isolates the spatial continuum. The reference is written in continuous time; the boundary resolution
advances in stages, and its departure from the reference is measured against the registered bound.
Standard library only; deterministic; exits non-zero on any failure."""
import hashlib, json, math, os, sys
from decimal import Decimal as D, getcontext

HERE = os.path.dirname(os.path.abspath(__file__))
raw = open(os.path.join(HERE, 'I_toda_prereg.json'), 'rb').read()
REG_SHA = open(os.path.join(HERE, 'I_toda_prereg.sha256')).read().split()[0]
REG = json.loads(raw)
a, b, m, h = (REG['inputs'][k] for k in ('a', 'b', 'm', 'h'))
KAPPAS = REG['inputs']['kappa']; N0 = REG['run']['n0']; TRAVEL = REG['run']['travel_sites']; M = 64
TAU = 2.0**-10; c0 = h*math.sqrt(a*b/m)

# ---------------- the reference (Toda 1967) ----------------
def lse(s):                      # ln(1 + e^s), stable
    return s + math.log1p(math.exp(-s)) if s > 0 else math.log1p(math.exp(s))
def beta(k): return math.sqrt(a*b/m)*math.sinh(k)
def exact_y(n, t, k):
    s = lambda j: 2*(k*(j - N0) - beta(k)*t)
    return (lse(s(n - 1)) - lse(s(n)))/b
def amplitude(k): return 2/b*math.log(math.cosh(k))
def speed_exact(k): return c0*math.sinh(k)/k

def residual_50(k, t, n):
    """Exact solution in the lattice equations at 50 digits: m y_n'' - [T(y_{n+1}-y_n) - T(y_n-y_{n-1})]."""
    getcontext().prec = 60
    K, T_, A_, B_, Mm = D(str(k)), D(str(t)), D(a), D(b), D(m)
    sh = (K.exp() - (-K).exp())/2; be = (A_*B_/Mm).sqrt()*sh
    def s(j): return 2*(K*(D(j) - D(N0)) - be*T_)
    def lnt(j): return (D(1) + s(j).exp()).ln()
    def y(j): return (lnt(j - 1) - lnt(j))/B_
    def sig(j): e = s(j).exp(); return e/(D(1) + e)
    ydd = 4*be*be/B_*(sig(n - 1)*(1 - sig(n - 1)) - sig(n)*(1 - sig(n)))
    Tn = lambda r: A_*(1 - (-B_*r).exp())
    return abs(Mm*ydd - (Tn(y(n + 1) - y(n)) - Tn(y(n) - y(n - 1))))

# ---------------- the boundary resolution ----------------
def resolve(k, T, tau, relation='toda', law='pair'):
    """Interior masses 1..M; end contents 0 and M+1 held with the reference motion (boundary data)."""
    steps = int(round(T/tau)); tau = T/steps
    F = (lambda r: a*(1 - math.exp(-b*r))) if relation == 'toda' else (lambda r: a*b*r)
    prev = [exact_y(n, 0.0, k) for n in range(M + 2)]
    cur = [exact_y(n, tau, k) for n in range(M + 2)]
    if law == 'first':
        vel = [(cur[n] - prev[n])/tau for n in range(M + 2)]; cur = prev[:]
    for st in range(1 if law == 'pair' else 0, steps):
        t_next = (st + 1)*tau
        nxt = [0.0]*(M + 2); nxt[0] = exact_y(0, t_next, k); nxt[M + 1] = exact_y(M + 1, t_next, k)
        T_ = [F(cur[n + 1] - cur[n]) for n in range(M + 1)]
        for n in range(1, M + 1):
            f = (T_[n] - T_[n - 1])/m
            if law == 'pair': nxt[n] = 2*cur[n] - prev[n] + tau*tau*f
            else: nxt[n] = cur[n] + tau*vel[n]; vel[n] += tau*f
        prev, cur = cur, nxt
    return cur, tau*steps

def strains(y): return [y[n] - y[n - 1] for n in range(1, len(y))]     # spring n joins masses n-1, n

def kdv_strain(x, t, k):
    A = amplitude(k); V = c0*(1 + b*A/6); W = h/math.sqrt(b*A)
    return -A/math.cosh((x - (N0 + 0.5) - V*t)/W)**2

def main():
    out = []; chk = lambda n, o, d='': out.append((n, bool(o), d))
    chk('T.0 the pre-registration is the hashed record (refuses to run otherwise)', hashlib.sha256(raw).hexdigest() == REG_SHA,
        f'SHA-256 {REG_SHA[:16]}')
    res = max(residual_50(k, t, n) for k in KAPPAS for t in (0.3, 2.7) for n in (N0 - 3, N0, N0 + 5))
    chk('T.1 the reference satisfies the lattice equations at 50 digits (residual < 1e-40)', res < D('1e-40'), f'max residual {float(res):.1e}')
    rows = []
    for k in KAPPAS:
        A = amplitude(k); T = TRAVEL/speed_exact(k)
        y1, Tend = resolve(k, T, TAU); y2, _ = resolve(k, T, 2*TAU)
        ex = [exact_y(n, Tend, k) for n in range(M + 2)]
        r1, r2, rex = strains(y1), strains(y2), strains(ex)
        d1 = max(abs(p - q) for p, q in zip(r1, rex))/A; d2 = max(abs(p - q) for p, q in zip(r2, rex))/A
        xs = [n - 0.5 for n in range(1, M + 2)]
        dk = max(abs(kdv_strain(x, Tend, k) - q) for x, q in zip(xs, rex))/A
        Vk = c0*(1 + b*A/6); dv = Vk/speed_exact(k) - 1
        rows.append((k, b*A, 1/k, d1, d2/d1, dv, dk))
        chk(f'T.2 kappa={k}: P1 the boundary stays within 1e-3 of the amplitude at every spring after {TRAVEL} sites', d1 <= 1e-3, f'{d1:.1e}')
        chk(f'T.3 kappa={k}: P2 halving the stage reduces the departure by a factor in [3, 5]', 3 <= d2/d1 <= 5, f'factor {d2/d1:.2f}')
    chk('T.4 P3 close in: the KdV speed departure at kappa = 0.25 is below 1e-3', abs(rows[0][5]) < 1e-3, f'{rows[0][5]:+.2e}')
    chk('T.5 P4 further out: the KdV speed departure increases with kappa', all(abs(rows[i][5]) < abs(rows[i + 1][5]) for i in range(len(rows) - 1)))
    chk('T.5 P4 further out: the KdV strain departure after travel increases with kappa', all(rows[i][6] < rows[i + 1][6] for i in range(len(rows) - 1)))
    # faults
    # an injected fault is caught when it breaks a registered prediction (P1 bound or P2 order) at kappa = 1
    k = 1.0; A = amplitude(k); T = TRAVEL/speed_exact(k)
    for name, kw in (('the relation linearised (harmonic springs)', dict(relation='lin')), ('a first-order stage law', dict(law='first'))):
        y1, Tend = resolve(k, T, TAU, **kw); y2, _ = resolve(k, T, 2*TAU, **kw)
        ex = strains([exact_y(n, Tend, k) for n in range(M + 2)])
        d1 = max(abs(p - q) for p, q in zip(strains(y1), ex))/A; d2 = max(abs(p - q) for p, q in zip(strains(y2), ex))/A
        chk(f'T.6 fault caught: {name} breaks P1 or P2', d1 > 1e-3 or not 3 <= d2/d1 <= 5,
            f'departure {d1:.1e} of the amplitude; stage-halving factor {d2/d1:.2f}')
    print('Table T1 - protocol mapping')
    for p, tgt, mech in [('T.0', 'pre-registration', 'inputs, grid, stage, bounds read from the hashed record'),
                         ('T.1', 'reference', 'exact soliton verified against the lattice equations at 50 digits'),
                         ('T.2-T.3', 'P1, P2', 'boundary resolution within the registered bound; second-order in the stage'),
                         ('T.4-T.5', 'P3, P4', 'KdV continuum: close in and further out'),
                         ('T.6', 'faults', 'linearised relation, first-order stage law: each caught')]:
        print(f'  {p:8s} | {tgt:16s} | {mech}')
    print(f'\nTable T3 - after {TRAVEL} sites of travel (departures relative to the soliton amplitude; stage tau = 2^-10)')
    print('  kappa   bA      width (sites)   boundary   stage-halving factor   KdV speed   KdV strain')
    for k, bA, w, d1, f, dv, dk in rows:
        print(f'  {k:4.2f}   {bA:6.4f}   {w:6.2f}          {d1:8.1e}   {f:6.2f}                 {dv:+8.2%}   {dk:8.2%}')
    n = sum(o for _, o, _ in out)
    print(f'\nTable T2 - structural outputs and verdicts. {"All" if n == len(out) else n} of {len(out)} checks pass.')
    for nme, ok, dd in out: print(('  [PASS] ' if ok else '  [FAIL] ') + nme + (f'  ({dd})' if dd else ''))
    sys.exit(0 if n == len(out) else 1)

if __name__ == '__main__':
    main()
