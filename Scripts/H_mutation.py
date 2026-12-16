"""Appendix H - Mutation audit of Appendices A (A.1, A.2) - G, of the Toda example (Appendix I) and of the
classical tests (Appendix K).
A protocol that cannot fail establishes nothing. Each fault below is a plausible implementation error, injected
into a copy of the archive one at a time (source replacement that must match exactly once); the named protocols
are run on the copy and at least one must exit non-zero. Also: every protocol refuses an empty workload, and every
log is byte-identical across runs and hash seeds (elapsed-seconds fields masked). Standard library only."""
import os, re, shutil, subprocess, sys, tempfile

HERE = os.path.dirname(os.path.abspath(__file__))
FILES = ['rl_core.py', 'common.py', 'methods.py', 'A1_withdrawal.py', 'B_weights.py', 'C_coincidence.py',
         'D_symmetric.py', 'E_moving.py', 'F_resolution.py', 'G_solvers.py', 'A2_gap.py',
         'I_toda.py', 'I_toda_prereg.json', 'I_toda_prereg.sha256', 'K_stress.py']
PROT = {'A': 'A1_withdrawal.py', 'A2': 'A2_gap.py', 'B': 'B_weights.py', 'C': 'C_coincidence.py', 'D': 'D_symmetric.py',
        'E': 'E_moving.py', 'F': 'F_resolution.py', 'G': 'G_solvers.py', 'T': 'I_toda.py', 'K': 'K_stress.py'}

FAULTS = [  # (description, file, old, new, protocols)
 ('pairing resolves the greater side instead of the matched units', 'rl_core.py', 'matched = min(pos, neg)', 'matched = max(pos, neg)', 'BD'),
 ('orientation ignored: residual taken as the unsigned total', 'rl_core.py', 'R = pos - neg', 'R = pos + neg', 'BDE'),
 ('aggregate displaced R/Q: its member count dropped', 'rl_core.py', 'v = Fraction(R, Q * len(mem))', 'v = Fraction(R, Q)', ['E', 'A2', 'K']),
 ('aggregate moves at the mean of its two outer contents', 'rl_core.py', 'v = Fraction(R, Q * len(mem))', "v = (G[0]['v'] + G[-1]['v']) / 2", 'EK'),
 ('pairing read as removal: resolved units not kept', 'rl_core.py', "paired = sum(e['paired'] for e in G) + 2 * matched", "paired = sum(e['paired'] for e in G)", 'DE'),
 ('convergence read in the wrong orientation', 'rl_core.py', "if e1['v'] > e2['v']:", "if e1['v'] < e2['v']:", 'CDK'),
 ('the latest meeting processed first', 'rl_core.py', 'k = min(c[0] for c in cands)', 'k = max(c[0] for c in cands)', 'CDEK'),
 ('contents meeting at one stage and address split into pairs', 'rl_core.py', 'if groups and groups[-1][-1] == j:', 'if False:', 'DEK'),
 ('meeting address read at stage 0 (motion forgotten)', 'rl_core.py', "x = G[0]['x0'] + G[0]['v'] * k", "x = G[0]['x0']", 'DE'),
 ('positions read one stage late', 'rl_core.py', "pos[m] = e['x0'] + e['v'] * k", "pos[m] = e['x0'] + e['v'] * (k + 1)", 'DE'),
 ('resolution misread (Q + 1)', 'rl_core.py', "v=Fraction(U[i], Q)", "v=Fraction(U[i], Q + 1)", ['C', 'E', 'A2']),
 ('a float enters the primitive tier', 'rl_core.py', 'from fractions import Fraction', 'from fractions import Fraction\nimport math', 'A'),
 ('positions asserted half a cell off', 'common.py', 'return a, [2*i + 1 for i in range(M)]', 'return a, [2*i for i in range(M)]', 'CD'),
 ('data asserted with the wrong orientation', 'common.py', '[round(Q*f((2*i + 1)*a/2)) for i in range(M)]', '[-round(Q*f((2*i + 1)*a/2)) for i in range(M)]', 'CD'),
 ('data asserted at half scale', 'common.py', '[round(Q*f((2*i + 1)*a/2)) for i in range(M)]', '[round(Q*f((2*i + 1)*a/2)/2) for i in range(M)]', ['D', 'E', 'A2']),
 ('the derivative is not a continuum object', 'A1_withdrawal.py', "self._need('the derivative'); self._need('the limit (continuation, R1)')",
  "self._need('the limit (continuation, R1)')", 'A'),
 ('the centre x_c dropped from the encoding', 'B_weights.py', 'n = len(x); xc = sum(x, F(0))/n', 'n = len(x); xc = F(0)', 'B'),
 ('Fibonacci brackets swapped', 'F_resolution.py', 'if d < 0: lo = r', 'if d > 0: lo = r', 'F'),
 ('methods.py borrows the RL core', 'methods.py', 'import heapq, math', 'import heapq, math\nimport rl_core', 'G'),
 ('Godunov flux without its entropy branch', 'methods.py', 'return f(uL) if s > 0 else f(uR)', 'return f(uL)', ['G', 'A2']),
 ('one parcel removed from the assertion', 'common.py', 'return a, [2*i + 1 for i in range(M)], [round(Q*f((2*i + 1)*a/2)) for i in range(M)]',
  'P_ = [2*i + 1 for i in range(M)]; U_ = [round(Q*f((2*i + 1)*a/2)) for i in range(M)]; del P_[3]; del U_[3]; return a, P_, U_', 'CDE'),
 ('reading law: aggregate address not divided by its member count', 'G_solvers.py', 'x = sm/c; charge(x)', 'x = sm/(c + 1); charge(x)', 'G'),
 ('reading law: order ignored, no aggregate composed', 'G_solvers.py', 'if not lhs > rhs: break', 'break', 'G'),
 ('Toda: the stage law loses its pair symmetry (half force)', 'I_toda.py', 'nxt[n] = 2*cur[n] - prev[n] + tau*tau*f', 'nxt[n] = 2*cur[n] - prev[n] + 0.5*tau*tau*f', 'T'),
 ('Toda: one held end content released', 'I_toda.py', 'nxt[0] = exact_y(0, t_next, k)', 'nxt[0] = cur[0]', 'T'),
 ('Toda: the pre-registration altered after hashing', 'I_toda_prereg.json', '"travel_sites": 36', '"travel_sites": 30', 'T'),
 ('classical sticky-particle model: a cluster does not keep its momentum', 'methods.py', 'vel[j] = p/m; op(vel[j])', 'vel[j] = vel[j] + 0; op(vel[j])', 'GK'),
 ('classical tests: the shock reference taken at the left state', 'K_stress.py', 'k1 = F(2*Q, UL - UR); s = F(UL + UR, 2*Q)', 'k1 = F(2*Q, UL - UR); s = F(UL, Q)', 'K'),
 ('the reading charged beyond one pass (a block re-read at every parcel)', 'G_solvers.py',
  "        if len(ops) > 3: ops[3] = max(ops[3], len(blocks))", "        if len(ops) > 3: ops[3] = max(ops[3], len(blocks))\n        ops[0] += 13", 'G'),
]

EMPTY = [  # each protocol handed an empty assertion must fail, not pass vacuously
 ('A', 'A1_withdrawal.py', 'P = [2*i + 1 for i in range(M)]', 'P = []'),
 ('B', 'B_weights.py', "return a, [2*i + 1 for i in range(M)], [round(Q*f((2*i + 1)*a/2)) for i in range(M)]", 'return a, [], []'),
 ('C', 'common.py', 'return a, [2*i + 1 for i in range(M)], [round(Q*f((2*i + 1)*a/2)) for i in range(M)]', 'return a, [], []'),
 ('D', 'common.py', 'return a, [2*i + 1 for i in range(M)], [round(Q*f((2*i + 1)*a/2)) for i in range(M)]', 'return a, [], []'),
 ('E', 'common.py', 'return a, [2*i + 1 for i in range(M)], [round(Q*f((2*i + 1)*a/2)) for i in range(M)]', 'return a, [], []'),
 ('F', 'common.py', 'return a, [2*i + 1 for i in range(M)], [round(Q*f((2*i + 1)*a/2)) for i in range(M)]', 'return a, [], []'),
 ('G', 'common.py', 'return a, [2*i + 1 for i in range(M)], [round(Q*f((2*i + 1)*a/2)) for i in range(M)]', 'return a, [], []'),
 ('A2', 'common.py', 'return a, [2*i + 1 for i in range(M)], [round(Q*f((2*i + 1)*a/2)) for i in range(M)]', 'return a, [], []'),
 ('T', 'I_toda.py', "KAPPAS = REG['inputs']['kappa']", 'KAPPAS = []'),
 ('K', 'K_stress.py', 'N_RANDOM = 400', 'N_RANDOM = 0'),
]

def copy_archive():
    d = tempfile.mkdtemp(prefix='rlpde_mut_')
    for f in FILES: shutil.copy(os.path.join(HERE, f), d)
    return d

def run(d, script, env=None):
    e = dict(os.environ); e.update(env or {})
    try:
        p = subprocess.run([sys.executable, script], cwd=d, capture_output=True, text=True, timeout=900, env=e)
        return p.returncode, p.stdout
    except subprocess.TimeoutExpired:
        return 99, 'timeout'

def mutate(d, fname, old, new):
    path = os.path.join(d, fname); s = open(path).read()
    if s.count(old) != 1: return False
    open(path, 'w').write(s.replace(old, new)); return True

def main():
    out = []; chk = lambda n, o, dd='': out.append((n, bool(o), dd))
    base = copy_archive()
    for k, s in PROT.items():
        rc, _ = run(base, s); chk(f'baseline: protocol {k} passes unmutated', rc == 0)
    print('Table H1 - injected faults')
    caught = 0
    for i, (desc, fname, old, new, prots) in enumerate(FAULTS, 1):
        d = copy_archive(); applied = mutate(d, fname, old, new)
        res = {p: run(d, PROT[p])[0] for p in (prots if isinstance(prots, list) else list(prots))} if applied else {}
        hit = applied and any(rc != 0 for rc in res.values())
        caught += hit
        print(f'  H.{i:02d} {desc:62s} {fname:20s} ' + ' '.join(f'{p}:{"FAIL" if rc else "pass"}' for p, rc in res.items())
              + ('  -> caught' if hit else ('  -> NOT APPLIED' if not applied else '  -> MISSED')))
        shutil.rmtree(d)
    chk(f'every injected fault is caught by a named protocol', caught == len(FAULTS), f'{caught} of {len(FAULTS)}')
    print('Table H2 - empty workload')
    for p, fname, old, new in EMPTY:
        d = copy_archive(); applied = mutate(d, fname, old, new); rc = run(d, PROT[p])[0] if applied else 0
        chk(f'protocol {p} refuses an empty assertion (exits non-zero)', applied and rc != 0)
        shutil.rmtree(d)
    print('Table H3 - reproducibility')
    mask = lambda s: re.sub(r'\d+\.\d+s \|', 'X.XXs |', s)
    for k, s in PROT.items():
        logs = [mask(run(base, s, {'PYTHONHASHSEED': h})[1]) for h in ('0', '1', 'random')]
        chk(f'protocol {k}: log byte-identical across hash seeds 0, 1, random', logs[0] == logs[1] == logs[2] and len(logs[0]) > 0)
    shutil.rmtree(base)
    n = sum(o for _, o, _ in out)
    print(f'Table H4 - verdicts. {"All" if n == len(out) else n} of {len(out)} checks pass.')
    for nme, ok, dd in out: print(('  [PASS] ' if ok else '  [FAIL] ') + nme + (f'  ({dd})' if dd else ''))
    sys.exit(0 if n == len(out) else 1)

if __name__ == '__main__':
    main()
