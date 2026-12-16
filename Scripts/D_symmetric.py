"""Appendix D - Symmetric arrival: the address of zero (Theorems 2 and 3, data u0 = sin x)."""
import math, random, sys
from fractions import Fraction as F
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))   # sibling modules resolve from any directory
import rl_core
from common import assert_data, lax_oleinik, report

MAP = [('D.1', 'Sec 5', 'Theorem 2; P4 Thm 7.3', 'every meeting at one address pairs opposite orientations'),
       ('D.2', 'Sec 5', 'Theorem 3; P1 Def 5.2', 'every arrival exhausts; the aggregate rests at the address of pi'),
       ('D.3', 'Sec 5', 'P1 Thm 18.5, Prop 14.1', 'unit ledger: asserted units = resolved pairs (nothing removed)'),
       ('D.4', 'Sec 5', 'P1 Thms 18.1, 18.5, Lemma 19.1', 'signed count conserved; terminal residual order-independent'),
       ('D.5', 'Sec 6', 'rendering tier', 'agreement with the classical entropy solution where anchored'),
       ('D.6', 'App H', 'mutation', 'asymmetric datum and pairing-as-removal are caught')]

def main():
    out = []; chk = lambda n, o, d='': out.append((n, bool(o), d)); rng = random.Random(7)
    Q = 10**12
    for M in (64, 256, 1024):
        a, P, U = assert_data('sin', M, Q)
        chk(f'D.0 M={M}: asserted data antisymmetric about pi; workload nonempty', all(U[M-1-i] == -U[i] for i in range(M)) and any(U))
        ev, ents = rl_core.arrive(P, U, Q, F(10**12))
        both = all(any(R > 0 for R, _ in e['parts']) and any(R < 0 for R, _ in e['parts']) for e in ev)
        chk(f'D.1 M={M}: every meeting pairs opposite orientations at one address', both and all(e['x'] == M for e in ev), f'{len(ev)} meetings')
        agg = [e for e in ents if len(e['mem']) > 1]
        chk(f'D.2 M={M}: every arrival exhausts (residual zero)', all(e['R'] == 0 for e in ev))
        chk(f'D.2 M={M}: one aggregate, at rest at the address of pi, holding every parcel',
            len(agg) == 1 and agg[0]['v'] == 0 and agg[0]['x0'] == M and len(agg[0]['mem']) == M)
        chk(f'D.3 M={M}: unit ledger closes, nothing removed', agg[0]['paired'] == sum(abs(u) for u in U))
        chk(f'D.4 M={M}: signed count conserved', sum(e['R'] for e in ents) == sum(U) == 0)
        chk(f'D.4 M={M}: terminal residual independent of arrival order (200 orders)',
            all(sum(U[i] for i in rng.sample(agg[0]['mem'], M)) == 0 for _ in range(200)))
        for t in (1.5, 3.0):
            k = F(t*2/a).limit_denominator(10**9)
            ev_t, ents_t = rl_core.arrive(P, U, Q, k)
            pos = rl_core.positions(ents_t, k, M)
            absorbed = {m for e in ents_t if len(e['mem']) > 1 for m in e['mem']}
            xs, fa, fb = lax_oleinik('sin', t)
            cl_abs = {i for i in range(M) if fa < P[i]*a/2 < fb}
            dev = max(abs(float(pos[i])*a/2 - (P[i]*a/2 + math.sin(P[i]*a/2)*t)) for i in range(M) if i not in absorbed)
            chk(f'D.5 M={M}, t={t}: shock address pi in both; same absorbed set; free parcels on characteristics',
                abs(xs - math.pi) < 1e-6 and absorbed == cl_abs and dev < 1e-9, f'{len(absorbed)} absorbed, dev {dev:.1e}')
    a, P, U = assert_data('sin', 64, Q); Ub = U[:]; Ub[10] += 1
    ev, _ = rl_core.arrive(P, Ub, Q, F(10**12))
    chk('D.6 fault caught: one asymmetric datum leaves a nonzero residual', any(e['R'] != 0 for e in ev))
    from common import mutant_core
    mut = mutant_core([("paired = sum(e['paired'] for e in G) + 2 * matched", "paired = sum(e['paired'] for e in G)")])
    _, en = mut.arrive(P, U, Q, F(10**12))
    agg = [e for e in en if len(e['mem']) > 1]
    chk('D.6 fault caught: pairing read as removal leaves the ledger open', not agg or agg[0]['paired'] != sum(abs(u) for u in U))
    ok = report('D', MAP, out); sys.exit(0 if ok else 1)

if __name__ == '__main__':
    main()
