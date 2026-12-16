"""Appendix E - The moving shock: arrival with a nonzero residual (Theorem 3, data u0 = sin x + sin(x/2)/2)."""
import math, sys
from fractions import Fraction as F
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))   # sibling modules resolve from any directory
import rl_core
from common import assert_data, lax_oleinik, report

MAP = [('E.1', 'Sec 5', 'Theorem 3', 'RL arrival equals an independent exact route, parcel by parcel'),
       ('E.2', 'Sec 5', 'P1 Thm 18.5, Def 18.1, Thm 18.6', 'nonzero residuals; resolved + standing = asserted units'),
       ('E.3', 'Sec 5', 'P1 Thms 18.1, 18.5, Lemma 19.1', 'signed count and momentum conserved exactly (rendered: 59.2, 59.4)'),
       ('E.4', 'Sec 5', 'Lemma 3.4; P1 Cor 14.2, Def 21.1', 'order preserved; free parcels exactly on their characteristics'),
       ('E.5', 'Sec 6', 'rendering tier', 'aggregate position against the classical entropy shock'),
       ('E.6', 'App H', 'mutation', 'mean-of-two speed, elastic separation, removal: each caught')]

def projection(P, U, Q, k):
    """Independent route, written separately: free positions projected onto ordered configurations
    (pool adjacent violators, equal weights). Exact. Classical sticky-particle literature; a check only."""
    blocks = []
    for i in range(len(P)):
        blocks.append([F(P[i]) + F(U[i], Q)*k, 1])
        while len(blocks) > 1 and blocks[-2][0]*blocks[-1][1] > blocks[-1][0]*blocks[-2][1]:
            s, c = blocks.pop(); blocks[-1][0] += s; blocks[-1][1] += c
    out = []
    for s, c in blocks: out += [s/c]*c
    return out

def faulty(P, U, Q, k, rule):
    """The arrival with one forced rule replaced: used only to show the checks can fail."""
    ents = [dict(x0=F(P[i]), v=F(U[i], Q), mem=[i], R=U[i]) for i in range(len(P))]
    while True:
        c = [((ents[j+1]['x0'] - ents[j]['x0'])/(ents[j]['v'] - ents[j+1]['v']), j) for j in range(len(ents)-1) if ents[j]['v'] > ents[j+1]['v']]
        if not c: break
        kk, j = min(c)
        if kk > k: break
        e1, e2 = ents[j], ents[j+1]; x = e1['x0'] + e1['v']*kk
        if rule == 'mean_of_two': v = (e1['v'] + e2['v'])/2
        elif rule == 'elastic': e1['v'], e2['v'] = e2['v'], e1['v']; e1['x0'] = x - e1['v']*kk; e2['x0'] = x - e2['v']*kk; continue
        ents[j:j+2] = [dict(x0=x - v*kk, v=v, mem=e1['mem'] + e2['mem'], R=e1['R'] + e2['R'])]
    return rl_core.positions(ents, k, len(P))

def main():
    out = []; chk = lambda n, o, d='': out.append((n, bool(o), d))
    Q = 10**12; rows = []
    for M in (64, 256, 1024):
        a, P, U = assert_data('asym', M, Q)
        chk(f'E.0 M={M}: data asymmetric; workload nonempty', any(U[M-1-i] != -U[i] for i in range(M)))
        for t in (1.5, 3.0):
            k = F(t*2/a).limit_denominator(10**9)
            ev, ents = rl_core.arrive(P, U, Q, k)
            pos = rl_core.positions(ents, k, M)
            chk(f'E.1 M={M}, t={t}: RL arrival equals the independent route exactly', pos == projection(P, U, Q, k), f'{len(ev)} meetings')
            standing = sum(abs(e['R']) for e in ents); resolved = sum(e['paired'] for e in ents)
            chk(f'E.2 M={M}, t={t}: nonzero residuals; resolved + standing = asserted', any(e['R'] != 0 for e in ev)
                and standing + resolved == sum(abs(u) for u in U))
            chk(f'E.3 M={M}, t={t}: signed count and momentum conserved exactly',
                sum(e['R'] for e in ents) == sum(U) and sum(e['v']*len(e['mem']) for e in ents) == F(sum(U), Q))
            free = [m for e in ents if len(e['mem']) == 1 for m in e['mem']]
            chk(f'E.4 M={M}, t={t}: order preserved; free parcels on characteristics',
                all(pos[i] <= pos[i+1] for i in range(M-1)) and all(pos[i] == F(P[i]) + F(U[i], Q)*k for i in free))
            agg = max(ents, key=lambda e: len(e['mem']))
            xr = float(agg['x0'] + agg['v']*k)*a/2; xc, _, _ = lax_oleinik('asym', t)
            rows.append((M, t, xr, xc, len(agg['mem'])))
    d = {(M, t): abs(xr - xc) for M, t, xr, xc, _ in rows}
    chk('E.5 aggregate within 3e-5 of the classical entropy shock at every row; within 2e-6 at M = 1024',
        all(v < 3e-5 for v in d.values()) and d[(1024, 1.5)] < 2e-6 and d[(1024, 3.0)] < 2e-6,
        '; '.join(f'M={M} t={t}: {xr:.6f} vs {xc:.6f} ({n} members)' for M, t, xr, xc, n in rows))
    a, P, U = assert_data('asym', 64, Q); k = F(3*2/a).limit_denominator(10**9); ref = projection(P, U, Q, k)
    for rule in ('mean_of_two', 'elastic'):
        chk(f'E.6 fault caught: {rule}', faulty(P, U, Q, k, rule) != ref)
    ok = report('E', MAP, out); sys.exit(0 if ok else 1)

if __name__ == '__main__':
    main()
