"""RL arrival core: counts and ratios only (P1 Sections 9, 18-21). No float, no math module, no limit.
Rules (forced, cited in the paper): meeting at one address = relational sum (P1 Def 18.1, Prop 4.1);
opposite-matched units resolve, nothing removed (Thm 18.5); same-orientation units accumulate (Thm 18.6(i));
the sum persists (Prop 14.1); signed count = members' sum (Thms 18.1, 18.5); counts tree-invariant (Lemma 19.1);
a parcel stands at P + kU/Q, its displacement per stage a datum fixed at genesis (Defs 18.2, 21.1; Thm 21.3;
Cor 14.2; Thm 15.1); parcels that meet stand as one content, the aggregate (Defs 18.1, 19.1), with one position
(Def 26.1), so its displacement is the uniform mode of its connected constitution, the invariant sector of the forced
operator (Thms 24.4, 26.2, 39.1; P3 Thm 7.4), carrying its R unpaired units: R/(nQ) on each of its n members
(Def 21.1; Thm 18.5; Lemma 19.1); opposite-oriented units are conjugate-matched at the meeting address (P4 Thm 7.3;
Thm 18.5), whose solved state stands with the assertion (P5 Thm 10.1).
Rendered correspondences only, never dependencies: P1 Thms 59.1, 59.2, 59.4."""
from fractions import Fraction

def arrive(P, U, Q, k_end):
    """P: position counts; U: signed unit counts; Q: asserted resolution; k_end: stage (Fraction).
    Returns (events, entities). Each entity: x0 (position at stage 0, extrapolated), v (per stage),
    mem (member indices), R (signed count), paired (resolved units)."""
    ents = [dict(x0=Fraction(P[i]), v=Fraction(U[i], Q), mem=[i], R=U[i], paired=0) for i in range(len(P))]
    events = []
    while True:
        cands = []
        for j in range(len(ents) - 1):
            e1, e2 = ents[j], ents[j + 1]
            if e1['v'] > e2['v']:
                cands.append(((e2['x0'] - e1['x0']) / (e1['v'] - e2['v']), j))
        if not cands:
            break
        k = min(c[0] for c in cands)
        if k > k_end:
            break
        js = sorted(j for kk, j in cands if kk == k)
        groups = []
        for j in js:
            if groups and groups[-1][-1] == j:
                groups[-1].append(j + 1)
            else:
                groups.append([j, j + 1])
        for g in reversed(groups):
            G = [ents[i] for i in g]
            x = G[0]['x0'] + G[0]['v'] * k
            pos = sum(e['R'] for e in G if e['R'] > 0)
            neg = -sum(e['R'] for e in G if e['R'] < 0)
            matched = min(pos, neg)
            R = pos - neg
            mem = [m for e in G for m in e['mem']]
            v = Fraction(R, Q * len(mem))
            paired = sum(e['paired'] for e in G) + 2 * matched
            events.append(dict(k=k, x=x, n=len(mem), R=R, matched=matched,
                               parts=[(e['R'], list(e['mem'])) for e in G]))
            ents[g[0]:g[-1] + 1] = [dict(x0=x - v * k, v=v, mem=mem, R=R, paired=paired)]
    return events, ents

def positions(ents, k, M):
    pos = [None] * M
    for e in ents:
        for m in e['mem']:
            pos[m] = e['x0'] + e['v'] * k
    return pos
