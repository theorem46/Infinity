"""Appendix G - Side by side with the classical solvers.
Every method resolves the same asserted contents (M parcels / cells, data asserted at resolution Q, rendered as
U/Q for the float methods). Gate: no cost is compared until every method returns the shock position within
2 dx of the entropy reference. Costs are counted by each method as it runs, in two conventions: RAM operations
(Cook-Reckhow) and word operations (16-digit words; every float operation is one word operation; every exact
rational operation is charged 8 w^2 word operations, w = words in its largest integer - a deliberate overcharge).
RL is charged for reading the final addresses from the boundary (Theorem 4): parcels that meet stand as one content
(Lemma 5.2: P1 Defs 18.1, 19.1, 26.1; Thm 18.5; Lemma 19.1), contents stand in the order of their position counts
(Lemma 3.4), and every configuration resides with a unique address (P1 Cor 14.2, Thms 15.1, 15.3). The address of an
aggregate at stage k is the sum of its members' free addresses over n. The stage-by-stage arrival
(rl_events) is run as an independent verification route and is not charged: that traversal need not occur.
What is charged: every operation the reading performs, and nothing else. No intermediate stage is formed, so none
is charged; the reading's charge is bounded by 15M - 7 at any stage (Table G4 reads far out to show it).
The classical sticky-particle model (methods.sticky_particles) is run twice: in floats, as in classical practice,
and on exact rationals, charged in the same two conventions; on exact rationals it must return the RL reading exactly.
methods.py is certified to import no RL module. Elapsed seconds recorded, no verdict on them."""
import ast, heapq, math, os, sys, time
from fractions import Fraction as F
import os as _os, sys as _sys; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))   # sibling modules resolve from any directory
import methods, rl_core
from common import assert_data, DATA

def rl_events(P, U, Q, k_end, ops):
    """RL arrival with local recomputation (heap of meeting stages); counts RAM operations.
    Must return exactly the configuration rl_core.arrive returns."""
    M = len(P)
    x0 = [F(p) for p in P]; v = [F(u, Q) for u in U]; R = list(U); mem = [[i] for i in range(M)]
    alive = [True]*M; nxt = list(range(1, M)) + [None]; prv = [None] + list(range(M - 1)); ver = [0]*M
    paired = [0]*M; ops.n += 4*M
    heap = []
    def push(j):
        k2 = nxt[j]; ops.n += 2
        if k2 is not None and v[j] > v[k2]:
            ops.n += 4
            heapq.heappush(heap, ((x0[k2] - x0[j])/(v[j] - v[k2]), j, ver[j], ver[k2]))
            ops.n += max(1, int(math.log2(len(heap) + 1)))
    for j in range(M - 1): push(j)
    events = 0
    while heap:
        k, j, vj, vk = heapq.heappop(heap); ops.n += max(1, int(math.log2(len(heap) + 1)))
        if k > k_end: break
        k2 = nxt[j]; ops.n += 3
        if not alive[j] or k2 is None or ver[j] != vj or ver[k2] != vk: continue
        x = x0[j] + v[j]*k; Rn = R[j] + R[k2]; n = len(mem[j]) + len(mem[k2]); ops.n += 6
        matched = min(max(R[j], 0) + max(R[k2], 0), -min(R[j], 0) - min(R[k2], 0)); ops.n += 6
        v[j] = F(Rn, Q*n); x0[j] = x - v[j]*k; R[j] = Rn; mem[j] += mem[k2]; ops.n += 7
        paired[j] += paired[k2] + 2*matched; ops.n += 3
        alive[k2] = False; nxt[j] = nxt[k2]; ops.n += 2
        if nxt[j] is not None: prv[nxt[j]] = j
        ver[j] += 1; events += 1; ops.n += 2
        push(j)
        if prv[j] is not None: push(prv[j])
    pos = [None]*M
    for j in range(M):
        if alive[j]:
            for m in mem[j]: pos[m] = x0[j] + v[j]*k_end; ops.n += 2
    ents = [dict(mem=mem[j], v=v[j], x0=x0[j], R=R[j], paired=paired[j]) for j in range(M) if alive[j]]
    return pos, ents, events

def digits(n):
    return max(1, int(abs(n).bit_length()*0.30103) + 1)

def rl_read(P, U, Q, k, ops):
    """The final addresses read from the boundary. ops: [RAM, word ops, largest integer in digits, optional: most
    blocks held at once]. Every operation the reading performs is charged. It forms no meeting stage and no
    configuration of any earlier stage: one pass over the parcels, from the boundary counts and the stage alone.
    Each parcel enters once and each composition removes one block, so the charge is at most 15M - 7 operations
    at any stage. The blocks are working memory, released when the addresses are read; nothing else is kept."""
    def charge(*xs):
        d = max(max(digits(x.numerator), digits(x.denominator)) for x in xs)
        w = -(-d//16); ops[0] += 1; ops[1] += 8*w*w; ops[2] = max(ops[2], d)
    blocks = []
    for i in range(len(P)):
        f = F(U[i], Q)*k; charge(f); s = F(P[i]) + f; charge(s); blocks.append([s, 1]); ops[0] += 1; ops[1] += 1
        if len(ops) > 3: ops[3] = max(ops[3], len(blocks))
        while len(blocks) > 1:
            l, r = blocks[-2], blocks[-1]; lhs = l[0]*r[1]; rhs = r[0]*l[1]; charge(lhs, rhs); charge(lhs, rhs); charge(lhs, rhs)
            if not lhs > rhs: break
            sm, c = blocks.pop(); blocks[-1][0] += sm; charge(blocks[-1][0]); blocks[-1][1] += c; ops[0] += 3; ops[1] += 3
    out = []
    for sm, c in blocks:
        x = sm/c; charge(x); out += [x]*c; ops[0] += c; ops[1] += c
    return out

def certify_methods(path):
    tree = ast.parse(open(path).read())
    imps = {a.name.split('.')[0] for n in ast.walk(tree) if isinstance(n, ast.Import) for a in n.names} | \
           {n.module.split('.')[0] for n in ast.walk(tree) if isinstance(n, ast.ImportFrom) and n.module}
    return imps <= {'heapq', 'math'}, imps                     # standard library only; no RL module

def main():
    out = []; chk = lambda n, o, d='': out.append((n, bool(o), d))
    here = os.path.dirname(os.path.abspath(__file__))
    ok_imp, imps = certify_methods(os.path.join(here, 'methods.py'))
    chk('methods.py imports no RL module (syntax tree): imports ' + ', '.join(sorted(imps)), ok_imp)
    Q = 10**12; table = []; costs = []; sticky = []; closer = True; bounded = True
    for kind in ('sin', 'asym'):
        for M in (256, 1024):
            for t in (1.5, 3.0):
                a, P, U = assert_data(kind, M, Q); dx = a; xs = [(2*i + 1)*a/2 for i in range(M)]
                u0 = [u/Q for u in U]; U0 = DATA[kind][1]
                xref = methods.lax_oleinik(U0, t)
                rows = []
                for name, fn in (('Godunov (exact Riemann)', methods.godunov), ('Lax-Friedrichs', methods.lax_friedrichs),
                                 ('MUSCL-minmod, SSP-RK2', methods.muscl)):
                    t0 = time.time(); u, ops, ch = fn(u0, dx, t); el = time.time() - t0
                    xsh, w = methods.shock_from_field(xs, u)
                    drift = abs(math.fsum(u) - math.fsum(u0))*dx
                    E0 = 0.5*math.fsum(v*v for v in u0)*dx; E1 = 0.5*math.fsum(v*v for v in u)*dx
                    rows.append((name, xsh, w, ops, drift, E0 - E1, ', '.join(f'{k}={v}' for k, v in ch.items() if k != 'steps'),
                                 ch['steps'], 'no (smeared over cells)', 'no', el))
                if M == 256:
                    t0 = time.time(); u, ops, ch = methods.hopf_cole(U0, xs, t); el = time.time() - t0
                    xsh, w = methods.shock_from_field(xs, u)
                    rows.append(('Vanishing viscosity (Hopf-Cole)', xsh, w, ops, float('nan'), float('nan'),
                                 f'nu={ch["nu"]}, quadrature={ch["quadrature_points"]}', 1, 'no (viscous layer)', 'no', el))
                k = F(t*2/a).limit_denominator(10**9)
                ops = methods.Ops(); t0 = time.time(); pos, ents, nev = rl_events(P, U, Q, k, ops); el = time.time() - t0
                ref_ev, ref_ents = rl_core.arrive(P, U, Q, k)
                chk(f'{kind} M={M} t={t}: instrumented RL equals rl_core exactly', pos == rl_core.positions(ref_ents, k, M))
                agg = max(ents, key=lambda e: len(e['mem']))
                xrl = float(agg['x0'] + agg['v']*k)*a/2
                ledger = sum(e['paired'] for e in ents) + sum(abs(e['R']) for e in ents) == sum(abs(u) for u in U)
                mom = sum(e['v']*len(e['mem']) for e in ents) == F(sum(U), Q)
                rops = [0, 0, 0, 0]; t0 = time.time(); rpos = rl_read(P, U, Q, k, rops); el = time.time() - t0
                bounded &= rops[0] <= 15*M - 7 and rops[3] <= M
                chk(f'{kind} M={M} t={t}: the addresses read from the boundary equal the full arrival exactly', rpos == pos)
                t0 = time.time(); spos, sv, scl, sops, shits = methods.sticky_particles(xs, u0, t); el_s = time.time() - t0
                big = max(scl, key=len)
                rows.append(('Sticky particles (classical model)', spos[big[0]], 0, sops, abs(math.fsum(sv) - math.fsum(u0))*dx, float('nan'),
                             'floats; postulated: free motion, sticking, mass and momentum kept', f'{shits} collisions', 'no (float)', 'no', el_s))
                ex = [0, 0, 0]                                                      # exact operations, their word charge, largest digits
                def note(*vals):
                    d = max(max(digits(x.numerator), digits(x.denominator)) for x in vals)
                    w = -(-d//16); ex[0] += 1; ex[1] += 8*w*w; ex[2] = max(ex[2], d)
                epos, ev_, ecl, eops, ehits = methods.sticky_particles([F(q) for q in P], [F(u, Q) for u in U], k, note)
                chk(f'{kind} M={M} t={t}: the classical sticky-particle model on exact rationals returns the RL reading exactly', epos == rpos)
                sticky.append((kind, M, t, sops, eops, eops - ex[0] + ex[1], ex[2]))
                lcd = 1
                for e in ref_ev: lcd = lcd*e['k'].denominator//math.gcd(lcd, e['k'].denominator)
                Umax = max(abs(u) for u in U); bound = digits(M*(2*M*k.denominator*Q + Umax*k.numerator)) + 1
                fin = max(max(digits(x.numerator), digits(x.denominator)) for x in rpos)
                work = digits(M*M*(2*M*k.denominator*Q + Umax*k.numerator)) + 1
                chk(f'{kind} M={M} t={t}: every number the reading forms on the way is within M times the same bound', rops[2] <= work,
                    f'largest formed {rops[2]} digits, bound {work}')
                chk(f'{kind} M={M} t={t}: final address size bounded by the boundary inputs alone', fin <= bound,
                    f'largest {fin} digits, boundary bound {bound}; stage path {digits(lcd)} digits over {nev} meetings')
                costs.append((kind, M, t, rops, fin, digits(lcd), nev, rows))
                rows.append(('RL (read from the boundary)', xrl, 0, rops[0], 0.0 if mom else float('nan'), 'resolved units on ledger' if ledger else 'OPEN',
                             f'none beyond the assertion (M={M}, Q=1e12)', f'{nev} meetings', f'yes ({float(agg["v"]):+.6f})', 'yes', el))
                gate = all(r[1] is not None and abs(r[1] - xref) <= 2*dx for r in rows)
                chk(f'{kind} M={M} t={t}: gate - every method within 2 dx of the entropy shock', gate,
                    '; '.join(f'{r[0].split(" ")[0]} {r[1] - xref:+.1e}' for r in rows))
                table.append((kind, M, t, xref, dx, rows, gate))
                if kind == 'asym':
                    closer &= all(abs(xrl - xref) < abs(r[1] - xref) for r in rows if r[0].startswith(('Godunov', 'Lax', 'MUSCL', 'Vanishing')))
                chk(f'{kind} M={M} t={t}: RL conserves momentum exactly and closes its ledger', mom and ledger)
    print('Table G1 - side by side (costs shown only where the gate passed)')
    for kind, M, t, xref, dx, rows, gate in table:
        print(f'\n  data={kind}  M={M}  t={t}  entropy shock {xref:.6f}  dx={dx:.4f}')
        print(f'  {"method":32s} {"shock err":>10s} {"width":>6s} {"RAM ops":>12s} {"mass drift":>10s} {"energy lost":>12s}  steps/meetings | shock velocity | ledger | choices')
        for name, xsh, w, ops, drift, de, ch, st, vel, led, el in rows:
            c = f'{ops:12,d}' if gate else '    withheld'
            dstr = f'{drift:10.1e}' if isinstance(drift, float) and not math.isnan(drift) else '       n/a'
            estr = f'{de:12.3e}' if isinstance(de, float) and not math.isnan(de) else (f'{de:>12s}' if isinstance(de, str) else '         n/a')
            print(f'  {name:32s} {xsh - xref:+10.1e} {w:6d} {c}  {dstr} {estr}  {st} | {vel} | {led} | {el:.2f}s | {ch}')
    print('\nTable G2 - the cost of the answer in both conventions (RL charged for reading the final addresses;')
    print('  the stage-by-stage traversal is a verification route and is not charged)')
    print(f'  {"data":5s} {"M":>5s} {"t":>4s} {"method":28s} {"RAM ops":>12s} {"word ops":>12s} {"largest number":>15s} {"exact":>6s} {"RAM ratio":>10s} {"word ratio":>11s}')
    below = True
    for kind, M, t, rops, fin, lcdd, nev, rows in costs:
        for name, xsh, w, ops_, *_ in rows:
            if name.startswith(('RL', 'Vanishing', 'Sticky')): continue
            r1, r2 = ops_/rops[0], ops_/rops[1]; below &= r1 > 1 and r2 > 1
            print(f'  {kind:5s} {M:5d} {t:4.1f} {name:28s} {ops_:12,d} {ops_:12,d} {"16 digits":>15s} {"no":>6s} {r1:9.0f}x {r2:10.1f}x')
        print(f'  {kind:5s} {M:5d} {t:4.1f} {"RL (read from the boundary)":28s} {rops[0]:12,d} {rops[1]:12,d} {f"{rops[2]} digits":>15s} {"yes":>6s}'
              f'   (stage path {lcdd} digits, {nev} meetings: not carried)')
    chk('RL reading costs less than every classical scheme at every row, in RAM and in word operations', below)
    chk('measured against the entropy reference, the RL reading is closer than every grid scheme and the viscous solution at every asymmetric row', closer)
    print('\nTable G3 - the classical sticky-particle model (a finite construction) against the RL reading')
    print(f'  {"data":5s} {"M":>5s} {"t":>4s} {"sticky, floats: RAM":>20s} {"sticky, exact: RAM":>19s} {"word ops":>12s} {"digits":>7s} | {"RL reading: RAM":>16s} {"word ops":>10s} {"RAM ratio":>10s} {"word ratio":>11s}')
    same_kind = True
    for (kind, M, t, sops, eops, ewords, edig), (_, _, _, rops, *_r) in zip(sticky, costs):
        same_kind &= rops[0] <= sops and rops[0] <= eops and rops[1] <= ewords
        print(f'  {kind:5s} {M:5d} {t:4.1f} {sops:20,d} {eops:19,d} {ewords:12,d} {edig:7d} | {rops[0]:16,d} {rops[1]:10,d} {eops/rops[0]:9.1f}x {ewords/rops[1]:10.1f}x')
    chk('RL reading costs no more than the classical sticky-particle model: RAM operations at every row, word operations at the same exact resolution', same_kind)
    print('\nTable G4 - the reading far out (asymmetric data, M = 1024): no intermediate stage is formed or charged')
    print(f'  {"t":>6s} {"meetings passed over":>21s} {"RAM ops":>9s} {"bound 15M-7":>12s} {"blocks held":>12s} {"largest number":>15s} {"Thm 4(iii) bound":>17s} | steps a grid scheme must take (CFL 0.5)')
    M = 1024; a, P, U = assert_data('asym', M, Q); umax = max(abs(u) for u in U)/Q; far = True; flat = []
    for t in (3.0, 6.0, 60.0, 600.0):
        k = F(t*2/a).limit_denominator(10**9); rops = [0, 0, 0, 0]; rpos = rl_read(P, U, Q, k, rops)
        ref_ev, ref_ents = rl_core.arrive(P, U, Q, k)
        bnd = digits(M*(2*M*k.denominator*Q + max(abs(u) for u in U)*k.numerator)) + 1
        fin = max(max(digits(x.numerator), digits(x.denominator)) for x in rpos)
        far &= rpos == rl_core.positions(ref_ents, k, M) and rops[0] <= 15*M - 7 and rops[3] <= M and fin <= bnd
        flat.append(rops[0])
        print(f'  {t:6.1f} {len(ref_ev):21d} {rops[0]:9,d} {15*M - 7:12,d} {rops[3]:12d} {f"{fin} digits":>15s} {f"{bnd} digits":>17s} | {methods._steps(t, a, umax, 0.5)[0]:,d}')
    chk('the reading is charged at most 15M - 7 operations and holds at most M blocks at every row of Tables G1-G2', bounded)
    chk('far out (t = 3 to 600) the reading equals the arrival exactly, stays within 15M - 7 operations, M blocks and the Theorem 4(iii) bound', far,
        f'RAM operations {min(flat):,d} to {max(flat):,d} while the stage grows 200-fold')
    for nme, ok, d in out: print(('[PASS] ' if ok else '[FAIL] ') + nme + (f'  ({d})' if d else ''))
    n = sum(o for _, o, _ in out); print(f'{n}/{len(out)} checks pass')
    sys.exit(0 if n == len(out) else 1)

if __name__ == '__main__':
    main()
