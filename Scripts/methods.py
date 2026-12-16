"""Classical resolutions of Burgers' equation, written from their own literature (Appendices G and K).
This module imports no Relational Lysis module. Standard library only.
Operation convention (RAM, Cook-Reckhow): one operation per addition, subtraction, multiplication, division,
comparison, array read or array write. Each method counts its own operations as it runs.
Held ends: ghost values u = 0 beyond both ends."""
import heapq, math

def f(u): return 0.5*u*u

class Ops:
    def __init__(self): self.n = 0

def _gflux(uL, uR, ops):
    """Exact Riemann solver flux (Godunov 1959); the sonic/rarefaction branch is the entropy selection."""
    ops.n += 1
    if uL > uR:
        ops.n += 3 + 2
        s = 0.5*(uL + uR)
        return f(uL) if s > 0 else f(uR)
    ops.n += 1
    if uL >= 0: ops.n += 2; return f(uL)
    ops.n += 1
    if uR <= 0: ops.n += 2; return f(uR)
    return 0.0

def _steps(t, dx, umax, cfl):
    dt = cfl*dx/umax; n = int(math.ceil(t/dt - 1e-12)); return n, t/n

def godunov(u0, dx, t, cfl=0.5):
    ops = Ops(); u = list(u0); N = len(u); n, dt = _steps(t, dx, max(abs(v) for v in u0), cfl); lam = dt/dx
    for _ in range(n):
        ue = [0.0] + u + [0.0]; ops.n += N + 2
        F = [_gflux(ue[i], ue[i+1], ops) for i in range(N + 1)]; ops.n += 2*(N + 1)
        u = [u[i] - lam*(F[i+1] - F[i]) for i in range(N)]; ops.n += 6*N
    return u, ops.n, dict(CFL=cfl, flux='exact Riemann (entropy branch)', steps=n)

def lax_friedrichs(u0, dx, t, cfl=0.5):
    ops = Ops(); u = list(u0); N = len(u); n, dt = _steps(t, dx, max(abs(v) for v in u0), cfl); lam = dt/dx
    for _ in range(n):
        ue = [0.0] + u + [0.0]; ops.n += N + 2
        u = [0.5*(ue[i] + ue[i+2]) - 0.5*lam*(f(ue[i+2]) - f(ue[i])) for i in range(N)]; ops.n += 14*N
    return u, ops.n, dict(CFL=cfl, flux='Lax-Friedrichs (numerical viscosity dx^2/2dt)', steps=n)

def _minmod(a, b, ops):
    ops.n += 2
    if a*b <= 0: return 0.0
    ops.n += 1
    return a if abs(a) < abs(b) else b

def _rusanov(uL, uR, ops):
    ops.n += 9
    return 0.5*(f(uL) + f(uR)) - 0.5*max(abs(uL), abs(uR))*(uR - uL)

def _muscl_rhs(u, dx, ops):
    N = len(u); ue = [0.0, 0.0] + u + [0.0, 0.0]; ops.n += N + 4
    sl = [_minmod(ue[i+1] - ue[i], ue[i+2] - ue[i+1], ops) for i in range(N + 2)]; ops.n += 4*(N + 2)
    F = []
    for i in range(N + 1):
        uL = ue[i+1] + 0.5*sl[i]; uR = ue[i+2] - 0.5*sl[i+1]; ops.n += 8
        F.append(_rusanov(uL, uR, ops))
    ops.n += 4*N
    return [-(F[i+1] - F[i])/dx for i in range(N)]

def muscl(u0, dx, t, cfl=0.4):
    ops = Ops(); u = list(u0); N = len(u); n, dt = _steps(t, dx, max(abs(v) for v in u0), cfl)
    for _ in range(n):                                       # SSP-RK2 (Shu-Osher)
        k1 = _muscl_rhs(u, dx, ops); u1 = [u[i] + dt*k1[i] for i in range(N)]; ops.n += 4*N
        k2 = _muscl_rhs(u1, dx, ops); u = [0.5*(u[i] + u1[i] + dt*k2[i]) for i in range(N)]; ops.n += 6*N
    return u, ops.n, dict(CFL=cfl, limiter='minmod', flux='Rusanov', integrator='SSP-RK2', steps=n)

def hopf_cole(U0, xs, t, nu=1e-2, n=8000, lo=-1.0, hi=2*math.pi + 1.0):
    """Exact viscous Burgers solution u_t + u u_x = nu u_xx (Hopf 1950, Cole 1951) by quadrature;
    the entropy solution is its limit nu -> 0. U0 is the primitive of the data (constant beyond the held ends)."""
    ops = Ops(); dy = (hi - lo)/(n - 1); ys = [lo + i*dy for i in range(n)]
    Uy = [U0(min(max(y, 0.0), 2*math.pi)) for y in ys]
    out = []
    for x in xs:
        G = [Uy[i] + (x - ys[i])**2/(2*t) for i in range(n)]; ops.n += 6*n
        g0 = min(G); ops.n += n
        w = [math.exp(-(g - g0)/(2*nu)) for g in G]; ops.n += 5*n
        num = math.fsum(w[i]*(x - ys[i]) for i in range(n)); den = math.fsum(w); ops.n += 5*n
        out.append(num/(t*den)); ops.n += 2
    return out, ops.n, dict(nu=nu, quadrature_points=n)

def lax_oleinik(U0, t, n=20001):
    """Classical entropy solution (Lax 1957, Oleinik 1957): shock where the minimising foot jumps."""
    ys = [2*math.pi*i/(n - 1) for i in range(n)]; Uy = [U0(y) for y in ys]
    foot = lambda x: min(zip((u + (x - y)**2/(2*t) for u, y in zip(Uy, ys)), ys))[1]
    xs = [2*math.pi*i/800 for i in range(801)]; prev = foot(xs[0]); lo = hi = None
    for x in xs[1:]:
        fx = foot(x)
        if fx - prev > 0.05: lo, hi = x - xs[1], x; break
        prev = fx
    for _ in range(50):
        mid = (lo + hi)/2
        if foot(mid) - foot(lo) > 0.05: hi = mid
        else: lo = mid
    return (lo + hi)/2

def shock_from_field(xs, u):
    """Shock position from a field: the steepest descent, located where u crosses the mean of the states
    six cells either side (linear interpolation). Width: cells strictly inside the 10-90% band."""
    N = len(u); i = min(range(N - 1), key=lambda j: u[j+1] - u[j])
    a, b = max(i - 6, 0), min(i + 7, N - 1); uL, uR = u[a], u[b]; m = 0.5*(uL + uR)
    xs_ = None
    for j in range(a, b):
        if (u[j] - m)*(u[j+1] - m) <= 0 and u[j] != u[j+1]:
            xs_ = xs[j] + (m - u[j])*(xs[j+1] - xs[j])/(u[j+1] - u[j]); break
    d = uL - uR; width = sum(1 for j in range(a, b + 1) if uR + 0.1*d < u[j] < uL - 0.1*d)
    return xs_, width

def sticky_particles(x, v, t, exact=None):
    """Classical sticky-particle dynamics (E, Rykov, Sinai 1996; Brenier, Grenier 1998), event-driven.
    The model postulates three rules: particles of equal mass move freely; particles that touch stick; a cluster
    keeps the total mass and the total momentum of its particles. Written for any number type: floats in classical
    practice, exact rationals when handed them. Every arithmetic operation or comparison on the values is one
    operation; exact(*values) is called once for each, so that a caller can charge exact arithmetic.
    Returns (positions at t, velocities at t, clusters as lists of particle indices, operations, collisions)."""
    ops = Ops(); N = len(x); note = exact or (lambda *a: None)
    def op(*vals): ops.n += 1; note(*vals)
    x0 = list(x); vel = list(v); mass = [1]*N; mem = [[i] for i in range(N)]; ops.n += 4*N
    alive = [True]*N; nxt = list(range(1, N)) + [None]; prv = [None] + list(range(N - 1)); ver = [0]*N
    heap = []
    def sift(tc):
        for _ in range(max(1, int(math.log2(len(heap) + 1)))): op(tc)          # comparisons inside the queue
    def push(j):
        k2 = nxt[j]; ops.n += 1
        if k2 is None: return
        op(vel[j], vel[k2])
        if vel[j] > vel[k2]:
            dx = x0[k2] - x0[j]; op(dx); dv = vel[j] - vel[k2]; op(dv); tc = dx/dv; op(tc)
            heapq.heappush(heap, (tc, j, ver[j], ver[k2])); sift(tc)
    for j in range(N - 1): push(j)
    hits = 0
    while heap:
        tc, j, vj, vk = heapq.heappop(heap); sift(tc)
        op(tc, t)
        if tc > t: break
        k2 = nxt[j]; ops.n += 3
        if not alive[j] or k2 is None or ver[j] != vj or ver[k2] != vk: continue
        d = vel[j]*tc; op(d); xc = x0[j] + d; op(xc)
        m = mass[j] + mass[k2]; ops.n += 1
        pj = mass[j]*vel[j]; op(pj); pk = mass[k2]*vel[k2]; op(pk); p = pj + pk; op(p)   # mass and momentum kept
        vel[j] = p/m; op(vel[j]); d = vel[j]*tc; op(d); x0[j] = xc - d; op(x0[j])
        mass[j] = m; mem[j] += mem[k2]; alive[k2] = False; nxt[j] = nxt[k2]; ops.n += 4
        if nxt[j] is not None: prv[nxt[j]] = j
        ver[j] += 1; hits += 1; ops.n += 2
        push(j)
        if prv[j] is not None: push(prv[j])
    pos = [None]*N; out_v = [None]*N; clusters = []
    for j in range(N):
        if alive[j]:
            d = vel[j]*t; op(d); xj = x0[j] + d; op(xj); clusters.append(mem[j])
            for i in mem[j]: pos[i] = xj; out_v[i] = vel[j]; ops.n += 2
    return pos, out_v, clusters, ops.n, hits
