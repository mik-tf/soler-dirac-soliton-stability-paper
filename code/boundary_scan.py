#!/usr/bin/env python3
"""Search for counterexamples at the edges of the hypotheses.

Usage: python3 boundary_scan.py <results dir> [fault]      (three to four minutes, 12 processes)

For every theorem, proposition and lemma of the paper this evaluates the
statement at points on, or just inside, the edges of its hypotheses, in 22-digit
arithmetic with the independent integrator of mpcheck.py. It is a test and not a
proof. The output is deterministic; its last line gives the number of points and
of counterexamples, and the exit code is 1 if there is one.
`fault` moves the turning point used as the expectation to eps = 0.05; the scan
must then report counterexamples.
"""
import re
import sys
from multiprocessing import Pool
import mpcheck as mc
from mpmath import mp, mpf, mpc
mp.dps = 22
mc.K, mc.XE = 30, mpf(20)
K, X, XE = mc.K, mpf(9), mc.XE
I = mpc(0, 1)
FAULT = "fault" in sys.argv[2:]
CLO, CHI = mpf(0.033039093017578125), mpf(0.033136367797851563)
if FAULT:
    CLO = CHI = mpf("0.05")
EPS1, NINTH, END = mpf(2472)/65536, mpf(1)/9, mpf("0.1116943359375")
read = lambda f: open(f"{sys.argv[1]}/{f}.txt").read()


def cells():
    out = []
    pat = r"cell +\d+ +eps (\S+) \+- (\S+) +A (\S+) +r_A (\S+) +r_B (\S+) +q \S+ +N (\S+) +err (\S+) +sup (\S+)"
    for w in re.findall(pat, read("profile")):
        out.append([mpf(s) for s in w])
    assert len(out) == 34
    return out


def guess(e):
    """five-point interpolation of (A, B) in the points transcript"""
    pts = []
    for line in read("points").splitlines():
        w = line.split()
        if w and w[0] == "P":
            a = [mc.rd(s) for s in w if s.lstrip("-").startswith("0x")][-8:]
            pts.append((mc.rd(w[1]), (a[0]+a[1])/2, mp.log((a[2]+a[3])/2)))
    r = []
    for j in (1, 2):
        s = mpf(0)
        for p in pts:
            t = p[j]
            for q in pts:
                if q is not p:
                    t *= (e-q[0])/(p[0]-q[0])
            s += t
        r.append(s)
    return r[0], mp.exp(r[1])


def newton(e, a, b):
    """zero (A, B) of the matching map, and its Jacobian determinant scaled by A*B"""
    for _ in range(12):
        ha, hb = a*mpf(10)**-9, b*mpf(10)**-9
        f = mc.profile(e, a, b)
        p, q = mc.profile(e, a+ha, b), mc.profile(e, a, b+hb)
        J = [[(p[i]-f[i])/ha*a, (q[i]-f[i])/hb*b] for i in (0, 1)]
        D = J[0][0]*J[1][1]-J[0][1]*J[1][0]
        da, db = (J[1][1]*f[0]-J[0][1]*f[1])/D, (J[0][0]*f[1]-J[1][0]*f[0])/D
        a, b = a*(1-da), b*(1-db)
        if abs(da)+abs(db) < mpf(10)**-16:
            return a, b, D
    raise SystemExit(f"Newton did not converge at eps={e}")


def roots(e, E):
    """(kappa_f, kappa_g) with the sign rule of (2.9), limit from Im E > 0 on the cut"""
    kf, g2 = mp.sqrt((1+E)*(1-e*E)), mpc((1-E)*(1+e*E))
    kg = mpc(0, -mp.sqrt(-g2.real)) if g2.imag == 0 and g2.real < 0 else mp.sqrt(g2)
    return kf, kg


def kroots(e, k):
    E = 1-k*k
    return E, mp.sqrt((2-k*k)*(1-e+e*k*k)), k*mp.sqrt(1+e*E)


def far(e, E, kf, kg, y=(1, 1)):
    o = mpc(0)
    f, g = [mp.exp(-k*(XE-X))*X/XE for k in (kf, kg)]
    return [(1-e*E)*f, (kf+1/XE)*f, o, o], [o, o, (1+e*E)*g, (kg+1/XE)*g]


def evans(e, data, E, kf=None, kg=None):
    """F_infinity: the determinant with both outer columns normalized at infinity"""
    if kf is None:
        kf, kg = roots(e, E)
    left, right = [s for s in data if s[1] > 0], [s for s in data if s[1] < 0]
    o, u = mpc(0), mpc(1)
    yf, yg = far(e, E, kf, kg)
    c = [mc.column(e, E, left, [u, o, o, o]), mc.column(e, E, left, [o, o, u, o]),
         mc.column(e, E, right, yf), mc.column(e, E, right, yg)]
    return mp.det(mp.matrix([[c[j][i] for j in range(4)] for i in range(4)]))


def winding(f, path, depth=5):
    """change of arg f along the points of path, bisected until steps are below 1.2;
    returns (change, points, smallest |f|). arg f turns by at most about 6 per unit
    length on the contours, so the first steps have to be at most 1/4 there"""
    v = [f(p) for p in path]
    n, small, tot = len(v), min(map(abs, v)), mpf(0)
    todo = [(path[i], v[i], path[i+1], v[i+1], 0) for i in range(len(v)-1)][::-1]
    while todo:
        p, fp, q, fq, d = todo.pop()
        a = mp.arg(fq/fp)
        if abs(a) < 1.2 or d == depth:
            tot += a
            continue
        m = (p+q)/2
        fm = f(m)
        n += 1
        small = min(small, abs(fm))
        todo += [(m, fm, q, fq, d+1), (p, fp, m, fm, d+1)]
    return tot, n, small


def line(corners, step):
    out = [mpc(corners[0])]
    for p, q in zip(corners, corners[1:]):
        n = max(1, int(mp.ceil(abs(q-p)/step)))
        out += [p+(q-p)*mpf(i)/n for i in range(1, n+1)]
    return out


# A record is (statement, edge, ratio, ok). ratio <= 1 is the bound divided out, or a margin.

def t_cell(c):
    e, h, A, rA, rB, N, err, sup = c
    a, b, D = newton(e, *guess(e))
    n = mc.profile(e, a, b)[2]
    slack = mpf(10)**-12                           # A and N are printed to 12 decimals
    r = [("lem.krawczyk", "certified centre, zero within r/2", abs(a-A)/(rA/2+slack)),
         ("lem.krawczyk", "certified centre, N within its error", abs(n-N)/(err+slack))]
    return [(s, t, x, x <= 1) for s, t, x in r]


def t_branch(e):
    """Theorems 1 and 2, Lemmas on H and nondegeneracy, Proposition on the sign"""
    out = []
    a, b, D = newton(e, *guess(e))
    _, _, N, data = mc.profile(e, a, b, True)
    w = (1-e)/(1+e)
    inside = e <= NINTH                              # the theorems assume omega >= 0.8
    if inside:
        out.append(("thm.branch", "0.8 <= omega <= 1, 0 < B < 1/100", b*100, 0 < b < 0.01 and a > 0 and w > mpf("0.8")-mpf(10)**-18))
    low = min([min(mc.value(d[2], d[1]*t), mc.value(d[3], d[1]*t))*mp.exp(d[0]+d[1]*t)
               for d in data for t in (mpf(1)/8, mpf(1)/2, mpf(1))])
    out.append(("thm.branch" if inside else "lem.nondeg", "V, U > 0 on (0, 20], least e^x min(V, U)", low, low > 0))
    out.append(("lem.nondeg", "least scaled |det DF| on [0, 0.1117]", abs(D), abs(D) > mpf(10)**-6))
    h = mpf(10)**-5
    n = {}
    for s in (-2, -1, 1, 2):
        x = e+s*h
        aa, bb, _ = newton(x, a, b)
        n[s] = mc.profile(x, aa, bb)[2]
    N1 = (8*(n[1]-n[-1])-(n[2]-n[-2]))/(12*h)
    N2 = (16*(n[1]+n[-1])-(n[2]+n[-2])-30*N)/(12*h*h)
    H = (3*e-1)*N+2*e*(1+e)*N1
    H1 = 3*N+(1+7*e)*N1+2*e*(1+e)*N2
    if inside:
        out.append(("thm.turn", "H' > 0, least value", H1, H1 > 0))
    want = -1 if e < CLO else 1 if e > CHI else 0
    if want and inside:
        out.append(("thm.turn", "sign of H off the critical value", abs(H), H*want > 0))
    if e > 3*h:                                      # Q as a function of omega
        q = lambda s: mp.pi*(1+e+s*h)**2/mp.sqrt(e+s*h)*n[s]
        dQ = (q(1)-q(-1))/(2*h)*(-(1+e)**2/2)
        out.append(("lem.H", "sign Q'(omega) = -sign H", abs(H), dQ*H < 0))
    if e == 0:
        out.append(("lem.H", "H(0) = -N(0)", abs(H/N+1), abs(H/N+1) < mpf(10)**-15))
    return out


def height(e):
    T = [20, 20, 18, 18, 17, 17, 16, 16, 15, 15, 14, 14, 14, 14, 13, 13, 13, 13, 13, 13, 12, 12] \
        + [11]*4+[10]*4+[9]*4
    for t, c in zip(T, cells()):
        if e <= c[0]+c[1]:
            return mpf(t), c[7]
    return mpf(9), c[7]


def t_axes(e):
    """F_infinity on the two axes: zero at 0, count, sign of zeta_*, energy bound"""
    out = []
    a, b, _ = newton(e, *guess(e))
    data = mc.profile(e, a, b, True)[3]
    F = lambda E: evans(e, data, mpc(E))
    T, sup = height(e)
    s = mpf("0.003")
    ys = [s, mpf("0.1"), 1, 2, 3, 4, 5, 6, sup, T]
    v = [F(I*y) for y in ys]
    big = max(map(abs, v))
    f0 = abs(F(mpf(0)))
    out.append(("lem.zero", "|F(0)| relative to max |F|", f0/big, f0/big < mpf(10)**-13))
    for y, z in zip(ys, v):
        out.append(("lem.even", "Im F(iy) / |F(iy)|", abs(z.imag/z), abs(z.imag/z) < mpf(10)**-6))
    changes = [(p, q) for p, q, x, y in zip(ys, ys[1:], v, v[1:]) if x.real*y.real < 0]
    stable = e >= CHI
    if not CLO <= e < CHI:
        n = 0 if stable else 1
        for t in ("prop.count", "thm.main") if 0 < e <= NINTH else ():
            out.append((t, "zeros on (0, iT], n = 1 before and 0 after the turning point", mpf(len(changes)), len(changes) == n))
        y0 = mpf(45)/64
        r = [F(x) for x in (s, y0/2, y0)]
        m = sum(x.real*y.real < 0 for x, y in zip(r, r[1:]))
        if e <= EPS1:
            out.append(("prop.sign", "real zero in (0, 45/64] iff eps > eps_c", mpf(m), m == int(stable)))
        out.append(("lem.even", "F real on (0, 45/64]", max(abs(x.imag/x) for x in r), all(abs(x.imag) <= abs(x)*mpf(10)**-6 for x in r)))
    if e == 0:
        out.append(("lem.start", "F(5i) > 0 > F(6i) at omega = 1", mpf(0), v[6].real > 0 > v[7].real))
    if changes and e < CLO:
        lo, hi = map(mpf, changes[0])
        g = lambda y: F(I*y).real/y**2               # without the double zero at 0
        flo, fhi, old = g(lo), g(hi), lo
        for i in range(40):                          # Illinois iteration
            z = hi-fhi*(hi-lo)/(fhi-flo)
            if abs(z-old) < z*mpf(10)**-6:
                break
            old, fz = z, g(z)
            if fz*fhi < 0:
                lo, flo = hi, fhi
            else:
                flo /= 2
            hi, fhi = z, fz
        else:
            raise SystemExit(f"no convergence to the growing mode at eps={e}")
        out.append(("lem.energy", "growing mode: Re Lambda / sup(V^2+eps U^2)", z/sup, z <= sup))
        rho = min(z/4, mpf(1)/10)
        t, n, _ = winding(F, [I*z+rho*mp.expjpi(mpf(j)/4) for j in range(9)])
        k = t/(2*mp.pi)
        out.append(("lem.order", "winding about the growing mode is 1", abs(k-1), abs(k-1) < 1e-6))
    # order of the zero at E = 0: 2 off the turning point, 4 in total next to it
    rho = mpf(1)/5 if CLO-mpf("1e-4") <= e <= CHI+mpf("1e-4") else s
    n = 4 if rho > s else 2
    t, _, _ = winding(F, [rho*mp.expjpi(mpf(j)/8) for j in range(9)])       # upper half, F even
    k = t/mp.pi
    out.append(("lem.zero", "order 2 in E, and 4 at the turning point", abs(k-n), abs(k-n) < 1e-6))
    return out


def t_contour(arg):
    """counts on D_1 (edge |Im lambda| = 8(1-omega) included) and on D_2, a part of the path each"""
    e, part, wide, kl, kr = arg
    a, b, _ = newton(e, *guess(e))
    data = mc.profile(e, a, b, True)[3]
    T, _ = height(e)
    if part < 4:
        y0 = mpf(45)/64 if wide else mpf(1)/4
        c = [[y0, y0+I/2, mpf(5)/4+I/2, mpf(5)/4], [mpf(5)/4, 8], [8, 8+I*T], [8+I*T, I*T]][part]
        f, path = (lambda E: evans(e, data, E)), line([mpc(z) for z in c], [mpf(1)/4, mpf(1)/4, mpf(1)/2, mpf(1)/4][part])
    else:
        h = I*mpf(21)/32
        f, path = (lambda k: evans(e, data, *kroots(e, k))), line([mpc(z) for z in (kr, kr+h, kl+h, kl)], mpf(1)/4)
    return (arg,)+winding(f, path)


def contour_records(res):
    out, d1 = [], {}
    for (e, part, wide, kl, kr), t, n, small in res:
        if part < 4:
            s = d1.setdefault((e, wide), [mpf(0), 0, small])
            s[0], s[1], s[2] = s[0]+t, s[1]+n, min(s[2], small)
        else:
            k = t/mp.pi
            ok = min(abs(k), abs(k-1)) < 1e-6
            out += [("lem.window", "boundary of D_2, winding 0 or 1", min(abs(k), abs(k-1)), ok)]*n
    for (e, wide), (t, n, small) in d1.items():
        # zeros of zeta: 0, and zeta_* while it lies left of the removed box
        want = 2 if wide and e <= EPS1 else 1
        k = t/mp.pi
        for s in ("lem.count", "thm.main"):
            out += [(s, "Gamma_1 with Re E = 8 and Im E = T, winding n", abs(k-want), abs(k-want) < 1e-6)]*(n if s == "lem.count" else 1)
    return out


def tail_data(e, B):
    """decaying solution on [9, 20] with P(9) = 18 B exactly: (V(9), U(9), steps)"""
    b = B
    for i in range(3):
        v = b*mp.exp(-(XE-X))*X/XE
        u, data = v*(1+1/XE), []
        for x0, h in mc.grid(XE, X):
            s = mc.step_profile(e, x0, v, u)
            data.append((x0, h)+s)
            v, u = mc.value(s[0], h), mc.value(s[1], h)
        b = b*B/((X*v+X*u-v)/(2*X))
    return v, u, data


def t_tail(arg):
    e, B = arg
    v, u, data = tail_data(e, B)
    r, out = abs(B), []
    edge = f"|eps| = {mp.nstr(abs(e), 4)}, |B| = {mp.nstr(r, 4)}"
    for y, z in ((v, B), (u, (1+1/X)*B)):
        x = abs(y-z)/(mpf("0.54")*r**3)
        out.append(("lem.tail", edge+": distance at X", x, x <= 1))
    x = max(max(abs(d[2][0]), abs(d[3][0]))*d[0]/X*mp.exp(d[0]-X) for d in data)/(r*3/2)
    x = max(x, max(abs(v), abs(u))/(r*3/2))
    out.append(("lem.tail", edge+": pointwise bound", x, x <= 1))
    if r < 0.01:
        h = B*mpf(10)**-4
        p, q = tail_data(e, B+h), tail_data(e, B-h)
        x = max(abs((p[0]-q[0])/(2*h)-1), abs((p[1]-q[1])/(2*h)-1-1/X))/(mpf("3.7")*r*r)
        out.append(("lem.tail", edge+": derivative in B", x, x <= 1))
        s = mpf(0)
        for d in data:                               # |V^2+eps U^2| x^2, trapezoid on the steps
            s += abs(d[1])*abs(d[4][0]+e*d[5][0])*d[0]**2/2
        for y, d in zip([dd[0] for dd in data[1:]]+[X], data):
            V, U = mc.value(d[2], d[1]), mc.value(d[3], d[1])
            s += abs(d[1])*abs(V*V+e*U*U)*y*y/2
        x = s/(mpf(9)/4*46*r*r)
        out.append(("lem.tail", edge+": tail integral (3.3)", x, x <= 1))
    return out


def consts(e, B, E, kf, kg):
    af, ag, Y = 1-e*E, 1+e*E, mpf(9)/4*B*B
    Kf, Kg = 1/abs(kf)+(1+1/(X*abs(kf)))/abs(af), 2+1/(X*abs(ag))
    L, gam = max(abs(ag), abs(1-E)), 2-2*max(mpf(0), -mp.re(kg))
    tf = mpf("1.1")*Y*(abs(kf)+abs(af)+1/X)
    tg = mpf("2.2")*Y*(1+1/(X*abs(ag)))*(1/gam+L/gam**2)
    return af, ag, Kf, Kg, tf, tg, gam, tf*Kf+tg*Kg


def t_columns(arg):
    """the bounds of the lemma on y^f and y^g, and the bound on alpha"""
    e, B, E, k = arg
    if k is None:
        kf, kg = roots(e, E)
    else:
        E, kf, kg = kroots(e, k)
    af, ag, Kf, Kg, tf, tg, gam, q = consts(e, B, E, kf, kg)
    assert gam > 0 and q < 1 and mp.re(kf) >= abs(mp.re(kg)) and abs(af*kf*ag) > 0
    data = tail_data(e, B)[2]
    yf, yg = [mc.column(e, E, data, y) for y in far(e, E, kf, kg)]

    def pm(y):
        cf, df, cg, dg = y
        Cf, Cg = X*cf, X*cg
        Df, Dg = X*df-cf/af, X*dg-cg/ag
        return kf*Cf+af*Df, kf*Cf-af*Df, Cg, Dg
    pf, pg = pm(yf), pm(yg)
    al = pf[0]/(2*af*kf*X)                         # 1/alpha in the notation of the paper
    pg = [y-pg[0]/pf[0]*x for x, y in zip(pf, pg)]
    pf = [x/al for x in pf]
    w = 2*abs(af*kf)*X*Kf/(1-q)
    a = max(abs(pf[1])/(tf*w), abs(pf[2])/(tg*w), abs(pf[3])/(tg*w))
    w = X*max(abs(ag), abs(kg))*Kg/(1-q)
    b = max(abs(pg[1])/(tf*w), abs(pg[2]-X*ag)/(tg*w), abs(pg[3]-X*kg)/(tg*w))
    edge = "removed box, down to Re k = -13/32" if k is not None else "q near 1 (a_f -> 0)" if q > 0.5 else "edges of D_1"
    out = [("lem.columns", "(a) "+edge, a, a <= 1), ("lem.columns", "(b) "+edge, b, b <= 1)]
    x = abs(pf[0]-2*af*kf*X)+abs(pg[0])
    ind = abs(mp.det(mp.matrix([[pf[0], pf[2]], [pg[0], pg[2]]])))
    out.append(("lem.columns", "(c) y^f, y^g independent, least minor", ind, ind > 0 and x < 1e-12*abs(pf[0])))
    if k is None and mp.re(E) <= 8:
        d = abs(1/al-1)/(tf*Kf/(1-q))
        out.append(("lem.even", "|alpha - 1| over its bound", d, d <= 1))
    return out


def t_even(e):
    """evenness of F_infinity at the imaginary axis"""
    a, b, _ = newton(e, *guess(e))
    data = mc.profile(e, a, b, True)[3]
    out = []
    for E in (mpc("0.01", 1), mpc("0.05", 7), mpc("0.1", "0.3")):
        x = evans(e, data, E)
        y = evans(e, data, -E)
        z = evans(e, data, mp.conj(E))
        d = max(abs(x-y), abs(z-mp.conj(x)))/abs(x)
        out.append(("lem.even", "F(-E) = F(E), F(conj E) = conj F(E)", d, d < mpf(10)**-6))
    return out


def d1_edge(y0, T):
    five = mpf(5)/4
    return line([mpc(z) for z in (0, y0, y0+I/2, five+I/2, five, 8, 8+I*T, I*T, 0)], mpf(1))


def t_algebra(_):
    out = []
    # decay rates, closed first quadrant, 0 <= eps < 1
    tiny = mpf(10)**-12
    for e in (mpf(0), tiny, NINTH, mpf("0.5"), 1-tiny):
        inv = 1/e if e else mpf(10)**9
        for E in ([mpc(x) for x in (0, tiny, 1-tiny, 1, 1+tiny, 8, inv*(1-tiny), inv, inv*(1+tiny), 2*inv)]
                  + [mpc(x, y) for x in (0, 1, 8, inv) for y in (tiny, 1, 20, mpf(10)**6)]):
            kf, kg = roots(e, E)
            f, g = mp.re(kf), mp.re(kg)
            s = mpf(10)**-18*(1+abs(kf)+abs(kg))
            real = E.imag == 0
            ok = f >= g-s and g >= -s
            if not (real and E.real >= 1):
                ok = ok and g > 0
            if not (real and e and E.real >= inv):
                ok = ok and f > 0
            out.append(("lem.roots", "Re E or Im E = 0, E = 1, E = 1/eps, eps -> 1", max(mpf(0), g-f), ok))
    # uniform bounds
    B, big = mpf("0.01"), mpf("0.1117")
    for e in (mpf(0), NINTH, big):
        for y0 in (mpf(45)/64, mpf(1)/4):
            for E in d1_edge(y0, mpf(20)):
                c = consts(e, B, E, *roots(e, E))
                x = max(c[7]*20, c[4]*c[2]/(1-c[7])/mpf("0.041"))
                out.append(("lem.uniform", "(a) boundary of D_1, T = 20, B = 1/100", x, x < 1))
            lim, im = (mpf(11)/16, mpf(21)/32) if y0 > 0.5 else (mpf(117)/128, mpf(21)/32)
            for E in line([mpc(z) for z in (y0, y0+I/2, mpf(5)/4+I/2, mpf(5)/4, y0)], mpf(1)/16):
                k = mp.sqrt(1-E)
                x = max(k.real/lim, abs(k.imag)/im)
                out.append(("lem.uniform", "(c) removed box inside D_2", x, x < 1 and k.real >= 0))
        a, b, h = -mpf(13)/32, mpf(15)/16, mpf(21)/32
        for k in line([mpc(z) for z in (a-h*I, b-h*I, b+h*I, a+h*I, a-h*I)], mpf(1)/8):
            E, kf, kg = kroots(e, k)
            x = consts(e, B, E, kf, kg)[7]/mpf("0.006")
            ok = x < 1 and mp.re(kg)*mp.re(k) > 0 and mp.re(kf) >= abs(mp.re(kg))
            out.append(("lem.uniform", "(b) boundary of the k box, B = 1/100", x, ok))
    # abstract fixed point test: MF(z) = r0*s + (I - D)z with |s| = 1, |D| = delta, equality in (3.4)
    for t in range(32):
        th, r0 = mpf(t)/16, mpf(1)
        for delta in (mpf(0), mpf(1)/4, mpf(1)/2):
            p = [mp.cospi(th), mp.sinpi(th)]
            m = max(map(abs, p))
            s = [x/m for x in p]                      # on the boundary of the unit square
            c = mpf(t % 5)/4
            D = [[delta*c, -delta*(1-c)], [delta*(1-c), delta*c]]
            J = [[1-D[0][0], -D[0][1]], [-D[1][0], 1-D[1][1]]]
            det = J[0][0]*J[1][1]-J[0][1]*J[1][0]
            z = [-(J[1][1]*s[0]-J[0][1]*s[1])/det, -(J[0][0]*s[1]-J[1][0]*s[0])/det]
            x = max(map(abs, z))/(2*r0)
            out.append(("lem.krawczyk", "equality r0 + delta r = 3r/4, zero within r/2", x, x <= 1+mpf(10)**-18 and det > 0))
    return out


def run(job):
    return job[0], globals()[job[0]](job[1])


def main():
    d = mpf(10)**-6
    axes = [mpf(0), d*d, mpf(1)/1000, mpf(1)/100, CLO-mpf("5e-4"), CLO-d, CLO, CHI, CHI+d, CHI+mpf("5e-4"),
            mpf(2280)/65536, EPS1-d, EPS1, EPS1+d, mpf(2952)/65536, mpf(7)/100, NINTH-d, NINTH, END]
    jobs = [("t_axes", e) for e in axes]
    if FAULT:
        jobs = [("t_axes", EPS1), ("t_branch", EPS1)]
    else:
        for e, wide, kl, kr in ((mpf(0), True, -mpf(5)/32, mpf(11)/16), (EPS1, True, -mpf(5)/32, mpf(27)/32),
                                (EPS1+d, False, -mpf(5)/32, mpf(117)/128), (mpf(2952)/65536, False, -mpf(5)/32, mpf(117)/128),
                                (NINTH, True, -mpf(5)/32, mpf(11)/16), (mpf("0.08"), True, -mpf(13)/32, mpf(11)/16)):
            jobs += [("t_contour", (e, p, wide, kl, kr)) for p in (3, 1, 2, 0, 4)]
        cs = cells()
        jobs += [("t_branch", e) for e in axes+[c[0]+c[1] for c in cs[::3]]]
        jobs += [("t_cell", c) for c in cs]
        jobs += [("t_even", e) for e in (mpf(0), CHI, NINTH)]
        for r in ("0.1172", "0"):
            for j in range(8 if r != "0" else 1):
                e = mpf(r)*mp.expjpi(mpf(j)/4)
                jobs += [("t_tail", (e, mpf(b)*mp.expjpi(mpf(i)/3))) for b in ("0.0199999", "0.0099999") for i in (0, 1, 2)]
        big, B = mpf("0.1117"), mpf("0.0099999")
        five, y0 = mpf(5)/4, mpf(45)/64
        for e in (mpf(0), big):
            pts = [mpc(z) for z in (0, y0, y0+I/2, five+I/2, five, 3, 8, 8+10*I, 8+20*I, 20*I, 5*I)]
            jobs += [("t_columns", (e, B, E, None)) for E in pts]
            for k in ((-13, 21), (-13, 0), (-13, -21), (-5, 21), (0, 21), (0, 0), (22, 21), (30, 0), (30, 21)):
                jobs.append(("t_columns", (e, B, None, mpc(k[0], k[1])/32)))
        for s in ("2e-4", "3e-4", "1e-3", "1e-2"):          # a_f small: q from about 0.6 down
            jobs.append(("t_columns", (big, B, mpc((1-mpf(s))/big), None)))
        jobs.append(("t_algebra", None))
    recs, cont = [], []
    with Pool(12) as pool:
        for name, r in pool.imap(run, jobs, 1):
            if name == "t_contour":
                cont.append(r)
            else:
                recs += r
    recs += contour_records(cont)
    table, bad = {}, 0
    for s, t, x, ok in recs:
        r = table.setdefault((s, t), [0, x, x, 0])
        r[0], r[1], r[2] = r[0]+1, min(r[1], x), max(r[2], x)
        if not ok:
            r[3] += 1
            bad += 1
            print(f"COUNTEREXAMPLE {s} [{t}] value {mp.nstr(x, 6)}")
    print("statement     points  counterexamples  smallest    largest     edge and quantity")
    for (s, t), (n, lo, hi, m) in sorted(table.items()):
        print(f"{s:13s} {n:6d}  {m:15d}  {mp.nstr(lo, 2):10s}  {mp.nstr(hi, 2):10s}  {t}")
    print(f"boundary scan: {len({s for s, _ in table})} statements, {len(recs)} points, {bad} counterexamples")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
