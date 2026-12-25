#!/usr/bin/env python3
"""50-digit cross-check of the enclosures printed by `soler_cert points`.

Shares no code and no method with the C program: Taylor-series integration in
mpmath from x=0 and from x=40 to x=3/2, Newton for the two shooting constants,
central differences in eps for N', and the 4x4 Evans determinant from separately
integrated columns. Not a proof. Prints VIOLATION for a value outside its enclosure.

Usage: python3 mpcheck.py <points transcript> [group ...]   (two processes, about a minute)
"""
import sys
from multiprocessing import Pool
from mpmath import mp, mpf, mpc
mp.dps = 50
K, XM, XE = 56, mpf(3)/2, mpf(40)
ZERO = mpf(0)


def conv(a, b, n):
    return mp.fdot((a[i], b[n-i]) for i in range(n+1))


def grid(a, b):
    """steps of length 1/4 below x=4 and 1/2 above"""
    x, out = a, []
    while x != b:
        h = mpf(1)/4 if min(x, x + (1 if b > a else -1)) < 4 else mpf(1)/2
        h = h if b > a else -h
        out.append((x, h))
        x += h
    return out


def value(c, h):
    s = ZERO
    for a in reversed(c):
        s = s*h + a
    return s


def radial(x0, src_d, n, d):
    """next coefficient of d in x d' = -2 d + x*src"""
    s = x0*src_d[n] + (src_d[n-1] if n else 0)
    return (s - (n+2)*d[n])/(x0*(n+1)) if x0 else s/(n+2)


def step_profile(e, x0, v, u):
    V, U, VV, UU, T, S = [v], [u], [], [], [], []
    for n in range(K):
        VV.append(conv(V, V, n)); UU.append(conv(U, U, n)); T.append(VV[n] - e*UU[n])
        V.append((-U[n] + e*conv(T, U, n))/(n+1))
        S.append(-V[n] + conv(T, V, n))
        if x0:
            U.append(radial(x0, S, n, U))
        else:                                   # (n+3) u_{n+1} = S_n at the origin
            U.append(S[n]/(n+3))
    return V, U, VV, UU


def profile(e, a, b, keep=False):
    """mismatch at 3/2, N, and the Taylor data of the steps"""
    N, ends, data = ZERO, [], []
    z = XE
    far = b*mp.exp(-(z-9))*9/z
    for x1, v, u in ((ZERO, a, ZERO), (z, far, far*(1+1/z))):
        for x0, h in grid(x1, XM):
            V, U, VV, UU = step_profile(e, x0, v, u)
            w = [p + e*q for p, q in zip(VV, UU)]
            g = [x0*x0*w[n] + (2*x0*w[n-1] if n else 0) + (w[n-2] if n > 1 else 0) for n in range(K)]
            N += abs(h)*sum(g[n]*h**n/(n+1) for n in range(K))
            if keep:
                data.append((x0, h, V, U, VV, UU))
            v, u = value(V, h), value(U, h)
        ends.append((v, u))
    return ends[0][0]-ends[1][0], ends[0][1]-ends[1][1], N, data


def solve(e, a, b):
    h = mpf(10)**-20
    f = profile(e, a, b)
    fa, fb = profile(e, a+h, b), profile(e, a, b+h)
    J = [[(fa[i]-f[i])/h, (fb[i]-f[i])/h] for i in (0, 1)]
    D = J[0][0]*J[1][1]-J[0][1]*J[1][0]
    for _ in range(8):
        da, db = (J[1][1]*f[0]-J[0][1]*f[1])/D, (J[0][0]*f[1]-J[1][0]*f[0])/D
        a, b = a-da, b-db
        if abs(da)+abs(db) < mpf(10)**-26:
            return a, b
        f = profile(e, a, b)
    raise SystemExit("Newton did not converge")


def column(e, E, steps, y):
    """integrate (c_f, d_f, c_g, d_g) along the stored steps"""
    Es = (-E, E)
    for x0, h, V, U, VV, UU in steps:
        c, d, s = [[y[0]], [y[2]]], [[y[1]], [y[3]]], [[], []]
        UV = [conv(U, V, n) for n in range(K)]
        T = [p - e*q for p, q in zip(VV, UU)]
        for n in range(K):
            r1 = [c[0][i]+c[1][i] for i in range(n+1)]
            r2 = [d[0][i]+d[1][i] for i in range(n+1)]
            p1 = e*conv(UV, r1, n) - e*e*conv(UU, r2, n)
            p2 = conv(VV, r1, n) - e*conv(UV, r2, n)
            for j in (0, 1):
                cn = (-d[j][n] + e*conv(T, d[j], n) - e*Es[j]*d[j][n] + p1)/(n+1)
                s[j].append(-c[j][n] + conv(T, c[j], n) + Es[j]*c[j][n] + p2)
                d[j].append(radial(x0, s[j], n, d[j]) if x0 else s[j][n]/(n+3))
                c[j].append(cn)
        y = [value(c[0], h), value(d[0], h), value(c[1], h), value(d[1], h)]
    return y


def evans(e, E, data):
    left = [s for s in data if s[1] > 0]
    right = [s for s in data if s[1] < 0]
    kf = mp.sqrt((1+E)*(1-e*E))
    kg = mpc(0, -1)*mp.sqrt(-(1-E)*(1+e*E))     # limit from Im E > 0 on the cut
    z = XE
    f, g = mp.exp(-kf*(z-9))*9/z, mp.exp(-kg*(z-9))*9/z
    o = mpc(0)
    cols = [column(e, E, left, [mpc(1), o, o, o]), column(e, E, left, [o, o, mpc(1), o]),
            column(e, E, right, [(1-e*E)*f, (kf+1/z)*f, o, o]),
            column(e, E, right, [o, o, (1+e*E)*g, (kg+1/z)*g])]
    return mp.det(mp.matrix([[cols[j][i] for j in range(4)] for i in range(4)]))


def rd(s):
    return mpf(float.fromhex(s))


def task(group):
    P, Fs = group
    e, a = rd(P[1]), [rd(s) for s in P if s.lstrip("-").startswith("0x")][1:]
    A, B = solve(e, (a[0]+a[1])/2, (a[2]+a[3])/2)
    _, _, N, data = profile(e, A, B, True)
    h = mpf(10)**-10
    Np = [profile(e+s, *solve(e+s, A, B))[2] for s in (h, -h)]
    H = (3*e-1)*N + 2*e*(1+e)*(Np[0]-Np[1])/(2*h)
    out = [(f"{q} eps={mp.nstr(e, 8)}", x, a[2*i], a[2*i+1]) for i, (q, x) in enumerate(zip("ABNH", (A, B, N, H)))]
    for w in Fs:
        t = [rd(s) for s in w[1:]]
        F = evans(e, mpc(t[1], t[2]), data)
        for q, x, i in (("Re F", F.real, 3), ("Im F", F.imag, 5)):
            out.append((f"{q} eps={mp.nstr(e, 8)} E=({mp.nstr(t[1], 3)},{mp.nstr(t[2], 3)})", x, t[i], t[i+1]))
    return out, mp.pi*(1+e)**2/mp.sqrt(e)*N if e else None, e


def main():
    groups = []
    for line in open(sys.argv[1]):
        w = line.split()
        if w and w[0] == "P":
            groups.append((w, []))
        elif w and w[0] == "F":
            groups[-1][1].append(w)
    if len(groups) != 5 or any(len(g[1]) != 4 for g in groups):
        raise SystemExit("VIOLATION: incomplete points transcript")
    if len(sys.argv) > 2:
        groups = [groups[int(i)] for i in sys.argv[2:]]
    n = bad = 0
    with Pool(5) as pool:
        for out, Q, e in pool.imap(task, groups):
            for name, x, lo, hi in out:
                n += 1
                ok = lo <= x <= hi
                bad += not ok
                print(f"{'ok' if ok else 'VIOLATION'} {name} value {mp.nstr(x, 22)} width {mp.nstr(hi-lo, 3)}")
            if Q:
                print(f"   omega={mp.nstr((1-e)/(1+e), 10)} Q={mp.nstr(Q, 12)}")
    print(f"mpcheck: {n} values, {bad} violations")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
