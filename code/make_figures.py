#!/usr/bin/env python3
"""Draws figures/charge and figures/growth (png, pdf) and the two intro images.

Plain floating point (RK4 shooting); nothing in the proofs uses this file.
Notation: scaled system (2.3), eps=(1-w)/(1+w), lambda=(1-w)*Lambda.
"""
import os
import shutil
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
EPS_C = (0.033039093017578125, 0.033136367797851563)  # results/profile.txt
XM, X, N1, N2 = 1.5, 10.0, 400, 1600


def rk(F, x, y, h):
    k1 = F(x, y); k2 = F(x + h/2, y + h/2*k1)
    k3 = F(x + h/2, y + h/2*k2); k4 = F(x + h, y + h*k3)
    return y + h/6*(k1 + 2*k2 + 2*k3 + k4)


def branches(e, A, B):
    def F(x, y):
        V, U = y; t = V*V - e*U*U
        return np.array([-(1 - e*t)*U, -2*U/x - (1 - t)*V])
    h = XM/N1; x0 = 1e-9
    y = np.array([A, -(1 - A*A)*A*x0/3]); L = [y]
    for i in range(N1):
        y = rk(lambda x, z: F(max(x, x0), z), i*h if i else x0, y, h); L.append(y)
    h = (XM - X)/N2
    y = B*np.exp(-X)*np.array([1/X, 1/X + 1/X**2]); R = [y]
    for i in range(N2):
        y = rk(F, X + i*h, y, h); R.append(y)
    return np.array(L), np.array(R)


def profile(e, A, B):
    for it in range(30):
        L, R = branches(e, A, B); d = L[-1] - R[-1]
        if abs(d).max() < 1e-11:
            return A, B, L, R
        a = 1e-6
        La = branches(e, A + a, B)[0]; Rb = branches(e, A, B + a)[1]
        J = np.array([(La[-1] - L[-1])/a, -(Rb[-1] - R[-1])/a]).T
        s = np.linalg.solve(J, -d)
        s *= min(1, .3/abs(s).max()) if it < 8 else 1
        A += s[0]; B += s[1]
    raise SystemExit("no convergence at eps=%g" % e)


def simpson(f, h):
    return h/3*(f[0] + f[-1] + 4*f[1:-1:2].sum() + 2*f[2:-1:2].sum())


def mass(e, L, R):
    xl = np.linspace(0, XM, N1 + 1); xr = np.linspace(X, XM, N2 + 1)
    g = lambda P, x: (P[:, 0]**2 + e*P[:, 1]**2)*x*x
    # beyond X: V=B exp(-x)/x up to exp(-3X)
    tail = R[0, 0]**2*X*X/2*(1 + e)
    return simpson(g(L, xl), XM/N1) + simpson(g(R, xr), (X - XM)/N2) + tail


def evans(e, L, R, lam):
    il = 1j*np.asarray(lam, complex)

    def rhs(x, y, p):
        V, U = p; t = V*V - e*U*U; c, d, a, b = y
        q = V*(c + a) - e*U*(d + b)
        return np.array([-(1 - e*t)*d - il*e*d + e*q*U, -2*d/x - (1 - t)*c + il*c + q*V,
                         -(1 - e*t)*b + il*e*b + e*q*U, -2*b/x - (1 - t)*a - il*a + q*V])

    def integ(y, P, x0, h, n):
        for i in range(n):
            x = x0 + i*h; p0, p1, p2 = P[2*i:2*i + 3]
            k1 = rhs(max(x, 1e-9), y, p0); k2 = rhs(x + h/2, y + h/2*k1, p1)
            k3 = rhs(x + h/2, y + h/2*k2, p1); k4 = rhs(x + h, y + h*k3, p2)
            y = y + h/6*(k1 + 2*k2 + 2*k3 + k4)
        return y
    o = np.ones_like(il); z = 0*o; hl = 2*XM/N1; hr = 2*(XM - X)/N2
    k = lambda E: np.sqrt((1 - E)*(1 + e*E))
    k1, k2 = k(il), k(-il)
    M = [integ(np.array([o, z, z, z]), L, 0, hl, N1//2),
         integ(np.array([z, z, o, z]), L, 0, hl, N1//2),
         integ(np.array([o/X, (k1/X + 1/X**2)/(1 + e*il), z, z]), R, X, hr, N2//2)*np.exp(-k1*(X - XM)),
         integ(np.array([z, z, o/X, (k2/X + 1/X**2)/(1 - e*il)]), R, X, hr, N2//2)*np.exp(-k2*(X - XM))]
    return np.linalg.det(np.array(M).transpose(2, 0, 1)).real


def root(e, L, R):
    lam = np.linspace(.05, 7, 140); D = evans(e, L, R, lam)
    i = np.nonzero(np.sign(D[1:])*np.sign(D[:-1]) < 0)[0]
    assert len(i) == 1, (e, lam[i])
    lam = np.linspace(lam[i[0]], lam[i[0] + 1], 9); D = evans(e, L, R, lam)
    j = np.nonzero(np.sign(D[1:])*np.sign(D[:-1]) < 0)[0][0]
    return lam[j] - D[j]*(lam[j + 1] - lam[j])/(D[j + 1] - D[j])


def main():
    om = lambda e: (1 - e)/(1 + e)
    ec = sum(EPS_C)/2
    es = np.concatenate([np.linspace(0, .004, 9), np.linspace(.005, .032, 28),
                         [.0325, .0328, ec, .0335], np.linspace(.035, 1/9, 40)])
    A, B = 4.3374, 10.8; Q = []; G = []
    for e in es:
        A, B, L, R = profile(e, A, B)
        Q.append(np.pi*(1 + e)**2/np.sqrt(e)*mass(e, L, R) if e else np.inf)
        if e < ec - 1e-3:
            G.append((e, root(e, L, R)))
    Q = np.array(Q); G = np.array(G); w = om(es); wc = om(ec); i = int(np.argmin(Q))
    print("min Q %.4f at omega %.5f; Q(0.8) %.4f; Lambda(1) %.4f; Lambda at %.5f: %.4f"
          % (Q[i], w[i], Q[-1], G[0, 1], om(G[-1, 0]), G[-1, 1]))
    # Lambda^2 vanishes linearly at eps_c
    f = np.linspace(G[-1, 0], ec, 30)[1:]
    g = G[-1, 1]*np.sqrt((ec - f)/(ec - G[-1, 0]))
    ge = np.concatenate([G[:, 0], f]); gl = np.concatenate([G[:, 1], g])

    plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 12,
                         "axes.spines.top": False, "axes.spines.right": False})
    blue, grey = "#1f4e79", "#666666"

    def save(fig, name):
        for ext in ("png", "pdf"):
            meta = {"CreationDate": None} if ext == "pdf" else None
            fig.savefig(os.path.join(ROOT, "figures", name + "." + ext), dpi=300, metadata=meta)
        plt.close(fig)
        shutil.copy(os.path.join(ROOT, "figures", name + ".png"),
                    os.path.join(ROOT, "intro", "fig-" + name + ".png"))

    fig, ax = plt.subplots(figsize=(6.4, 3.9), layout="constrained")
    m = np.isfinite(Q) & (Q < 1.75*Q[i])
    ax.plot(w[m], Q[m], color=blue, lw=2)
    ax.axvline(wc, color=grey, lw=1, ls="--")
    ax.plot([wc], [Q[i]], "o", color=blue, ms=6)
    ax.set_ylim(.9*Q[i], 1.75*Q[i]); ax.set_xlim(.8, 1)
    ax.annotate(r"$\omega_c\approx0.936$", (wc, 1.5*Q[i]), xytext=(-8, 0),
                textcoords="offset points", ha="right")
    ax.set_xlabel(r"frequency $\omega$"); ax.set_ylabel(r"charge $Q(\omega)$")
    save(fig, "charge")

    fig, ax = plt.subplots(figsize=(6.4, 3.9), layout="constrained")
    ax.plot(om(ge), gl, color=blue, lw=2)
    ax.axvline(wc, color=grey, lw=1, ls="--")
    ax.plot([wc], [0], "o", color=blue, ms=6, clip_on=False, zorder=5)
    ax.set_xlim(.9, 1); ax.set_ylim(0, 6)
    ax.annotate(r"$\omega_c\approx0.936$", (wc, 4.6), xytext=(-8, 0),
                textcoords="offset points", ha="right")
    ax.text(.9025, .45, "no eigenvalue with\npositive real part\nin the strip", color=grey, fontsize=11)
    ax.set_xlabel(r"frequency $\omega$"); ax.set_ylabel(r"$\Lambda_*=\lambda/(1-\omega)$")
    save(fig, "growth")


if __name__ == "__main__":
    main()
