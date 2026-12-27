---
title: "Certified Branch, Turning Point, and Spectral Stability of 3D Nonlinear Dirac Solitons (Soler Model)"
author: "Michaël Perreault"
description: "A computer-assisted proof of a real-analytic branch of solitary waves of the cubic Soler model in three dimensions for frequencies from 0.8 m to m, of the unique turning point of its charge, and of the exact radial spectral count on both sides of it."
date: "2026-12-26"
format: "article"
toc: false
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Certified branch and radial stability of 3D Soler solitons"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \newtheorem{proposition}[theorem]{Proposition}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We study the solitary waves $\psi=\phi_\omega(x)e^{-i\omega t}$ of the nonlinear Dirac equation with cubic scalar self-interaction (the Soler model) in three space dimensions, with mass $m=1$. For all frequencies $\omega\in[0.8,1)$ we prove, with computer assistance, that there is a real-analytic branch of positive solitary waves of the standard spin-$\tfrac12$ form, nondegenerate in the radial class, and that its charge $Q(\omega)$ has exactly one critical point $\omega_c$, a nondegenerate minimum, with $\omega_c\in[0.93585,\,0.93604]$. We then count the unstable eigenvalues of the linearization in the radial sector, that is, for perturbations of the same angular form with arbitrary complex radial functions, and in the strip $|\mathrm{Im}\,\lambda|\le 8(1-\omega)$. There, for $\omega\in(\omega_c,1)$ there is exactly one eigenvalue with positive real part; it is real and algebraically simple. For $\omega\in[0.8,\omega_c]$ there is none. The result says nothing about perturbations with other angular dependence, nor about eigenvalues with $|\mathrm{Im}\,\lambda|>8(1-\omega)$, and it is therefore not a proof of full spectral stability. The proof combines analytic lemmas on the tails, on the Evans function and on its zero at the origin with an interval computation in C99 that uses only the four basic operations of IEEE arithmetic.

**Keywords.** Nonlinear Dirac equation, Soler model, solitary waves, spectral stability, Vakhitov-Kolokolov criterion, Evans function, computer-assisted proof, interval arithmetic.

*Version 1.1, 2026-12-26. DOI: [10.5281/zenodo.25643727](https://doi.org/10.5281/zenodo.25643727). CC BY 4.0.*

# Introduction {#sec.intro}

The Soler model [Sol70] is the Dirac equation with a cubic scalar self-interaction,
$$ i\partial_t\psi=(-i\alpha\cdot\nabla+\beta)\psi-(\bar\psi\psi)\beta\psi,\qquad \psi(t,x)\in\mathbb C^4,\ x\in\mathbb R^3, \tag{1.1}$$
with $\bar\psi\psi=\psi^\dagger\beta\psi$ and mass one. We consider solitary waves of the form
$$ \psi(t,x)=\begin{pmatrix} v(r)\,\chi\\ i\,u(r)\,\sigma_r\,\chi\end{pmatrix}e^{-i\omega t},\qquad \sigma_r=\frac{x\cdot\sigma}{r},\quad \chi\in\mathbb C^2,\ |\chi|=1, \tag{1.2}$$
with real radial functions $v,u$. Their charge is $Q(\omega)=\int|\psi|^2dx=4\pi\int_0^\infty(v^2+u^2)r^2dr$.

For equations of Schrödinger type the sign of $Q'(\omega)$ decides linear stability by the criterion of Vakhitov and Kolokolov [VK73]. For the Dirac equation the energy is not bounded below, the criterion only detects eigenvalues that pass through the origin, and instability may appear in other ways. This paper proves what the criterion suggests in one definite setting: one branch, one angular sector, one strip of the spectral plane.

## Results {#sec.results}

```{=latex}
\begin{theorem}[Branch]\label{thm.branch}
There is a real-analytic family $\omega\mapsto\phi_\omega=(v_\omega,u_\omega)$, $\omega\in[0.8,1)$, of solitary waves (1.2) of (1.1) with $v_\omega>0$ and $u_\omega>0$ on $(0,\infty)$, both decaying exponentially. Each is nondegenerate in the radial class: the linearization of the profile equations at $\phi_\omega$ has no nonzero solution that is regular at the origin and decays at infinity.
\end{theorem}
```

<!-- statement
id: thm-branch
label: PROVED
certificate: [results/profile.txt]
-->

```{=latex}
\begin{theorem}[Turning point]\label{thm.turn}
Along this family the charge $Q$ has exactly one critical point $\omega_c$ in $[0.8,1)$. It satisfies $\omega_c\in[0.93585,0.93604]$, and $Q'<0$ on $[0.8,\omega_c)$, $Q'>0$ on $(\omega_c,1)$, $Q''(\omega_c)>0$.
\end{theorem}
```

<!-- statement
id: thm-turn
label: PROVED
certificate: [results/profile.txt]
-->

Let $\lambda$ be an eigenvalue of the linearization of (1.1) at $\phi_\omega$, in the frame rotating with frequency $\omega$, restricted to perturbations of the form (1.2) with arbitrary complex, square integrable radial functions. We call this restriction the *radial sector*. A perturbation is $e^{\lambda t}$-growing if $\mathrm{Re}\,\lambda>0$.

```{=latex}
\begin{theorem}[Radial spectral count]\label{thm.main}
Let $\omega\in[0.8,1)$. In the radial sector, consider the eigenvalues $\lambda$ with
\[ \mathrm{Re}\,\lambda>0,\qquad |\mathrm{Im}\,\lambda|\le 8(1-\omega). \]
If $\omega\in(\omega_c,1)$ there is exactly one. It is real and algebraically simple. If $\omega\in[0.8,\omega_c]$ there is none.
\end{theorem}
```

<!-- statement
id: thm-main
label: PROVED
certificate: [results/profile.txt, results/evans.txt]
-->

Three limits of the statement should be plain. Only the radial sector is treated. Only the strip $|\mathrm{Im}\,\lambda|\le8(1-\omega)$ is treated; in it $\mathrm{Re}\,\lambda$ is unrestricted. And no uniqueness is claimed: the results concern the family constructed here. In particular Theorem \ref{thm.main} is not a proof of spectral stability for $\omega\in[0.8,\omega_c]$. Eigenvalues on the imaginary axis are not excluded either; the essential spectrum in the radial sector is $\{|\mathrm{Im}\,\lambda|\ge1-\omega\}$ on that axis.

The theorems are proved by a computation with validated error bounds together with the lemmas of Sections 2 to 6. Every inequality the computation checks is listed in Section 7.

![The charge $Q(\omega)$ of the branch for $0.8\le\omega<1$, with its minimum at $\omega_c$. The curve is drawn from floating-point values; the enclosure of $\omega_c$ is the one of Theorem \ref{thm.turn}.](figures/charge.png)

<!-- audio-description
The horizontal axis is the frequency omega from 0.8 to 1 and the vertical axis is the charge Q. The curve falls from omega equal to 0.8, reaches one lowest point near omega equal to 0.936, and then rises steeply as omega approaches 1.
-->

Figure 1 shows the single minimum of Theorem \ref{thm.turn}. The next figure shows the eigenvalue that Theorem \ref{thm.main} counts to the right of $\omega_c$, in units of $1-\omega$.

![The real unstable eigenvalue $\Lambda_*=\lambda/(1-\omega)$ in the radial sector as a function of $\omega$. It exists for $\omega>\omega_c$ and reaches zero at $\omega_c$. The curve is drawn from floating-point values.](figures/growth.png)

<!-- audio-description
The horizontal axis is the frequency omega and the vertical axis is the real unstable eigenvalue divided by one minus omega. The curve starts at zero at the turning frequency near 0.936 and is positive for every larger frequency below 1. There is no curve to the left of the turning frequency.
-->

The curve meets the axis at the frequency where the charge is smallest. The figures illustrate the theorems and are not used in the proofs.

## Relation to earlier work {#sec.prior}

Soler [Sol70] introduced the model and computed its solitary waves numerically, with their minimum of energy and charge near $\omega\approx0.936$. Existence was proved by Cazenave and Vázquez [CV86], Merle [Mer88] and Esteban and Séré [ES95], and branches near $\omega=1$ were built by Guan [Gua08] and by Boussaïd and Comech [BC17]. Stability under dilations and other energetic criteria were discussed by Alvarez and Soler [AS83] and Strauss and Vázquez [SV86].

On the linearized problem, Guan, Comech and Gustafson [CGG14] proved linear instability for $\omega$ near $1$ in several cases, including the cubic equation in three dimensions. Berkolaiko, Comech and Sukhtayev [BCS15] showed that $Q'(\omega)=0$, or zero energy, is what makes the algebraic multiplicity of the zero eigenvalue jump. Boussaïd and Comech [BC16, BC19a, BC19b] located the possible origins of unstable eigenvalues and proved spectral stability of small amplitude waves in cases that do not include the cubic one in three dimensions. The numerical state of the subject is surveyed in [CBCLKS18]. Boussaïd, Comech and Kulkarni [BCK24] compute the spectrum in $3+1$ dimensions, sector by sector, and find numerically that the radial instability disappears at $\omega\approx0.936$. In one dimension rigorous partial results were given by Aldunate, Ricaud, Stockmeyer and Van Den Bosch [ARSV23]. Computer-assisted existence proofs for localized radial solutions of elliptic systems were developed by van den Berg, Hénot and Lessard [BHL23].

In our search we found no earlier proof of the location of the turning point, or of the count in Theorem \ref{thm.main} over a finite range of frequencies. The search and its limits are recorded in the file `lit-check-2026-12-25.md` that accompanies the paper.

# Reduction {#sec.reduction}

## Scaling {#sec.scaling}

With $s=v^2-u^2$, inserting (1.2) in (1.1) gives
$$ u'+\tfrac2r u=-(1-\omega-s)v,\qquad v'=-(1+\omega-s)u. \tag{2.1}$$
Put
$$ \varepsilon=\frac{1-\omega}{1+\omega},\qquad k=\sqrt{1-\omega^2}=\frac{2\sqrt\varepsilon}{1+\varepsilon},\qquad x=kr, \tag{2.2}$$
$$ v=\sqrt{1-\omega}\,V(x),\qquad u=\sqrt{(1-\omega)\varepsilon}\,U(x). $$
Then $s=(1-\omega)t$ with $t=V^2-\varepsilon U^2$. Since $k\sqrt\varepsilon=1-\omega$ and $1+\omega=(1-\omega)/\varepsilon$, (2.1) becomes
$$ V'=-(1-\varepsilon t)U,\qquad U'=-\tfrac2xU-(1-t)V,\qquad t=V^2-\varepsilon U^2. \tag{2.3}$$
The interval $\omega\in[0.8,1)$ is $\varepsilon\in(0,1/9]$. The system (2.3) is polynomial in $\varepsilon$ and makes sense at $\varepsilon=0$, where $U=-V'$ and $V$ solves $-\Delta V+V=V^3$, the equation of the cubic Schrödinger ground state. This is why the limit $\omega\to1$ costs nothing: the computation covers the closed interval $0\le\varepsilon\le1/9$.

## Charge {#sec.charge}

Let
$$ N(\varepsilon)=\int_0^\infty(V^2+\varepsilon U^2)x^2dx. $$
From (2.2), $Q=4\pi(1-\omega)k^{-3}N=\pi(1+\varepsilon)^2\varepsilon^{-1/2}N(\varepsilon)$. Hence
$$ \frac{1}{Q}\frac{dQ}{d\varepsilon}=\frac{H(\varepsilon)}{2\varepsilon(1+\varepsilon)N(\varepsilon)},\qquad H=(3\varepsilon-1)N+2\varepsilon(1+\varepsilon)N', \tag{2.4}$$
$$ H'=3N+(1+7\varepsilon)N'+2\varepsilon(1+\varepsilon)N''. \tag{2.5}$$

```{=latex}
\begin{lemma}\label{lem.H}
For $\varepsilon\in(0,1/9]$ the sign of $Q'(\omega)$ is the sign of $-H(\varepsilon)$. If $H(\varepsilon_c)=0$ and $H'(\varepsilon_c)>0$, then $Q'(\omega_c)=0$ and $Q''(\omega_c)>0$ at the corresponding $\omega_c$. Moreover $H(0)=-N(0)<0$.
\end{lemma}
```

<!-- statement
id: lem-H
label: PROVED
-->

*Proof of Lemma \ref{lem.H}.* We have $d\varepsilon/d\omega=-2/(1+\omega)^2=-(1+\varepsilon)^2/2<0$, and the factor multiplying $H$ in (2.4) is positive. At a zero of $H$, $dQ/d\varepsilon=0$, so $Q''(\omega_c)=\frac{d^2Q}{d\varepsilon^2}\left(\frac{d\varepsilon}{d\omega}\right)^2$ and $\frac{d^2Q}{d\varepsilon^2}=\frac{QH'}{2\varepsilon(1+\varepsilon)N}>0$. The last claim is read from (2.4). $\square$

## Linearization {#sec.linearization}

Perturb the pair $(V,U)$ in the rotating frame by a complex pair $\eta=R+iS$, where the lower component carries the same factor $\sqrt\varepsilon$ as $U$, and let $R,S$ depend on time as $e^{\lambda t}$ with $\lambda=(1-\omega)\Lambda$. Define, on pairs of functions of $x$ with the inner product $\langle f,g\rangle=\int_0^\infty \bar f\cdot g\,x^2dx$,
$$ \ell_-=\begin{pmatrix}1-t&\partial_x+\frac2x\\-\partial_x&-(1-\varepsilon t)\end{pmatrix},\quad \ell_+=\ell_--W,\quad W=2pp^T,\quad p=\begin{pmatrix}V\\-\varepsilon U\end{pmatrix},\quad G=\begin{pmatrix}1&0\\0&\varepsilon\end{pmatrix}. $$
Both $\ell_\pm$ are symmetric. The linearized equations, after complexification, are
$$ \Lambda GR=\ell_-S,\qquad \Lambda GS=-\ell_+R, \tag{2.6}$$
with $R,S$ now complex pairs. Equation (2.3) is $\ell_-(V,U)^T=0$, and differentiating (2.3) in a parameter of the solution other than $\varepsilon$ gives $\ell_+(\partial V,\partial U)^T=0$.

Put $E=-i\Lambda$, $f=R+iS$, $g=R-iS$, $E_g=E$, $E_f=-E$. Then (2.6) is equivalent to
$$ \ell_-f-WR=E_f\,Gf,\qquad \ell_-g-WR=E_g\,Gg,\qquad R=\tfrac12(f+g), \tag{2.7}$$
because $i\Lambda=-E$. Write $f=(c_f,d_f)$, $g=(c_g,d_g)$. Solved for the derivatives, (2.7) reads, for $j\in\{f,g\}$,
$$ \begin{aligned} c_j'&=-(1-\varepsilon t)d_j-\varepsilon E_jd_j+\varepsilon UV(c_f+c_g)-\varepsilon^2U^2(d_f+d_g),\\ d_j'&=-\tfrac2xd_j-(1-t)c_j+E_jc_j+V^2(c_f+c_g)-\varepsilon UV(d_f+d_g). \end{aligned} \tag{2.8}$$
Growing perturbations have $\mathrm{Re}\,\Lambda=-\mathrm{Im}\,E>0$, and $\mathrm{Im}\,\Lambda=\mathrm{Re}\,E$. The system (2.7) is invariant under $(E,f,g)\to(-E,g,f)$ and, its coefficients being real, under $(E,f,g)\to(\bar E,\bar f,\bar g)$. The set of eigenvalues $E$ is therefore symmetric in both axes, and it is enough to study the closed first quadrant $\mathrm{Re}\,E\ge0$, $\mathrm{Im}\,E\ge0$.

For $x\to\infty$ the profile terms vanish and (2.8) decouples. With
$$ a_g=1+\varepsilon E,\quad a_f=1-\varepsilon E,\qquad \kappa_g^2=(1-E)(1+\varepsilon E),\quad \kappa_f^2=(1+E)(1-\varepsilon E), \tag{2.9}$$
its solutions behave like $e^{\pm\kappa_jx}/x$. We take $\mathrm{Re}\,\kappa_j\ge0$ where this fixes the sign. For real $E>1$, seen as a limit from the upper half plane, $\kappa_g^2$ approaches the negative axis from below, so $\kappa_g=-i|\kappa_g|$ there.

# The profile {#sec.profile}

The branch is found by shooting to a matching point $x_m=3/2$ from the origin, with parameter $A=V(0)$, and from $X=9$, with parameter $B$ that measures the decaying tail. In this section $\varepsilon$ and $B$ may be complex, with
$$ |\varepsilon|\le0.1172,\qquad 0<|B|<0.02, \tag{3.1}$$
and $\tau=x-X\ge0$.

## The tail {#sec.tail}

```{=latex}
\begin{lemma}\label{lem.tail}
Under (3.1) there is a solution of (2.3) on $[X,\infty)$ such that
\[ |V(x)|,|U(x)|\le\tfrac32|B|\tfrac Xx e^{-\tau}, \]
\[ |V(X)-B|\le0.54|B|^3,\qquad |U(X)-(1+\tfrac1X)B|\le0.54|B|^3 . \]
It is analytic in $(\varepsilon,B)$. The derivatives in $B$ of the two differences are at most $3.7|B|^2$ when $|B|<10^{-2}$.
\end{lemma}
```

<!-- statement
id: lem-tail
label: PROVED
-->

*Proof of Lemma \ref{lem.tail}.* Put $C=xV$, $D=xU-V$. Using (2.3),
$$ C'=-D+f_1,\quad D'=-C+f_2,\qquad f_1=x\varepsilon tU,\quad f_2=xtV-\varepsilon tU. $$
Hence $P=C+D$ and $M=C-D$ satisfy $P'=-P+f_1+f_2$ and $M'=M+f_1-f_2$. We look for a fixed point of
$$ P(x)=2XBe^{-\tau}+\int_X^xe^{s-x}(f_1+f_2)ds,\qquad M(x)=-\int_x^\infty e^{x-s}(f_1-f_2)ds, \tag{3.2}$$
where $V=(P+M)/(2x)$ and $U=((P-M)/2+V)/x$. Let $K=3/2$ and suppose $|V|,|U|\le K|B|(X/x)e^{-\tau}$. Then $|t|\le(1+|\varepsilon|)K^2|B|^2(X/x)^2e^{-2\tau}$, and since $x(X/x)^3\le X$ and $x\ge9$,
$$ |f_1|+|f_2|\le(1+|\varepsilon|)\left(1+|\varepsilon|+\tfrac{|\varepsilon|}9\right)K^3|B|^3Xe^{-3\tau}\le1.265\,K^3|B|^3Xe^{-3\tau}. $$
Integrating, $|M|\le0.317K^3X|B|^3e^{-3\tau}$ and $|P-2XBe^{-\tau}|\le0.633K^3X|B|^3e^{-\tau}$. Thus
$$ |V|\le\tfrac Xx|B|e^{-\tau}\left(1+0.475K^3|B|^2\right)\le1.0007\,\tfrac Xx|B|e^{-\tau}, $$
and $|U|\le1.112\,\frac Xx|B|e^{-\tau}$ in the same way. The set is mapped into itself. The nonlinearity is cubic, so the Lipschitz constant of (3.2) in the weighted sup norm is less than $10^{-2}$, and the fixed point exists, is unique in the set, and is analytic in $(\varepsilon,B)$ as a uniform limit of analytic iterates.

At $x=X$ we have $P=2XB$ exactly, so $V(X)-B=M/(2X)$ and $U(X)-(1+\frac1X)B=-\frac M{2X}(1-\frac1X)$. Both are at most $|M(X)|/(2X)\le0.159K^3|B|^3\le0.54|B|^3$. For the derivative, apply the Cauchy estimate on the circle of radius $|B|/2$ about $B$: the function is at most $0.54(1.5)^3|B|^3$ there, which gives $2\cdot0.54\cdot3.375\,|B|^2<3.7|B|^2$. The computation uses the larger constants $2.1|B|^3$ and $6.1|B|^2$. $\square$

Two consequences are used below. First, for $|B|<10^{-2}$ the tail of $N$ satisfies
$$ \int_X^\infty|V^2+\varepsilon U^2|\,x^2dx\le\tfrac94|B|^2(1+|\varepsilon|)X^2\int_0^\infty e^{-2\tau}d\tau\le\tfrac94\cdot46\,|B|^2, \tag{3.3}$$
since $x^2(X/x)^2=X^2=81$ and $1.1172\cdot81/2<45.3$. Second, for real $\varepsilon\ge0$ and $0<B<10^{-2}$ the proof gives $|M|\le2X B e^{-\tau}\cdot10^{-3}$ and $|P-2XBe^{-\tau}|\le 2XBe^{-\tau}\cdot10^{-3}$, so $V=(P+M)/(2x)>0$, $U=((P-M)/2+V)/x>0$ and $V^2+\varepsilon U^2<10^{-3}$ on $[X,\infty)$.

## Matching {#sec.matching}

For complex $(\varepsilon,A)$ let $y^L(x;\varepsilon,A)$ be the solution of (2.3) that is regular at $x=0$ with $V(0)=A$, $U(0)=0$. It is an even and odd power series in $x$ near $0$ and analytic in $(\varepsilon,A)$ as long as it exists. Let $y^R(x;\varepsilon,B)$ be the solution that agrees with Lemma \ref{lem.tail} at $X$, continued to the left. Put
$$ \mathcal F(\varepsilon;A,B)=y^L(x_m;\varepsilon,A)-y^R(x_m;\varepsilon,B)\in\mathbb C^2. $$
A zero of $\mathcal F$ with $B\ne0$ is a decaying solution on $(0,\infty)$.

The interval of $\varepsilon$ is covered by cells. A cell has centre $\varepsilon_0$, half-width $h$, and the complex variable $\sigma$ with $\varepsilon=\varepsilon_0+h\sigma$, $|\sigma|\le1$. For each cell the computation provides polynomials $A_0(\sigma),B_0(\sigma)$ with real coefficients, a real invertible matrix $M$, and numbers $r_0$, $r$, $\delta$ with $|M\mathcal F(\varepsilon;A_0,B_0)|\le r_0$ and $|I-M\,D\mathcal F|\le\delta$ for all $|\sigma|\le1$ and all $(A,B)$ in the ball $\mathcal B_r$ of radius $r$ about $(A_0(\sigma),B_0(\sigma))$, and it checks
$$ r_0+\delta r\le\tfrac34r,\qquad r=4r_0. \tag{3.4}$$
The norm is a scaled maximum norm. Since $A$ and $B$ have different sizes, the program uses two radii $r_A,r_B>0$ and the norm $|(u,v)|=r\max(|u|/r_A,|v|/r_B)$, so that $\mathcal B_r$ is the box $|A-A_0(\sigma)|\le r_A$, $|B-B_0(\sigma)|\le r_B$, and $|I-M\,D\mathcal F|$ is the matrix norm that belongs to it. All statements about $\mathcal B_r$, here and in (3.5), are meant for this box, with $r_A$ and $r_B$ in place of $r$ in the two components.

```{=latex}
\begin{lemma}\label{lem.krawczyk}
If (3.4) holds, then for each $|\sigma|\le1$ the map $\mathcal F(\varepsilon;\cdot)$ has exactly one zero $(A^*,B^*)$ in $\mathcal B_r$. It lies within $r/2$ of the centre, is analytic in $|\sigma|<1$ and real for real $\sigma$, and $D\mathcal F$ is invertible there.
\end{lemma}
```

<!-- statement
id: lem-krawczyk
label: PROVED
-->

*Proof of Lemma \ref{lem.krawczyk}.* From $r=4r_0$ and (3.4), $\delta\le\frac12$. Let $\Phi(z)=z-M\mathcal F(\varepsilon;z)$. Then $|D\Phi|\le\delta\le\frac12$ on the convex set $\mathcal B_r$ and $|\Phi(z)-z_0|\le r_0+\delta r<r$, so $\Phi$ is a contraction of $\mathcal B_r$ and has one fixed point $z^*$. Since $M$ is invertible, fixed points are zeros of $\mathcal F$. Also $|z^*-z_0|\le|\Phi(z_0)-z_0|/(1-\delta)\le2r_0=r/2$. The iterates of $\Phi$ from $z_0(\sigma)$ are analytic in $\sigma$ and converge uniformly, so $z^*$ is analytic. For real $\sigma$ the conjugate of $z^*$ is a zero in $\mathcal B_r$ as well, so $z^*$ is real. Finally $|I-MD\mathcal F|<1$ makes $D\mathcal F$ invertible. $\square$

```{=latex}
\begin{lemma}\label{lem.nondeg}
For real $\varepsilon\ge0$ on the branch, $\ell_+$ has no nonzero kernel element that is square integrable with weight $x^2$.
\end{lemma}
```

<!-- statement
id: lem-nondeg
label: PROVED
-->

*Proof of Lemma \ref{lem.nondeg}.* Near $x=0$ the equation $\ell_+R=0$ has one regular solution up to factors, namely $\partial_Ay^L$, and the solutions independent of it have $R_2\sim x^{-2}$, which is not square integrable. At infinity the coefficients converge exponentially after the terms of order $1/x$ are removed as in the proof of Lemma \ref{lem.tail}, so the square integrable solutions are the multiples of $\partial_By^R$. A nonzero kernel element would make $\partial_Ay^L$ and $\partial_By^R$ dependent at $x_m$. These are the columns of $D\mathcal F$ up to sign, which contradicts Lemma \ref{lem.krawczyk}. $\square$

## Joining the cells {#sec.joining}

Consecutive cells share an end point: $\sigma=\frac34$ in one and $\sigma=-\frac34$ in the next give the same $\varepsilon$, which is checked exactly in integer arithmetic. Let $z_1,r_1$ and $z_2,r_2$ be the centres and radii of the two balls there. The computation checks for both components that
$$ |z_1-z_2|+\tfrac12r_1\le r_2\quad\text{or}\quad|z_1-z_2|+\tfrac12r_2\le r_1. \tag{3.5}$$
In the first case the zero of the first cell, which is within $r_1/2$ of $z_1$, lies in the second ball and equals its unique zero. The second case is the same with the cells exchanged. Hence the zeros form one continuous, piecewise analytic curve. It is in fact analytic: near a shared end point both cells contain a full neighbourhood in $\sigma$, and by continuity the two analytic functions agree there.

## The charge and its derivatives {#sec.charge-derivatives}

On $|\sigma|\le1$ the computation gives $N=N_0(\sigma)+\rho(\sigma)$, with $N_0$ a polynomial and $\rho$ analytic, $|\rho|\le\eta$. The bound $\eta$ contains (3.3). For $|\sigma|\le\frac34$ the circle of radius $\frac14$ about $\sigma$ is in the closed disc, and Cauchy's estimate gives
$$ |\rho|\le\eta,\qquad|\rho'|\le4\eta,\qquad|\rho''|\le2\cdot16\,\eta=32\eta. \tag{3.6}$$
Derivatives in $\varepsilon$ carry the further factors $h^{-1}$ and $h^{-2}$. This bounds $H$ and $H'$ of (2.4) and (2.5) on the real interval $|\sigma|\le\frac34$. The computation proves $H<0$ on the first cells, $H'>0$ on one cell with $H(-\frac34)<0<H(\frac34)$, and $H>0$ on all later cells. So $H$ has exactly one zero $\varepsilon_c$ on $[0,1/9]$, and $H'(\varepsilon_c)>0$. Bisection gives the enclosure
$$ \varepsilon_c\in[0.033039,\,0.033137]. \tag{3.7}$$

## Positivity {#sec.positivity}

For real $\varepsilon$ the computation encloses the solution on each step of $[0,X]$ and checks $V>0$ on all steps. On the initial steps where $t>1$ is verified without interruption from $x=0$, $U>0$ follows from $(x^2U)'=(t-1)Vx^2>0$. On the other steps $U>0$ is checked directly. On $[X,\infty)$ positivity was shown after (3.3). The same enclosures give an upper bound for $V^2+\varepsilon U^2$ on $[0,X]$.

# The spectral problem {#sec.spectral}

## A bound on growth rates {#sec.growth-bound}

```{=latex}
\begin{lemma}\label{lem.energy}
If $\Lambda$ is an eigenvalue of (2.6) with square integrable $(R,S)$, then $|\mathrm{Re}\,\Lambda|\le\sup_{x\ge0}(V^2+\varepsilon U^2)$. This includes $\varepsilon=0$.
\end{lemma}
```

<!-- statement
id: lem-energy
label: PROVED
-->

*Proof of Lemma \ref{lem.energy}.* Take the product of the first equation of (2.6) with $R$ and of the second with $S$ and add. Since $\ell_+=\ell_--W$,
$$ \Lambda D=\langle R,\ell_-S\rangle-\langle S,\ell_-R\rangle+\langle S,WR\rangle,\qquad D=\langle R,GR\rangle+\langle S,GS\rangle. $$
By symmetry of $\ell_-$ the first two terms are a number minus its conjugate, which is purely imaginary. Put $R'=G^{1/2}R$, $S'=G^{1/2}S$ and $p'=(V,-\sqrt\varepsilon U)^T$. Then $p\cdot R=p'\cdot R'$, so
$$ |\langle S,WR\rangle|\le2\int|p'|^2|S'||R'|x^2dx\le\sup|p'|^2\left(\|R'\|^2+\|S'\|^2\right)=\sup(V^2+\varepsilon U^2)\,D. $$
If $D>0$ the claim follows. $D=0$ is possible only for $\varepsilon=0$, with $R_1=S_1=0$. The second rows of (2.6) at $\varepsilon=0$ are $-S_1'-S_2=0$ and $-R_1'-R_2=0$, so then $R=S=0$. $\square$

## The two decay rates {#sec.decay-rates}

```{=latex}
\begin{lemma}\label{lem.roots}
Let $0\le\varepsilon<1$ and let $E$ be in the closed first quadrant. Then $\mathrm{Re}\,\kappa_f\ge\mathrm{Re}\,\kappa_g\ge0$. Moreover $\mathrm{Re}\,\kappa_g=0$ only for real $E\ge1$, and $\mathrm{Re}\,\kappa_f=0$ only for real $E\ge1/\varepsilon$.
\end{lemma}
```

<!-- statement
id: lem-roots
label: PROVED
-->

*Proof of Lemma \ref{lem.roots}.* Write $E=\xi+iy$. We have $\kappa_g^2=1-(1-\varepsilon)E-\varepsilon E^2$, with imaginary part $-y(1-\varepsilon+2\varepsilon\xi)$. This is zero in the closed quadrant only for $y=0$, and then $\kappa_g^2\le0$ means $\xi\ge1$. Next, $\kappa_f^2=1+(1-\varepsilon)E-\varepsilon E^2$ has imaginary part $y(1-\varepsilon-2\varepsilon\xi)$. If $y=0$, it is $\le0$ only for $\xi\ge1/\varepsilon$. If $y\neq0$ and $\xi=(1-\varepsilon)/(2\varepsilon)$, it equals $1+(1-\varepsilon)^2/(4\varepsilon)+\varepsilon y^2>0$. So both principal roots are analytic in the open quadrant and continuous up to the boundary, and the last two claims hold.

The function $h=\mathrm{Re}\,\kappa_f-\mathrm{Re}\,\kappa_g$ is harmonic in the open quadrant. On the imaginary axis $\kappa_g^2$ and $\kappa_f^2$ are conjugate, so $h=0$. On $[0,1)$ we have $\kappa_f^2-\kappa_g^2=2(1-\varepsilon)E\ge0$, so $h\ge0$. For real $E\ge1$ we have $\mathrm{Re}\,\kappa_g=0$, so $h\ge0$. Since $|h|=O(1+|E|)$ is of smaller order than $|E|^2$, the Phragmén-Lindelöf principle in a quadrant gives $h\ge0$. $\square$

## Solutions on the outer interval {#sec.outer}

Take real $\varepsilon\in[0,0.1117]$ and $0<B<10^{-2}$. For $j\in\{f,g\}$ put $C_j=xc_j$ and $D_j=xd_j-c_j/a_j$. Without the profile terms, (2.8) becomes
$$ C_j'=-a_jD_j,\qquad D_j'=-(1-E_j)C_j,\qquad\kappa_j^2=a_j(1-E_j). \tag{4.1}$$
Its decaying solution is $(C_j,D_j)=X(a_j,\kappa_j)e^{-\kappa_j\tau}$, that is $(c_j,d_j)(X)=(a_j,\kappa_j+\frac1X)$. For the index $f$ we also use $P=\kappa_fC_f+a_fD_f$ and $M=\kappa_fC_f-a_fD_f$, which satisfy $P'=-\kappa_fP$ and $M'=\kappa_fM$.

The profile terms add to $c_j'$ and $d_j'$ the quantities
$$ \delta_{1}=\varepsilon td_j+\varepsilon UV(c_f+c_g)-\varepsilon^2U^2(d_f+d_g),\qquad \delta_{2}=tc_j+V^2(c_f+c_g)-\varepsilon UV(d_f+d_g). $$
Let $Y=\frac94B^2$ and $\Sigma=\sum_j(|xc_j|+|xd_j|)$. By Lemma \ref{lem.tail}, $V^2,U^2\le Ye^{-2\tau}$, hence
$$ |x\delta_2|\le2.12\,Ye^{-2\tau}\Sigma,\qquad|x\delta_1|\le0.146\,Ye^{-2\tau}\Sigma. \tag{4.2}$$
Define
$$ \begin{aligned} K_f&=\frac1{|\kappa_f|}+\frac1{|a_f|}\Big(1+\frac1{X|\kappa_f|}\Big),& K_g&=2+\frac1{X|a_g|},\\ \theta_f&=1.1\,Y\Big(|\kappa_f|+|a_f|+\frac1X\Big),& \theta_g&=2.2\,Y\Big(1+\frac1{X|a_g|}\Big)\Big(\frac1\gamma+\frac L{\gamma^2}\Big), \end{aligned} \tag{4.3}$$
with $L=\max(|a_g|,|1-E|)$, $\gamma=2-2\max(0,-\mathrm{Re}\,\kappa_g)$, and $q=\theta_fK_f+\theta_gK_g$.

```{=latex}
\begin{lemma}\label{lem.columns}
Let $a_f\kappa_fa_g\ne0$, $\mathrm{Re}\,\kappa_f\ge|\mathrm{Re}\,\kappa_g|$, $\gamma>0$ and $q<1$. Then (2.8) has two solutions $y^f,y^g$ on $[X,\infty)$ with the following properties.

(a) $y^f=O(e^{-\mathrm{Re}\,\kappa_f\tau})$, its value of $P$ at $X$ is $2a_f\kappa_fX$, and with $w=2|a_f\kappa_f|XK_f/(1-q)$ its values at $X$ satisfy $|M|\le\theta_fw$ and $|C_g|,|D_g|\le\theta_gw$.

(b) $y^g$ has $P(X)=0$, and with $w=X\max(|a_g|,|\kappa_g|)K_g/(1-q)$ its values at $X$ satisfy $|M|\le\theta_fw$ and $|C_g-Xa_g|,|D_g-X\kappa_g|\le\theta_gw$.

(c) $y^f$ and $y^g$ are analytic in $E$ wherever $a_j,\kappa_j$ are and the hypotheses hold. If $\mathrm{Re}\,\kappa_f,\mathrm{Re}\,\kappa_g>0$, they span the solutions that are square integrable at infinity.
\end{lemma}
```

<!-- statement
id: lem-columns
label: PROVED
-->

*Proof of Lemma \ref{lem.columns}.* The profile terms change (4.1) by $x\delta_1$ in $C_j'$ and $x\delta_2-\delta_1/a_j$ in $D_j'$, so the sources of $P',M'$ are $\kappa_fx\delta_1\pm(a_fx\delta_2-\delta_1)$. By (4.2) and $x\ge X$ they are at most $2.2Ye^{-2\tau}(|\kappa_f|+|a_f|+\frac1X)\Sigma$, and the sources of $C_g',D_g'$ are at most $2.2Ye^{-2\tau}(1+\frac1{X|a_g|})\Sigma$.
Let $m_f=\max(|P|,|M|)$ and $m_g=\max(|C_g|,|D_g|)$. From $C_f=(P+M)/(2\kappa_f)$, $D_f=(P-M)/(2a_f)$ and $xd_j=D_j+C_j/(xa_j)$,
$$ \Sigma\le K_fm_f+K_gm_g. \tag{4.4}$$

(a) Multiply all unknowns by $e^{\kappa_f\tau}$. We solve for $P$ from its value at $X$ and for $M,C_g,D_g$ from the value $0$ at infinity. For $P$ the rescaled propagator is $1$, and for $M$ it is at most $1$, so with $\int_0^\infty e^{-2s}ds=\frac12$ the integral terms are at most $\theta_f\sup\Sigma$. For the index $g$ the propagator of (4.1) over a length $s$ is $\cosh(\kappa_gs)I+\kappa_g^{-1}\sinh(\kappa_gs)\,\mathcal A$, where $\mathcal A$ has norm at most $L$. Since $|\kappa_g^{-1}\sinh\kappa_gs|\le se^{|\mathrm{Re}\,\kappa_g|s}$, its norm is at most $(1+Ls)e^{|\mathrm{Re}\,\kappa_g|s}$. The rescaling contributes $e^{-\mathrm{Re}\,\kappa_fs}$, and $\mathrm{Re}\,\kappa_f\ge|\mathrm{Re}\,\kappa_g|$, so the integral term is at most $2.2Y(1+\frac1{X|a_g|})\left(\frac12+\frac L4\right)\sup\Sigma\le\theta_g\sup\Sigma$. By (4.4), $\sup\Sigma\le2|a_f\kappa_f|XK_f+q\sup\Sigma$. Thus the linear integral equation is a contraction in the norm given by the right side of (4.4), it has one solution, and $\sup\Sigma\le w$. The bounds at $X$ follow.

(b) Multiply by $e^{\kappa_g\tau}$. The leading term is $X(a_g,\kappa_g)$ in $(C_g,D_g)$. Solve for $M,C_g,D_g$ from infinity and for $P$ from $P(X)=0$. The propagator of $P$ is now $e^{(\kappa_g-\kappa_f)s}$, at most $1$ in modulus, and that of $M$ from infinity is $e^{-(\kappa_f+\kappa_g)s}$, at most $1$ in modulus. For the index $g$ the factor is at most $(1+Ls)e^{(|\mathrm{Re}\,\kappa_g|-\mathrm{Re}\,\kappa_g)s}$, and with the $e^{-2s}$ of the source its integral is at most $\int_0^\infty(1+Ls)e^{-\gamma s}ds=\frac1\gamma+\frac L{\gamma^2}$. The rest is as in (a).

(c) The iterates are analytic and converge uniformly on compact sets. If both real parts are positive, both solutions decay exponentially. They are independent: at $x=X$ the component $P$ equals $2a_f\kappa_fX\ne0$ for $y^f$ and $0$ for $y^g$, and $y^g\ne0$ because of its limit $X(a_g,\kappa_g)$ in $(C_g,D_g)e^{\kappa_g\tau}$ at infinity, where $a_g\ne0$. By the exponential dichotomy of (4.1), which has two decaying and two growing directions, the space of square integrable solutions has dimension two. $\square$

The error in the original variables follows from $c_j=C_j/x$ and $d_j=(D_j+C_j/(xa_j))/x$: an error $e$ in $(C_g,D_g)$ at $X$ gives errors at most $e/X$ in $c_g$ and $(e+e/(X|a_g|))/X$ in $d_g$, and similarly for the index $f$.

## The two parts of the quadrant {#sec.quadrant}

The energy bound and the restriction $|\mathrm{Im}\,\Lambda|\le8$ leave the set $0\le\mathrm{Re}\,E\le8$, $0\le\mathrm{Im}\,E\le T$, where $T\le20$ is a number chosen for each cell and larger than $\sup(V^2+\varepsilon U^2)$ there. Because $\kappa_g$ has a branch point at $E=1$ we remove a box around it. Let $y_0=\frac{45}{64}$ (the *wide* setting) or $y_0=\frac14$ (the *narrow* setting) and
$$ \mathcal D_1=\big([0,8]+i[0,T]\big)\setminus\big([y_0,\tfrac54]+i[0,\tfrac12]\big). $$
Near $E=1$ we use $k$ with $E=1-k^2$ and
$$ \kappa_g=k\sqrt{1+\varepsilon E},\qquad\kappa_f=\sqrt{(2-k^2)(1-\varepsilon+\varepsilon k^2)}, \tag{4.5}$$
on a rectangle $\mathcal D_2=[k_L,k_R]+i[-\frac{21}{32},\frac{21}{32}]$, where $k_L=-\frac5{32}$ or $-\frac{13}{32}$, and $k_R=\frac{11}{16}$ or $\frac{27}{32}$ in the wide setting and $k_R=\frac{117}{128}$ in the narrow one. (This $k$ is not the scale factor of (2.2), which is not used any more.)

```{=latex}
\begin{lemma}\label{lem.uniform}
Let $0\le\varepsilon\le0.1117$ and $0<B<10^{-2}$.

(a) On $\mathcal D_1$, $q<\frac1{20}$ and $\theta_fK_f/(1-q)<0.041$.

(b) On the box $-\frac{13}{32}\le\mathrm{Re}\,k\le\frac{15}{16}$, $|\mathrm{Im}\,k|\le\frac{21}{32}$ the roots (4.5) are analytic, $\mathrm{Re}\,\kappa_g$ has the sign of $\mathrm{Re}\,k$, and $q<0.006$.

(c) Every $E$ in the removed box has the form $1-k^2$ with $k\in\mathcal D_2$ and $\mathrm{Re}\,k\ge0$, for all admitted $k_L,k_R$.
\end{lemma}
```

<!-- statement
id: lem-uniform
label: PROVED
-->

*Proof of Lemma \ref{lem.uniform}.* We have $Y\le2.25\cdot10^{-4}$.

(a) On $\mathcal D_1$, $|E|\le21.6$, $|1+E|\le22$, $|1-E|\le21.2$ and $\varepsilon|E|\le2.42$. Hence $1\le|a_g|\le2.93$, and $0.106\le1-8\varepsilon\le|a_f|\le2.45$, the lower bound because $\mathrm{Re}\,a_f\ge1-8\varepsilon$. So $0.325\le|\kappa_f|\le7.35$, since $|1+E|\ge1$. This gives $K_f\le15.8$, $\theta_f\le2.46\cdot10^{-3}$, $K_g\le2.12$, and with $\gamma=2$, $L\le21.2$, $\theta_g\le3.2\cdot10^{-3}$. So $q\le0.0389+0.0068<0.046$, and $0.0389/0.954<0.041$.

(b) In the box $|k|^2\le1.31$, $|E|\le2.31$, $|\varepsilon E|\le0.259$. The numbers $1\pm\varepsilon E$ have real part at least $0.74$ and argument less than $15.1^\circ$ in modulus. Since $\mathrm{Re}(2-k^2)\ge2-0.879=1.121$ and $|\mathrm{Im}\,k^2|\le1.231$, the argument of $\kappa_f^2$ is less than $48^\circ+15.1^\circ<90^\circ$. So all roots are analytic. Let $\sqrt{1+\varepsilon E}=\alpha+i\beta$, $\alpha>0$. Then $2\alpha\beta=\varepsilon\,\mathrm{Im}\,E=-2\varepsilon\,\mathrm{Re}\,k\,\mathrm{Im}\,k$, so $\mathrm{Re}\,\kappa_g=\alpha\,\mathrm{Re}\,k-\beta\,\mathrm{Im}\,k=\mathrm{Re}\,k\left(\alpha+\varepsilon(\mathrm{Im}\,k)^2/\alpha\right)$, which has the sign of $\mathrm{Re}\,k$. The factor is at most $1.123+0.056<1.18$, so $\mathrm{Re}\,\kappa_g\ge-0.48$ and $\gamma\ge1.04$. Further $|2-k^2|\ge1.12$ gives $0.91\le|\kappa_f|\le2.05$, so $K_f\le2.62$, $\theta_f\le8.6\cdot10^{-4}$. With $L\le1.31$, $\theta_g\le5.7\cdot10^{-4}\cdot2.2<1.4\cdot10^{-3}$ and $K_g\le2.15$. So $q<0.006$.

(c) Let $k^2=1-E=\xi-iy$, $\xi\in[-\frac14,1-y_0]$, $y\in[0,\frac12]$, and $\mathrm{Re}\,k\ge0$. Then $(\mathrm{Re}\,k)^2=(|k^2|+\xi)/2$ is largest at $\xi=1-y_0$, $y=\frac12$, which gives $\mathrm{Re}\,k<0.664<\frac{11}{16}$ for $y_0=\frac{45}{64}$ and $\mathrm{Re}\,k<0.909<\frac{117}{128}$ for $y_0=\frac14$. And $(\mathrm{Im}\,k)^2=(|k^2|-\xi)/2$ is largest at $\xi=-\frac14$, $y=\frac12$, giving $|\mathrm{Im}\,k|<0.637<\frac{21}{32}$. $\square$

The condition $\mathrm{Re}\,\kappa_f\ge|\mathrm{Re}\,\kappa_g|$ of Lemma \ref{lem.columns} holds on $\mathcal D_1$ by Lemma \ref{lem.roots}. On $\mathcal D_2$ it is checked by the computation on the boundary, and it follows inside because $\mathrm{Re}\,\kappa_f\mp\mathrm{Re}\,\kappa_g$ are harmonic there.

# The Evans function {#sec.evans}

Let $y^{L,1},y^{L,2}$ be the solutions of (2.8) that are regular at the origin with data $(c_f,d_f,c_g,d_g)(0)=(1,0,0,0)$ and $(0,0,1,0)$. They are entire in $E$. With $y^f,y^g$ from Lemma \ref{lem.columns}, continued to the matching point $x_m=\frac32$, put
$$ F(E)=\det\left[y^{L,1},y^{L,2},y^f,y^g\right](x_m). \tag{5.1}$$
All coefficients are real for real $E$, so $F(\bar E)=\overline{F(E)}$ wherever both sides are defined. When $\mathrm{Re}\,\kappa_f,\mathrm{Re}\,\kappa_g>0$, $F(E)=0$ if and only if (2.8) has a nonzero solution that is regular at the origin and square integrable, that is, if and only if $\Lambda=iE$ is an eigenvalue.

## A normalization with symmetry {#sec.symmetry}

The system (2.8) is unchanged under $E\mapsto-E$ together with the exchange of the indices $f$ and $g$. The columns $y^f,y^g$ do not respect this exchange, because $P$ is prescribed at $X$ and not at infinity. The next lemma repairs this.

```{=latex}
\begin{lemma}\label{lem.even}
Let $\varepsilon$ and $B$ be as in Lemma \ref{lem.uniform}. There is a function $\alpha$, analytic and without zeros on the interior of $\mathcal D_1$ and near its part on the axes, with $\alpha(\bar E)=\overline{\alpha(E)}$ and
\[ |\alpha-1|\le\frac{\theta_fK_f}{1-q}<0.041, \]
such that $F_\infty=F/\alpha$ satisfies $F_\infty(-E)=F_\infty(E)$ in a neighbourhood of the imaginary axis. Consequently $F_\infty$ is an analytic function of $\zeta=E^2$, and it is real on the imaginary axis and on $[0,y_0]$.
\end{lemma}
```

<!-- statement
id: lem-even
label: PROVED
-->

*Proof of Lemma \ref{lem.even}.* In the proof of Lemma \ref{lem.columns}(a), the rescaled function $e^{\kappa_f\tau}P$ of $y^f$ is $2a_f\kappa_fX$ plus the integral of a source that is $O(e^{-2\tau})$. So it has a limit $2a_f\kappa_fX\,\alpha$ at infinity, and
$$ |\alpha-1|\le\frac{\theta_f\sup\Sigma}{2|a_f\kappa_f|X}\le\frac{\theta_fK_f}{1-q}, $$
which is less than $0.041$ by Lemma \ref{lem.uniform}. The limit is uniform, so $\alpha$ is analytic, and it inherits the conjugation symmetry.

Let $\mathcal N$ be the set of $E$ near the imaginary axis with $\mathrm{Re}\,\kappa_f,\mathrm{Re}\,\kappa_g>0$ and $|\mathrm{Re}\,\kappa_f-\mathrm{Re}\,\kappa_g|<1$. It is a neighbourhood of the imaginary axis, on which the two real parts are equal and positive, and it is invariant under $E\mapsto-E$ and $E\mapsto\bar E$. For $E\in\mathcal N$ let $f_\infty$ be the solution of (2.8) near infinity with
$$ (C_f,D_f)=\left(X(a_f,\kappa_f)+o(1)\right)e^{-\kappa_f\tau},\qquad(C_g,D_g)=o\left(e^{-\kappa_f\tau}\right). $$
It exists: in the rescaled integral equation of Lemma \ref{lem.columns}(a) with all integrals taken from infinity, every propagator over a length $s$ is at most $(1+Ls)e^{\nu s}$ with $\nu<1$, the source carries $e^{-2s}$, and the equation is a contraction on $[X_1,\infty)$ for large $X_1$. It is analytic in $E$. It is unique among solutions whose components of index $g$ are $O(e^{-(\mathrm{Re}\,\kappa_f+\eta)\tau})$ for some $\eta>0$ with $\mathrm{Re}\,\kappa_f+\eta>\mathrm{Re}\,\kappa_g$. Indeed, the difference of two such solutions decays and has zero leading coefficient in both pairs, so it vanishes, since a decaying solution is determined by its two leading coefficients. Let $g_\infty$ be the solution obtained by exchanging the indices.

Where $\mathrm{Re}\,\kappa_f\ge\mathrm{Re}\,\kappa_g$, the solution $y^f$ has rescaled components of index $g$ that are $O((1+\tau)e^{-2\tau})$, and its leading coefficient is $\alpha$ times that of $f_\infty$. So $y^f=\alpha f_\infty$. The solution $y^g$ decays and has the same leading coefficient of index $g$ as $g_\infty$, so $y^g-g_\infty$ is a multiple of $f_\infty$. Hence
$$ F=\alpha\det\left[y^{L,1},y^{L,2},f_\infty,g_\infty\right](x_m). \tag{5.2}$$
The determinant in (5.2) is analytic on $\mathcal N$, so it is the continuation of $F_\infty$ to all of $\mathcal N$. Under $E\mapsto-E$ we have $a_f\leftrightarrow a_g$ and $\kappa_f\leftrightarrow\kappa_g$. The two left columns are exchanged, the two right columns are exchanged, and the rows are permuted by $(c_f,d_f)\leftrightarrow(c_g,d_g)$, which is an even permutation. So the determinant does not change, and $F_\infty$ is even on $\mathcal N$.

With the conjugation symmetry, $F_\infty(-\bar E)=\overline{F_\infty(E)}$, so $F_\infty$ is real on the imaginary axis. It is real on $[0,y_0]$, where all quantities are real. An even analytic function near the imaginary axis is an analytic function of $E^2$, and off that axis $E\mapsto E^2$ is injective on the closed first quadrant. $\square$

## Counting on the first region {#sec.count-first}

Let $\mathcal W$ be the set of $\zeta=E^2$ and $\zeta=\overline{E^2}$ with $E$ in the interior of $\mathcal D_1$ or on the open segments $(0,iT)$, $[0,y_0)$ of its boundary. By reflection, $F_\infty$ is analytic in $\zeta$ on $\mathcal W$. The segment $[\frac54,8]$ is not part of $\mathcal W$: there $E>1$ and $\kappa_g$ is imaginary, with different limits from the two sides. The removed box and its mirror image, joined by this slit to the outer boundary, are cut out of a region that is otherwise simply connected, so $\mathcal W$ is simply connected.

```{=latex}
\begin{lemma}\label{lem.count}
Let $\Gamma_1$ be the path
\[ y_0\to y_0+\tfrac i2\to\tfrac54+\tfrac i2\to\tfrac54\to8\to8+iT\to iT, \]
where on $[\frac54,8]$ the limits from the upper side are used. If $F\ne0$ on $\Gamma_1$, the change of $\arg F_\infty$ along $\Gamma_1$ is $n\pi$, where $n$ is the number of zeros of $F_\infty$ in $\mathcal W$ as a function of $\zeta$, with multiplicity.
\end{lemma}
```

<!-- statement
id: lem-count
label: PROVED
-->

*Proof of Lemma \ref{lem.count}.* The image of $\Gamma_1$ under $E\mapsto E^2$, followed by its reflection, is the positively oriented boundary of $\mathcal W$, with both sides of the slit traversed. On $\Gamma_1$ and up to it, $F_\infty$ is continuous, because $a_f$ and $\kappa_f$ do not vanish there: $\varepsilon E=1$ would need $E\ge8.9$. By the argument principle the total change of argument is $2\pi n$, and by $F_\infty(\bar\zeta)=\overline{F_\infty(\zeta)}$ the two halves contribute equally. The end points $\zeta=y_0^2$ and $\zeta=-T^2$ are real, and $F_\infty$ is real at both, which is consistent with a multiple of $\pi$. $\square$

The computation encloses $F$ and not $F_\infty$. By Lemma \ref{lem.even}, $|\arg\alpha|<2.4^\circ$ at $iT$, and at $y_0$ both $F$ and $\alpha$ are real with $\alpha>0$. So the change of $\arg F$ along $\Gamma_1$ is within $2.4^\circ$ of $n\pi$. The computation determines it within $45^\circ$ (Section \ref{sec.cert}), which identifies $n$.

No value of $F$ on the segments $[0,y_0]$ and $[0,iT]$ is needed. In particular the zero at $E=0$ is counted without evaluating $F$ near it.

## Counting near the branch point {#sec.count-branch}

On $\mathcal D_2$, $F$ is an analytic function of $k$ by Lemmas \ref{lem.columns} and \ref{lem.uniform}(b), and $F(\bar k)=\overline{F(k)}$. The number of its zeros in $\mathcal D_2$ is the winding number of $F$ along the boundary, and by the reflection it is found from the upper half of the boundary, whose end points are real.

```{=latex}
\begin{lemma}\label{lem.window}
If $F$ has at most one zero in $\mathcal D_2$, counted with multiplicity, then no $E$ with $\mathrm{Im}\,E\ne0$ in the box $[y_0,\frac54]+i[0,\frac12]$ is a zero of $F$.
\end{lemma}
```

<!-- statement
id: lem-window
label: PROVED
-->

*Proof of Lemma \ref{lem.window}.* By Lemma \ref{lem.uniform}(c) such an $E$ is $1-k^2$ with $k\in\mathcal D_2$ and $\mathrm{Re}\,k\ge0$. Since $\mathrm{Im}\,E=-2\,\mathrm{Re}\,k\,\mathrm{Im}\,k\ne0$, $\mathrm{Re}\,k>0$ and $k$ is not real. For $\mathrm{Re}\,k>0$ the roots (4.5) have positive real part, so they are the roots used in (5.1). If $F(k)=0$ then $F(\bar k)=0$ as well, which gives two zeros. $\square$

A zero with $\mathrm{Re}\,k<0$ belongs to a solution that grows at infinity. It is not an eigenvalue, and it does no harm, because the lemma only uses the number of zeros.

## Order of zeros {#sec.order}

```{=latex}
\begin{lemma}\label{lem.order}
Let $\mathrm{Re}\,\kappa_f,\mathrm{Re}\,\kappa_g>0$ at $E_0$ and let $\Lambda_0=iE_0$ be an eigenvalue. The order of the zero of $F$ at $E_0$ is the algebraic multiplicity of $\Lambda_0$, that is, the sum of the lengths of a complete set of Jordan chains of (2.6).
\end{lemma}
```

<!-- statement
id: lem-order
label: PROVED
-->

*Proof of Lemma \ref{lem.order}.* Write (2.6) as $\mathcal L y=\Lambda\mathcal Gy$ with $y=(R,S)$, $\mathcal L(R,S)=(\ell_-S,-\ell_+R)$ and $\mathcal G(R,S)=(GR,GS)$. Let
$$ \mathcal M(E)=\left[y^{L,1},y^{L,2},-y^f,-y^g\right](x_m), $$
so that $\det\mathcal M=F$. Suppose $v(E)$ is a polynomial with $v(E_0)\ne0$ and $\mathcal M(E)v(E)=O((E-E_0)^m)$. Let $z(x,E)=v_1y^{L,1}+v_2y^{L,2}$ for $x\le x_m$ and $z=v_3y^f+v_4y^g$ for $x\ge x_m$. Each side solves (2.8) for every $E$, and the jump at $x_m$ is $O((E-E_0)^m)$. So the Taylor coefficients $z_0,\dots,z_{m-1}$ at $E_0$ are continuous at $x_m$, they decay exponentially, and differentiating the equation shows that
$$ (\mathcal L-\Lambda_0\mathcal G)z_0=0,\qquad(\mathcal L-\Lambda_0\mathcal G)z_j=i\mathcal Gz_{j-1}, $$
which is a Jordan chain of length $m$ up to the factors $i^j$. Conversely, let $z_0,\dots,z_{m-1}$ be a chain. For $x\le x_m$ the function $z_0+\dots+(E-E_0)^{m-1}z_{m-1}$ solves (2.8) up to $O((E-E_0)^m)$ and is regular at $0$, so by variation of constants it agrees with a combination $v_1(E)y^{L,1}+v_2(E)y^{L,2}$ up to that order; for $x\ge x_m$ the same holds with $y^f,y^g$. This gives $v$ with $\mathcal Mv=O((E-E_0)^m)$. So Jordan chains correspond to root functions of $\mathcal M$. By the local Smith form of an analytic matrix function, the sum of the lengths of a complete set of these is the order of the zero of $\det\mathcal M$. The argument does not use that $G$ is invertible, so it covers $\varepsilon=0$. $\square$

## The zero at the origin {#sec.origin}

```{=latex}
\begin{lemma}\label{lem.zero}
At $E=0$, $F_\infty$ vanishes. As a function of $\zeta$, its zero at $\zeta=0$ is simple if $\varepsilon=0$ or $Q'(\omega)\ne0$, and has order at least two if $\varepsilon>0$ and $Q'(\omega)=0$.
\end{lemma}
```

<!-- statement
id: lem-zero
label: PROVED
-->

*Proof of Lemma \ref{lem.zero}.* Regular solutions of $\ell_-S=0$ form a one-dimensional space, and $S_0=(V,U)$ is one of them. The kernel of $\ell_+$ is zero by Lemma \ref{lem.nondeg}. So the eigenspace at $\Lambda=0$ is spanned by $x_0=(0,S_0)$, there is one Jordan chain, and its length is the order of the zero in $E$. That order is even by Lemma \ref{lem.even}.

At $E=0$ the decay rates are $1$, so $\ell_\pm$ are self-adjoint Fredholm operators for the form $\langle\cdot,\cdot\rangle$. Since $\ell_+$ has no kernel there is a unique $R_1$ with $\ell_+R_1=-GS_0$, and $x_1=(R_1,0)$ continues the chain. The next element needs $\ell_-S_2=GR_1$, which is solvable if and only if $\langle S_0,GR_1\rangle=0$.

Let $\varepsilon>0$. Differentiating the profile equations in $\omega$, in the original variables, gives $L_+\partial_\omega\phi_\omega=\phi_\omega$, where $L_+$ is the linearized profile operator. In the scaled variables this says that $R_1$ is a negative multiple of $\partial_\omega\phi_\omega$. Since $G$ is the weight of the charge density $V^2+\varepsilon U^2$, $\langle S_0,GR_1\rangle$ is a nonzero multiple of $\langle\phi_\omega,\partial_\omega\phi_\omega\rangle$, that is, of $Q'(\omega)$. So the chain has length two if $Q'(\omega)\ne0$. If $Q'(\omega)=0$ its length is at least three, hence at least four.

Let $\varepsilon=0$. Then $U=-V'$ and the second components can be eliminated: $R_1=(a,-a')$ with $L_+a=-V$, $L_+=-\Delta+1-3V^2$. The function $\psi=V+xV'$ satisfies $L_+\psi=-2V$, by differentiating the scaled solutions $sV(sx)$ of $-\Delta w+s^2w=w^3$ at $s=1$. So $a=\psi/2$, and in three dimensions
$$ \langle V,a\rangle=\tfrac12\left(\|V\|^2-\tfrac32\|V\|^2\right)=-\tfrac14\|V\|^2\ne0. \qquad\square $$

# From counts to stability {#sec.stability}

We now combine the counts. The inputs supplied by the computation are the following, with the cells and values of $T$, $y_0$, $k_L$, $k_R$ listed in Section \ref{sec.cert}. Let $\varepsilon_1=\frac{2472}{65536}$, which is a common end point of two cells.

(I) For $0\le\varepsilon\le\varepsilon_1$ the wide setting gives two zeros of $F_\infty$ in $\mathcal W$. For $\varepsilon_1\le\varepsilon\le\frac19$ the setting used gives one. At $\varepsilon_1$ both the wide setting with $T=14$ and the narrow setting with $T=13$ hold.

(II) In every cell $F$ has at most one zero in $\mathcal D_2$.

(III) On every cell $\sup(V^2+\varepsilon U^2)<T$.

(IV) $Q'(\omega)$ vanishes for exactly one $\varepsilon_c\in(0,\frac19]$, and $\varepsilon_c<\varepsilon_1$.

By Lemma \ref{lem.zero}, for $\varepsilon\le\varepsilon_1$ the function $F_\infty/\zeta$ has exactly one zero $\zeta_*(\varepsilon)$ in $\mathcal W$, and for $\varepsilon\ge\varepsilon_1$ the only zero of $F_\infty$ in $\mathcal W$ is $\zeta=0$. By conjugation symmetry $\zeta_*$ is real.

```{=latex}
\begin{lemma}\label{lem.start}
$\zeta_*(0)<0$.
\end{lemma}
```

<!-- statement
id: lem-start
label: PROVED
-->

*Proof of Lemma \ref{lem.start}.* At $\varepsilon=0$, (2.6) reduces to $\Lambda R=L_-S$, $\Lambda S=-L_+R$ for radial scalar functions on $\mathbb R^3$, where
$$ L_-=-\Delta+1-V^2,\qquad L_+=-\Delta+1-3V^2=L_--2V^2. $$
Since $L_-V=0$ and $V>0$, $L_-\ge0$ with kernel spanned by $V$, and its inverse is bounded on $V^\perp$. We use $L_+V=-2V^3$, $L_+\psi=-2V$ and $\langle\psi,V\rangle=-\frac12\|V\|^2$ from the proof of Lemma \ref{lem.zero}. The function $V+2\psi$ is orthogonal to $V$, and
$$ \langle V+2\psi,L_+(V+2\psi)\rangle=-2\int V^4-8\|V\|^2+4\|V\|^2<0. \tag{6.1}$$
Minimize $J(R)=\langle R,L_+R\rangle$ over radial $R\in H^1$ with $R\perp V$ and $\langle R,L_-^{-1}R\rangle=1$. With $b=\langle R,L_-R\rangle$ we have $\|R\|^2\le b^{1/2}$ by the Cauchy-Schwarz inequality, so with $m=\sup V^2$
$$ J(R)\ge b-2m\,b^{1/2}\ge-m^2. \tag{6.2}$$
So $J$ is bounded below. By (6.1) its infimum is $-\mu$ with $0<\mu\le m^2$, and (6.2) bounds $b$ along a minimizing sequence, which is then bounded in $H^1$. Pass to a weak limit $R_*$. The term $\int V^2R^2$ is weakly continuous because $V$ decays, and $\langle R,L_-R\rangle$ and $\langle R,L_-^{-1}R\rangle$ are weakly lower semicontinuous. So $J(R_*)\le-\mu$ and $a_*=\langle R_*,L_-^{-1}R_*\rangle\le1$. By homogeneity $J(R_*)\ge-\mu a_*$. Hence $a_*=1$ and $R_*$ is a minimizer. It satisfies
$$ L_+R_*=-\mu L_-^{-1}R_*+\beta V $$
with a real multiplier $\beta$. Put $\Lambda=\sqrt\mu$ and $S=\Lambda L_-^{-1}R_*-\frac\beta\Lambda V$. Then $L_-S=\Lambda R_*$ and $\Lambda S=-L_+R_*$. So $\Lambda$ is an eigenvalue with $0<\Lambda\le m<T$, by (III). Then $E=i\Lambda$ is a zero in $\mathcal D_1$, by the symmetry $E\mapsto-E$, and $\zeta=-\Lambda^2$ is a nonzero zero of $F_\infty$ in $\mathcal W$. It is $\zeta_*(0)$. $\square$

```{=latex}
\begin{proposition}\label{prop.sign}
$\zeta_*$ is continuous on $[0,\varepsilon_1]$, $\zeta_*<0$ on $[0,\varepsilon_c)$, $\zeta_*(\varepsilon_c)=0$ and $\zeta_*>0$ on $(\varepsilon_c,\varepsilon_1]$.
\end{proposition}
```

<!-- statement
id: prop-sign
label: PROVED
certificate: [results/profile.txt, results/evans.txt]
-->

*Proof of Proposition \ref{prop.sign}.* Within a cell, $F_\infty/\zeta$ is jointly continuous, analytic in $\zeta$, has no zero on the boundary of $\mathcal W$, and has one simple zero inside. So $\zeta_*$ is continuous there. At a common end point of two cells with different $T$, the zero found in the region with the larger $T$ is real, and it is not $-y^2$ with $y$ at least the smaller $T$, by Lemma \ref{lem.energy} and (III) for the other cell. So both cells give the same $\zeta_*$, and $\zeta_*$ is continuous on $[0,\varepsilon_1]$.

By Lemma \ref{lem.zero}, $\zeta_*(\varepsilon)=0$ if and only if $\varepsilon>0$ and $Q'=0$, that is, only at $\varepsilon_c$. With Lemma \ref{lem.start}, $\zeta_*<0$ on $[0,\varepsilon_c)$, and $\zeta_*$ has one sign on $(\varepsilon_c,\varepsilon_1]$. We find it at $\varepsilon_1$. In the narrow setting the only zero in $\mathcal W$ is $\zeta=0$. In the wide setting $\zeta_*(\varepsilon_1)$ is a further one. So its root $E_*$ in the closed first quadrant lies in the box $[\frac14,\frac{45}{64}]+i[0,\frac12]$, or has $13\le\mathrm{Im}\,E_*<14$. As $\zeta_*$ is real, $E_*$ is real or imaginary. The second case would make $E_*=iy$ with $y\ge13$ an eigenvalue, against Lemma \ref{lem.energy} and $\sup(V^2+\varepsilon U^2)<13$. So $E_*$ is in the box, it is real and positive, and $\zeta_*(\varepsilon_1)>0$. $\square$

```{=latex}
\begin{proposition}\label{prop.count}
Let $0<\varepsilon\le\frac19$. The set of eigenvalues $\Lambda$ with $\mathrm{Re}\,\Lambda>0$ and $|\mathrm{Im}\,\Lambda|\le8$ is $\{\sqrt{-\zeta_*(\varepsilon)}\}$ if $\varepsilon<\varepsilon_c$, and this eigenvalue is algebraically simple. The set is empty if $\varepsilon\ge\varepsilon_c$.
\end{proposition}
```

<!-- statement
id: prop-count
label: PROVED
certificate: [results/profile.txt, results/evans.txt]
-->

*Proof of Proposition \ref{prop.count}.* Let $\Lambda$ be such an eigenvalue and $E=-i\Lambda$. The eigenvalues are symmetric under $E\mapsto-E$ and $E\mapsto\bar E$. So there is an eigenvalue $E'$ with $0\le\mathrm{Re}\,E'\le8$ and $\mathrm{Im}\,E'=\mathrm{Re}\,\Lambda>0$, and $\mathrm{Im}\,E'<T$ by Lemma \ref{lem.energy} and (III). It is not in the removed box, by (II) and Lemma \ref{lem.window}. It is not on $\Gamma_1$, where $F\ne0$. So $E'^2$ is a zero of $F_\infty$ in $\mathcal W$ that is not zero and not positive. For $\varepsilon\ge\varepsilon_1$ there is none. For $\varepsilon\le\varepsilon_1$ the only candidate is $\zeta_*$, and by Proposition \ref{prop.sign} it is negative only for $\varepsilon<\varepsilon_c$. In that case $E'=i\sqrt{-\zeta_*}$, so $\Lambda=\sqrt{-\zeta_*}$, and conversely this is an eigenvalue. The zero of $F_\infty$ at $\zeta_*\ne0$ is simple in $\zeta$, so it is simple in $E$, and Lemma \ref{lem.order} shows that $\Lambda$ is algebraically simple. $\square$

# The certificate {#sec.cert}

This section lists what the program `soler_cert.c` computes and every inequality it tests. A failed test prints the name of the test and stops the program with a nonzero status, so a completed run means that all of them hold.

## Arithmetic {#sec.arithmetic}

All numbers are IEEE double precision. The rounding mode is set once to upward and is tested at the start of the run. A lower bound of a quantity is computed as the negative of an upper bound of its negative. Only addition, subtraction, multiplication and division of the hardware are used. There is no call to a mathematical library, no hardware square root, no fused multiply-add and no extended precision. The compiler is told not to reorder or contract operations.

A function of the parameters is represented by a polynomial with interval or floating-point coefficients and a remainder bound that holds on the closed polydisc. The parameters are the variable $\sigma$ of the cell, with $|\sigma|\le1$, truncated at total degree $7$, and one complex variable for the spectral parameter, truncated at degree $8$. The norm of a polynomial on the polydisc is bounded by the sum of the absolute values of its coefficients. Every product adds the norm of the discarded terms to the remainder.

A square root of such a function $p$, which is needed for $\kappa_f$ and $\kappa_g$, is found as follows. Let $s$ be an approximate root, a polynomial, with $|s^2-p|\le d$ and $|s|\ge m$ on the polydisc, and suppose $d<m^2$. Then $p=s^2(1+w)$ with $|w|\le d/m^2<1$, so $p$ has the analytic root $s\sqrt{1+w}$ with the principal branch, and $|\sqrt{1+w}-1|\le|w|$ gives
$$ |s\sqrt{1+w}-s|=\frac{|p-s^2|}{|s|\,|\sqrt{1+w}+1|}\le\frac dm, \tag{7.1}$$
because $\mathrm{Re}\sqrt{1+w}>0$. The program tests $d<m^2$ and that the remainder is less than $10^{-3}$, and it tests that the centre value lies on the branch required by Section \ref{sec.evans}: $\mathrm{Re}\,\kappa_f>0$, and $\mathrm{Re}\,\kappa_g>0$ or, on the cut $E>1$, $\mathrm{Re}\,\kappa_g=0$ with $\mathrm{Im}\,\kappa_g<0$. In the variable $k$ the function $\kappa_g$ is $k\sqrt{1+\varepsilon E}$, and the test is applied to the factor $\sqrt{1+\varepsilon E}$. Since the enclosed root is analytic and has no zero on the polydisc, the value at the centre fixes the branch on the whole polydisc. The program stops if any of these tests fails.

## Integration of the profile {#sec.cert.step}

The outward integration goes from $0$ to $x_m=\frac32$ in $16$ steps of length $\frac3{32}$, the inward one from $9$ to $\frac32$ in $40$ steps of length $\frac3{16}$. Both have exact binary end points. On a step the solution is approximated by a polynomial of degree $18$ in $x$ whose coefficients are functions of the parameters as above. The recurrence for the coefficients is the one of (2.3) multiplied by $x$. On the first step it is started from the regular solution, so that the coefficient of index $m+1$ of $U$ is divided by $m+3$.

Let $\tilde y$ be the approximation, $\delta(x)$ its defect in (2.3), and $e=y-\tilde y$. Then $e'=\bar Je+\delta$, where $\bar J$ is the average over the segment from $\tilde y$ to $y$ of
$$ J=\begin{pmatrix}2\varepsilon UV&-(1-\varepsilon t)-2\varepsilon^2U^2\\-(1-t)+2V^2&-\frac2x-2\varepsilon UV\end{pmatrix}. \tag{7.2}$$
For a norm with positive weights let $\mu(J)$ be the logarithmic norm. Then
$$ \frac{d^+}{dx}|e|\le\mu\,|e|+|\delta|,\qquad \mu\ge\sup\mu(\bar J). \tag{7.3}$$
The term $-\frac2x$ is nonpositive on the diagonal and is dropped when $x$ increases. When $x$ decreases it is kept with its largest value. A radius for $|e|$ on the step is assumed first, $\mu$ is bounded on the tube of that radius about $\tilde y$, and the bound obtained from (7.3) is tested to be smaller than the assumed radius. By continuity the solution then exists on the step and stays in the tube. Each step is divided into $4$ equal parts, so that norms are not taken over the whole step at once.

The derivatives of the solution in $A$ and in $B$ solve the linear equation with matrix (7.2) and are enclosed in the same way, over the whole ball $\mathcal B_r$. At $x=9$ the starting values are those of Lemma \ref{lem.tail}, with the remainder $2.1|B|^3$ for the values and $6.1|B|^2$ for the derivative. The integral $N$ is the integral of the enclosed function, to which $\frac94\cdot46\,|B|^2$ is added by (3.3).

## Tests on the profile {#sec.tests-profile}

For each of the $34$ cells the program tests the following, in this order of use.

1. $|B|<10^{-2}$ on the cell, including the radius of the ball. This is the hypothesis of Lemma \ref{lem.tail} and of the lemmas of Sections \ref{sec.spectral} and \ref{sec.evans}.
2. The Krawczyk condition (3.4).
3. $V>0$ on every part of every step. While $t>1$ is certain, $(x^2U)'=x^2(t-1)V>0$ gives $U>0$. From the first part on which $t\le1$ is possible, $U>0$ is tested directly. Beyond $x=9$ both signs follow from the remark after (3.3).
4. The supremum of $V^2+\varepsilon U^2$ on $[0,9]$ is less than the number $T$ of the cell. The enclosures obtained are less than $T$ by more than $10^{-3}$, which is the bound for $x\ge9$ found after (3.3). This is input (III).
5. The end points of consecutive cells agree as integers, and (3.5) holds there.
6. The sign of $H$. The interval $|\sigma|\le\frac34$ is divided into $32$ parts and (3.6) is used on each. On $11$ cells $H<0$. On the next cell $H'>0$, $H(-\frac34)<0$ and $H(\frac34)>0$. On the remaining $22$ cells $H>0$. This is input (IV).

The cells are given by integers. With the unit $2^{-16}$, a cell of index $n$ has width $6n$, and the disc $|\sigma|\le1$ has radius $4n$. The values of $n$ are $28,28,30,30$, then $32$ four times, $34$ four times, $16,16$, then $20$ four times, $48$ fourteen times, and $28,28$. The sum of the widths is $7320$, and $\frac{7320}{65536}>\frac19$.

## Tests on the Evans function {#sec.tests-evans}

The columns of (5.1) are integrated by the method above, applied to (2.8) with the enclosed profile as coefficient. The equation is linear, so no radius needs to be assumed. The left columns start from their power series at $0$. The right columns start at $x=9$ from Lemma \ref{lem.columns}, whose hypotheses, including $q<1$, are tested with outward rounding. The result is an enclosure of $F$ on a disc of spectral parameters, for all $\varepsilon$ of the cell. The settings are in the table.

| Cells | Upper end of $\varepsilon$ | $y_0$ | $k_R$ | $T$ | Zeros, $\mathcal W$ | Zeros, $\mathcal D_2$ |
|:--|:--|:--|:--|:--|:--|:--|
| 0 to 11 | $2280/65536$ | $45/64$ | $11/16$ | 20, 20, 18, 18, 17, 17, 16, 16, 15, 15, 14, 14 | 2 | 0 |
| 12, 13 | $2472/65536$ | $45/64$ | $27/32$ | 14, 14 | 2 | 1 |
| 14 to 17 | $2952/65536$ | $1/4$ | $117/128$ | 13 | 1 | 1 |
| 18 to 29 | $6408/65536$ | $45/64$ | $11/16$ | 13, 13, 12, 12, 11, 11, 11, 11, 10, 10, 10, 10 | 1 | 1 |
| 30 to 33 | $7320/65536$ | $45/64$ | $11/16$ | 9 | 1 | 0 |

: The settings of the two contours on the $34$ cells and the number of zeros found inside each.

The left side of $\mathcal D_2$ is at $k_L=-\frac5{32}$ if the centre of the cell is less than $0.065$ or more than $0.097$, and at $k_L=-\frac{13}{32}$ otherwise.

The contour is $\Gamma_1$ for the first count and the upper half of $\partial\mathcal D_2$ for the second. It is cut into straight pieces, and the range $|\sigma|\le\frac34$ into subintervals. For each piece and each subinterval the enclosure of $F$ is a disc with centre $z$ and radius $\rho$. The program tests
$$ 4\rho^2<|z|^2. \tag{7.4}$$
Then $F\ne0$ on the piece, and $\arg F$ differs from $\arg z$ by less than $30^\circ$. If (7.4) fails, the piece is divided, into at most $32$ parts, and then the subinterval is halved, at most $9$ times. If it still fails, the program stops.

The number of turns is found from the octants of the centres $z$. Neighbouring pieces share an end point, so their arguments differ by less than $60^\circ$, and the program tests that their octants differ by at most two. The sum of the octant steps, each taken as the one of smallest size, therefore follows a continuous branch of the argument, with an error at each end of at most one octant. At the first and the last end point $F$ is real, or real up to the factor $\alpha$ of Lemma \ref{lem.even}. The program tests that the first and last centres lie in octants adjacent to the real axis. So the change of $\arg F$ along the contour is within $45^\circ$ of the multiple of $\pi$ that is reported, as was used in Section \ref{sec.evans}. The upper half of $\partial\mathcal D_2$ is traversed clockwise, and its count is taken with the opposite sign.

Three further tests belong to this part.

1. The value of the count is $0$, $1$ or $2$ as in the table, and the same for every subinterval of $\sigma$ of a cell. This gives inputs (I) and (II).
2. The enclosure of $F(0)$ contains $0$, as Lemma \ref{lem.zero} requires.
3. For $\sigma\in\{-\frac34,0,\frac34\}$ the enclosures of $F$ at the points shared by neighbouring pieces meet. This is a check of the program and not a step of the proof.

With these tests the inputs (I) to (IV) are established on all cells, and the theorems follow.

# Proofs of the theorems {#sec.proofs}

*Proof of Theorem \ref{thm.branch}.* For each cell, (3.4) holds and Lemma \ref{lem.krawczyk} gives a zero of $\mathcal F$ that is analytic in $\varepsilon$ and real for real $\varepsilon$. By (3.5) these zeros form one real-analytic curve $(A^*,B^*)(\varepsilon)$ on $[0,\frac19]$. The solution $(V,U)$ of (2.3) that starts from $A^*$ at the origin equals at $x_m$ the solution that starts from $B^*$ at $X$, so it exists on $[0,\infty)$ and decays exponentially by Lemma \ref{lem.tail}. It is positive by the third test on the profile. It depends analytically on $\varepsilon$. The scaling of Section \ref{sec.reduction}, with $\varepsilon=(1-\omega)/(1+\omega)$, maps $[0.8,1)$ onto $(0,\frac19]$ and carries $(V,U)$ to a solution $(v_\omega,u_\omega)$ of the profile equations, with the same signs, decay and analyticity. The linearization of the profile equations is $\ell_+$ up to this scaling, and Lemma \ref{lem.nondeg} gives the last statement. $\square$

*Proof of Theorem \ref{thm.turn}.* By the last test on the profile and (3.7), $H$ has exactly one zero $\varepsilon_c$ on $(0,\frac19]$, with $H<0$ to the left, $H>0$ to the right and $H'(\varepsilon_c)>0$. By Lemma \ref{lem.H}, $Q'(\omega)$ has the sign of $-H(\varepsilon)$ and $Q''(\omega_c)>0$ at $\omega_c=(1-\varepsilon_c)/(1+\varepsilon_c)$. Since $\varepsilon$ decreases in $\omega$, $Q'<0$ on $[0.8,\omega_c)$ and $Q'>0$ on $(\omega_c,1)$. The enclosure of $\omega_c$ is (3.7) transformed with outward rounding. $\square$

*Proof of Theorem \ref{thm.main}.* An eigenvalue $\lambda$ of the linearization in the radial sector is $(1-\omega)\Lambda$ with $\Lambda$ an eigenvalue of (2.6), with the same algebraic multiplicity. The conditions $\mathrm{Re}\,\lambda>0$ and $|\mathrm{Im}\,\lambda|\le8(1-\omega)$ become $\mathrm{Re}\,\Lambda>0$ and $|\mathrm{Im}\,\Lambda|\le8$. For $\omega\in(\omega_c,1)$ we have $0<\varepsilon<\varepsilon_c$, and Proposition \ref{prop.count} gives exactly one eigenvalue, real and algebraically simple. For $\omega\in[0.8,\omega_c]$ we have $\varepsilon_c\le\varepsilon\le\frac19$, and there is none. $\square$

# Certified values and checks {#sec.values}

The enclosures that enter the theorems, and some values that describe the run, are these. Every printed bound is rounded outward, lower bounds down and upper bounds up. The program converts them from their exact binary values with directed rounding, and the intervals in this paper contain the intervals in the transcripts.

| Quantity | Value |
|:--|:--|
| $\varepsilon_c$ | $[0.033039,\,0.033137]$ |
| $\omega_c$ | $[0.93585,\,0.93604]$ |
| Largest upper bound of $\sup(V^2+\varepsilon U^2)$ over the cells | 18.979 (first cell) |
| Contour pieces for $F$ before subdivision, all $68$ contours | 3048 |
| Processor time, both compilations together | 88 minutes |

: The certified enclosures and the size of the computation.

The following checks are not part of the proof. They guard against errors in the program and in its compilation.

The program is compiled twice, without optimization and with the option `-O2`, and the two sets of transcripts are equal byte for byte. The machine code of both is searched for fused multiply-add, hardware square root, extended precision instructions and links to a mathematical library, and none are found.

Faults are planted on purpose. Twelve single changes are made in turn, among them a wrong coefficient in the profile recurrence, a shifted centre of the ball in the Krawczyk test, an energy bound that is too large, a square root on the wrong branch, and a wrong rounding mode. Each is paired with a control, the same command without the fault, which has to pass. The shifted centre and the energy bound are tried on each of the $34$ cells. Eleven of the changes are stopped by the test meant for them. The twelfth, a wrong sign in the linearized system that leaves the program consistent with itself, is found by the comparison described next, and so is an enclosure altered by hand in the transcript.

A separate program, written in Python with the library mpmath and $50$ digits, computes $A$, $B$, $N$, $H$ and values of $F$ at four spectral points, for five values of $\varepsilon$. It uses its own integration and shares no code with the certificate. All 60 values lie in the enclosures of the certificate. This comparison is numerical.

A second numerical test, `boundary_scan.py`, looks for counterexamples at the edges of the hypotheses. It takes each theorem, proposition and lemma at points on or next to the limits of its assumptions: $\varepsilon=0$ and $\varepsilon$ near $0$, both sides of $\varepsilon_c$, $\varepsilon=\frac{2472}{65536}$, $\varepsilon=\frac19$, the ends of the cells, the lines $\mathrm{Re}\,E=8$ and $\mathrm{Im}\,E=T$, the largest $|B|$ and $|\varepsilon|$ allowed in Lemma \ref{lem.tail}, and equality in (3.4). It evaluates $2654$ cases and finds no counterexample. The table of cases is in `results/boundary_scan.txt`.

A further interval run at $\varepsilon=0$ shows that $\mathrm{Re}\,F(5i)>0$ and $\mathrm{Re}\,F(6i)<0$, so $F_\infty=F/\alpha$ has opposite signs there (since $F_\infty$ is real on the imaginary axis and $\mathrm{Re}\,\alpha>0$), in agreement with Lemma \ref{lem.start}.

# Concluding remarks {#sec.concluding}

Theorems \ref{thm.branch}, \ref{thm.turn} and \ref{thm.main} show, for this family and for $0.8\le\omega<1$, that the only minimum of the charge is the place where the number of growing radial modes in the strip $|\mathrm{Im}\,\lambda|\le8(1-\omega)$ changes, from one for $\omega>\omega_c$ to none for $\omega\le\omega_c$. This is the relation of the Vakhitov-Kolokolov criterion, established here for a Dirac equation where the energy is not bounded from below and the variational form of the argument does not apply.

The proof rests on the reality of $F_\infty$ on the imaginary $E$ axis and on the count of its zeros, so that the one free zero can change from $\Lambda^2>0$ to $\Lambda^2<0$ only through the origin, and it does so only where $Q'$ vanishes. Statements about other angular momenta, about larger $|\mathrm{Im}\,\lambda|$, and about nonlinear stability are not contained in these theorems.

# Code and data {#sec.code}

The directory `code` contains the certificate `soler_cert.c` with its headers `tm.h`, `prop.h` and `cells.h`, the independent check `mpcheck.py`, the scan `boundary_scan.py` of the hypotheses, the script `print_audit.py` that checks the rounding of the printed bounds, and the script `check_counts.py` that reads the transcripts and assembles the counts of the table in Section \ref{sec.cert}. The figures are drawn by `make_figures.py`, which uses ordinary floating-point arithmetic and takes no part in the proof. The command `sh code/run_all.sh` compiles and runs everything, including the planted faults, and compares the output with the transcripts in `results`. The SHA-256 values of the transcripts are in `results/SHA256SUMS`. The code and data are archived at https://github.com/mik-tf/soler-dirac-soliton-stability-paper (DOI: 10.5281/zenodo.25643727).

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Mario Soler, whose introduction of the scalar self-interaction for the Dirac field in *Classical, Stable, Nonlinear Spinor Field with Positive Rest Energy*, Phys. Rev. D **1** [Sol70], is the starting point of the branch and the stability count proved here.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic) and Gemini (Google) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.references .unnumbered}

**[ARSV23]** D. Aldunate, J. Ricaud, E. Stockmeyer and H. Van Den Bosch, *Results on the Spectral Stability of Standing Wave Solutions of the Soler Model in 1-D*, Commun. Math. Phys. **401** (2023), 227-273, doi:10.1007/s00220-023-04646-4.

**[AS83]** A. Alvarez and M. Soler, *Energetic Stability Criterion for a Nonlinear Spinorial Model*, Phys. Rev. Lett. **50** (1983), 1230-1233, doi:10.1103/PhysRevLett.50.1230.

**[BC16]** N. Boussaïd and A. Comech, *On spectral stability of the nonlinear Dirac equation*, J. Funct. Anal. **271** (2016), 1462-1524, doi:10.1016/j.jfa.2016.04.013.

**[BC17]** N. Boussaïd and A. Comech, *Nonrelativistic Asymptotics of Solitary Waves in the Dirac Equation with Soler-Type Nonlinearity*, SIAM J. Math. Anal. **49** (2017), 2527-2572, doi:10.1137/16M1081385.

**[BC19a]** N. Boussaïd and A. Comech, *Spectral stability of small amplitude solitary waves of the Dirac equation with the Soler-type nonlinearity*, J. Funct. Anal. **277** (2019), 108289, doi:10.1016/j.jfa.2019.108289.

**[BC19b]** N. Boussaïd and A. Comech, *Nonlinear Dirac Equation*, Mathematical Surveys and Monographs **244**, American Mathematical Society (2019), doi:10.1090/surv/244.

**[BCK24]** N. Boussaïd, A. Comech and N. Kulkarni, *On spectral stability of one- and bi-frequency solitary waves in Soler model in (3+1)D*, preprint (2024), arXiv:2412.21170.

**[BCS15]** G. Berkolaiko, A. Comech and A. Sukhtayev, *Vakhitov-Kolokolov and energy vanishing conditions for linear instability of solitary waves in models of classical self-interacting spinor fields*, Nonlinearity **28** (2015), 577-592, doi:10.1088/0951-7715/28/3/577.

**[BHL23]** J. B. van den Berg, O. Hénot and J. P. Lessard, *Constructive proofs for localised radial solutions of semilinear elliptic systems on $\mathbb R^d$*, Nonlinearity **36** (2023), 6476-6512, doi:10.1088/1361-6544/ad0278.

**[CBCLKS18]** J. Cuevas-Maraver, N. Boussaïd, A. Comech, R. Lan, P. G. Kevrekidis and A. Saxena, *Solitary Waves in the Nonlinear Dirac Equation*, in Understanding Complex Systems, Springer (2018), 89-143, doi:10.1007/978-3-319-66766-9_4.

**[CGG14]** M. Guan, A. Comech and S. Gustafson, *On linear instability of solitary waves for the nonlinear Dirac equation*, Ann. Inst. H. Poincaré Anal. Non Linéaire **31** (2014), 639-654, doi:10.1016/j.anihpc.2013.06.001.

**[CV86]** T. Cazenave and L. Vázquez, *Existence of localized solutions for a classical nonlinear Dirac field*, Commun. Math. Phys. **105** (1986), 35-47, doi:10.1007/BF01212340.

**[ES95]** M. J. Esteban and E. Séré, *Stationary states of the nonlinear Dirac equation: A variational approach*, Commun. Math. Phys. **171** (1995), 323-350, doi:10.1007/BF02099273.

**[Gua08]** M. Guan, *Solitary Wave Solutions for the Nonlinear Dirac Equations*, preprint (2008), arXiv:0812.2273.

**[Mer88]** F. Merle, *Existence of stationary states for nonlinear Dirac equations*, J. Differ. Equ. **74** (1988), 50-68, doi:10.1016/0022-0396(88)90018-6.

**[Sol70]** M. Soler, *Classical, Stable, Nonlinear Spinor Field with Positive Rest Energy*, Phys. Rev. D **1** (1970), 2766-2769, doi:10.1103/PhysRevD.1.2766.

**[SV86]** W. A. Strauss and L. Vázquez, *Stability under dilations of nonlinear spinor fields*, Phys. Rev. D **34** (1986), 641-643, doi:10.1103/PhysRevD.34.641.

**[VK73]** N. G. Vakhitov and A. A. Kolokolov, *Stationary solutions of the wave equation in a medium with nonlinearity saturation*, Radiophys. Quantum Electron. **16** (1973), 783-789, doi:10.1007/BF01031343.
