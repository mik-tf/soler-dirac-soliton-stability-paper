---
title: "Certified Branch, Turning Point, and Spectral Stability of 3D Nonlinear Dirac Solitons (Soler Model): An Introduction"
author: "Michaël Perreault"
description: "A plain-language companion introduction to Certified Branch, Turning Point, and Spectral Stability of 3D Nonlinear Dirac Solitons (Soler Model)."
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
header_title: "Certified branch and radial stability of 3D Soler solitons: an introduction"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** The Soler model is a Dirac equation in which the field acts on itself. It has localized waves that keep their shape while their phase turns at a fixed frequency $\omega$. The companion paper proves, with the help of a computer that keeps track of every rounding error, that these waves form one smooth family for frequencies between $0.8$ and $1$ in units of the mass, that the charge of the family has a single minimum at a frequency $\omega_c$ near $0.936$, and that the number of growing radial disturbances changes from one to none exactly there. The result covers radial disturbances whose oscillation rate is at most $8(1-\omega)$. It does not cover other disturbances, and it is not a proof of full stability. This text explains the statement and the idea of the proof without the details.

**Keywords.** Nonlinear Dirac equation, Soler model, solitary waves, stability, computer-assisted proof.

*Version 1.0.1, 2026-12-26. DOI: [10.5281/zenodo.25643727](https://doi.org/10.5281/zenodo.25643727). This text is licensed under CC BY 4.0.*

# A wave that holds itself together {#sec.wave}

The Dirac equation describes a particle such as the electron. Its solutions spread out in time: a small packet of the wave becomes wider and weaker. In 1970 Mario Soler studied a version of the equation in which the mass of the particle is lowered where the field is strong [Sol70]. The field then digs its own well and can stay in it.

The simplest such waves have the form of a fixed profile multiplied by a turning phase, $e^{-i\omega t}$. The number $\omega$ is the frequency. We measure it in units of the mass, so that the interesting frequencies lie between $0$ and $1$. Near $\omega=1$ the wave is wide and weak. As $\omega$ decreases it becomes narrower and stronger.

The profile is made of two functions of the distance $r$ from the centre. The larger one, $v$, starts at a positive value and decreases. The smaller one, $u$, starts at zero, rises, and falls again. That such profiles exist has been known since the 1980s [CV86].

# The question of stability {#sec.question}

A wave of this kind can be of physical interest only if small disturbances do not destroy it. To test this one adds a small disturbance and keeps only the terms of first order. The disturbance then grows or oscillates like $e^{\lambda t}$, and the possible numbers $\lambda$ are the eigenvalues of a linear problem. An eigenvalue with positive real part means that some disturbance grows exponentially.

For many wave equations there is a simple rule, found by Vakhitov and Kolokolov in 1973 [VK73]. One computes the charge $Q(\omega)$, the total amount of field in the wave. The slope of $Q$ tells whether there is a growing disturbance, and the change happens where the slope is zero. The usual proof of this rule uses the fact that the energy has a lower bound apart from a few directions. The Dirac equation has states of negative energy without limit, so this proof is not available for it. Numerical work on the Soler model in three dimensions placed the minimum of the charge near $\omega=0.936$.

# What is proved {#sec.proved}

The paper proves three statements for the frequencies $0.8\le\omega<1$.

**One smooth family.** For every such frequency there is a wave with both functions $v$ and $u$ positive and rapidly decreasing far away. The waves depend smoothly on $\omega$, and the family has no folds or gaps.

**One minimum of the charge.** The charge decreases up to a frequency $\omega_c$ and increases after it. The proof gives
$$ 0.93585\le\omega_c\le 0.93604. $$

The curve below shows this decrease to the single minimum at $\omega_c$ and the steep rise toward $\omega=1$.

![The charge of the family. It has one minimum, at the frequency $\omega_c$. The curve is drawn from ordinary numerical values.](fig-charge.png)

<!-- audio-description: A curve of the charge against the frequency from 0.8 to 1. The curve falls from the left, reaches its lowest point near 0.936, and rises steeply toward 1. The lowest point is marked omega c. -->

**The change of stability.** Consider disturbances that have the same angular form as the wave itself, called radial disturbances, and whose oscillation rate $|\mathrm{Im}\,\lambda|$ is at most $8(1-\omega)$. If $\omega$ lies between $\omega_c$ and $1$, there is exactly one growing disturbance, and it grows without oscillating. If $\omega$ lies between $0.8$ and $\omega_c$, there is none.

![The growth rate of the one growing radial disturbance, divided by $1-\omega$. It falls to zero as the frequency decreases to $\omega_c$. The curve is drawn from ordinary numerical values.](fig-growth.png)

<!-- audio-description: A curve of the scaled growth rate against the frequency. It is about 5.5 at frequency 1 and decreases to zero at omega c, near 0.936. To the left of omega c there is no curve. -->

Both limits in the last statement matter. Disturbances that are not radial are not examined, and neither are radial ones that oscillate faster than the stated rate. The absence of growing disturbances of the examined kind is therefore not a proof that the wave is stable.

# How a computer can prove something {#sec.computer}

A computer normally works with rounded numbers, and a rounded result proves nothing by itself. The program of the paper never stores a number as if it were exact. It stores a range that is certain to contain the true value, and it rounds the ends of the range outward at every step. If the final range for a quantity contains only positive numbers, then the quantity is positive.

The frequencies form a continuous interval, so they cannot be tried one after the other. The interval is therefore cut into $34$ cells, and on each cell the program works with polynomials in the frequency variable and a bound on the error. One computation then holds for all frequencies of a cell at once.

To find the profile, the program starts at the centre with an unknown value $A$ and far away with an unknown strength $B$ of the decaying tail. It integrates both sides to a meeting point. A fixed-point argument shows that there is exactly one pair $(A,B)$ in a small region for which the two sides fit. The part of the wave beyond the last computed distance is handled by an estimate proved by hand.

# Counting the growing disturbances {#sec.count}

The numbers $\lambda$ are the zeros of a function $F$, called the Evans function. It is built like the profile, from a solution that is regular at the centre and one that decays far away: $F$ vanishes when they can be joined.

The zeros of such a function inside a region can be counted without finding them. One follows the value of $F$ while its argument moves once around the edge of the region. The number of turns of this value around zero is the number of zeros inside. A number of turns is a whole number, so a range for $F$ that is narrow enough gives it exactly. An estimate by hand shows that there is nothing to look for beyond a certain height.

The last step is to see how the zeros move with the frequency. A symmetry of the equation always places a double zero at the origin. The counts show that at most one further pair of zeros, $\lambda$ and $-\lambda$, is free to move, and that it can lie only on the real axis or on the imaginary axis. To change from growing to not growing it must pass through the origin. The paper proves that this can happen only where the slope of the charge is zero, that is, at $\omega_c$. This is the rule of Vakhitov and Kolokolov for this family and for the examined disturbances.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Mario Soler, whose introduction of the scalar self-interaction for the Dirac field in *Classical, Stable, Nonlinear Spinor Field with Positive Rest Energy*, Phys. Rev. D **1**, led us to the branch and the stability count on which the paper is built.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic) and Gemini (Google) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The full statements, proofs, enclosures and the commands that repeat the computation are in the research paper *Certified Branch, Turning Point, and Spectral Stability of 3D Nonlinear Dirac Solitons (Soler Model)*.

# References {#sec.references .unnumbered}

**[CV86]** T. Cazenave and L. Vázquez, *Existence of localized solutions for a classical nonlinear Dirac field*, Commun. Math. Phys. **105** (1986), 35-47, doi:10.1007/BF01212340.

**[Sol70]** M. Soler, *Classical, Stable, Nonlinear Spinor Field with Positive Rest Energy*, Phys. Rev. D **1** (1970), 2766-2769, doi:10.1103/PhysRevD.1.2766.

**[VK73]** N. G. Vakhitov and A. A. Kolokolov, *Stationary solutions of the wave equation in a medium with nonlinearity saturation*, Radiophys. Quantum Electron. **16** (1973), 783-789, doi:10.1007/BF01031343.
