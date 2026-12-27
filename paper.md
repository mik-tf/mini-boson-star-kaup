---
title: "Radial stability of four-dimensional mini-boson stars across the Kaup mass"
author: "Michaël Perreault"
description: "A computer-assisted proof that the ground-state branch of four-dimensional mini-boson stars is radially linearly stable on the entire sub-Kaup interval up to the unique simple Kaup turning point and has exactly one exponentially growing radial mode above it up to central amplitude 0.400."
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
header_title: "Radial stability of four-dimensional mini-boson stars"
header-includes:
  - |
    ```{=latex}
    \usepackage{float}\floatplacement{figure}{H}
    \usepackage{needspace}
    \numberwithin{theorem}{section}\numberwithin{lemma}{section}
    \makeatletter\AtBeginDocument{\let\c@corollary\c@theorem\let\thecorollary\thetheorem}\makeatother
    ```
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** We prove rigorously that the ground-state family of four-dimensional spherically symmetric mini-boson stars undergoes a simple stability transition across the Kaup mass maximum. Parameterizing the equilibrium branch by the central scalar amplitude $\sigma_0 \in (0, 0.400]$ in natural units $G = c = \hbar = \mu = 1$ with $\sigma = \sqrt{8\pi}\,|\Phi|$, we transform the linearized spherically symmetric ($\ell = 0$) Einstein-Klein-Gordon pulsation equations into a self-adjoint $2 \times 2$ Sturm-Liouville system via an explicit invertible Liouville map. Using an exact conformal symplectic desingularization down to the Newtonian limit $\sigma_0 \to 0^+$, first-exit exterior shooting with certified overlapping-bracket branch continuation, deterministic directed-rounding C99 interval arithmetic, and an 85-identity first-principles zero-residual symbolic computer-algebra verification, we establish three theorems for one uniquely identified real-analytic funnel-resident ground-state branch across $(0, 0.400]$ with no gap: (1) on the entire sub-Kaup branch $\sigma_0 \in (0, \sigma_c)$, the linearized radial operator has Morse index $N_{<0}(\sigma_0) = 0$; (2) on the turning-point window $[\sigma_L, \sigma_R] = [0.271038, 0.271078]$, the ADM mass has a unique simple maximum at $\sigma_c \in (\sigma_L, \sigma_R)$ with $M''(\sigma_0) \in [-7.0180, -0.8113] < 0$ and $M_{\max} \in [0.633000847, 0.633000875]$, a unique simple eigenvalue $\Omega_0^2(\sigma_0)$ lies in the isolated spectral gap $(-1/500, +1/500)$ while $\Omega_1^2(\sigma_0) > +1/500$, and $\Omega_0^2(\sigma_0)$ crosses zero exclusively and transversely at $\sigma_c$ with negative slope; (3) on the super-Kaup branch $\sigma_0 \in (\sigma_c, 0.400]$, the operator has exact Morse index $N_{<0}(\sigma_0) = 1$.

**Keywords.** mini-boson stars, Kaup mass, Einstein-Klein-Gordon equations, radial linear stability, Sturm-Liouville Morse index, computer-assisted proof, interval arithmetic.

*Version 1.1, 2026-12-26. DOI: [10.5281/zenodo.25620866](https://doi.org/10.5281/zenodo.25620866). CC BY 4.0.*

# Introduction {#sec.intro}

A self-gravitating massive complex scalar field minimally coupled to four-dimensional Einstein gravity admits static, spherically symmetric, horizonless equilibrium solutions known as mini-boson stars. Kaup [Kau68] discovered this equilibrium family numerically and identified a maximum ADM mass $M_{\max} \approx 0.633\,M_{\mathrm{Pl}}^2/\mu$ at a critical central field amplitude, now called the Kaup mass. Ground-state configurations have a strictly positive, nodeless radial scalar profile decaying exponentially at spatial infinity and are parameterized smoothly by their central amplitude $\sigma_0 > 0$.

Whether mini-boson stars remain stable against spherically symmetric ($\ell = 0$) perturbations below the Kaup mass and become dynamically unstable above it is a classical question in mathematical general relativity. Gleiser [Gle88] and Gleiser and Watkins [GW89] derived the coupled radial pulsation equations and observed numerically that the squared fundamental frequency passes through zero near $M_{\max}$. Lee and Pang [LP89] proposed a heuristic variational turning-point criterion linking stability change to $dM/d\sigma_0 = 0$, while Seidel and Suen [SS90] confirmed stability below $M_{\max}$ and collapse or migration above it via nonlinear numerical evolutions. On the rigorous analytical side, Bizoń and Wasserman [BW00] proved existence of infinitely many radial bound states by shooting, without certifying uniqueness, smoothness, the Kaup turning point, or radial stability. More recently, Kain [Kai21] derived a compact two-field radial pulsation system and computed mode spectra numerically; Chávez Nambo, Roque, and Sarbach [CRS23; CDRS24] analyzed linear radial stability in the nonrelativistic Schrödinger-Poisson limit; Franzin [Fra24] proved radial instability in spacetime dimensions $D > 4$; and Santos, Benone, and Herdeiro [SBH24] demonstrated numerically that mass extrema do not universally force a stability change in general bosonic star models without direct spectral verification.

Search records across arXiv, OpenAlex, Crossref, Zenodo, GitHub, and a static Lean Zulip archive up to 25 October 2026, conducted on 24 December 2026, found no prior proof certifying either the uniqueness and simplicity of the four-dimensional Kaup turning point or the exact radial Morse-index transition of the relativistic Einstein-Klein-Gordon operator across the ground-state branch.

In this paper we close the entire ground-state branch $\sigma_0 \in (0, 0.400]$ with zero gap. Throughout, we work in natural units $G = c = \hbar = \mu = 1$ with rescaled scalar amplitude $\sigma(r) = \sqrt{8\pi}\,|\Phi(t, r)|$ and spherically symmetric metric
$$ds^2 = -e^{\nu(r)}\,dt^2 + e^{\lambda(r)}\,dr^2 + r^2\,d\Omega^2.$$
For radial perturbations with harmonic time dependence $e^{i\Omega t}$, an explicit invertible Liouville transformation reduces the linearized Einstein-Klein-Gordon system to a self-adjoint $2 \times 2$ Sturm-Liouville eigenvalue problem
$$\mathcal{L}(\sigma_0) v = \Omega^2 W(r) v, \qquad W(r) = H(r)^2 I_2 \succ 0,$$
on $L^2((0, \infty), W\,dr; \mathbb{R}^2)$, where $H = e^{(\lambda-\nu)/2}$. Writing $N_{<\Lambda}(\sigma_0)$ for the number of eigenvalues $\Omega^2 < \Lambda$ of $\mathcal{L}(\sigma_0)$ counted with multiplicity, $N_{<0}(\sigma_0)$ is the exact number of exponentially growing linear radial modes. We prove three global theorems.

```{=latex}
\begin{theorem}[Global sub-Kaup radial linear stability]\label{thm.sub}
For every real central amplitude $\sigma_0 \in (0, \sigma_c)$, where $\sigma_c \in (0.271038, 0.271078)$ is the unique Kaup turning point of Theorem~\ref{thm.kaup}, there exists a unique funnel-resident positive exponentially decaying ground-state mini-boson star in the certified frequency bracket and exterior funnel, forming a single real-analytic ($C^2$) branch uniquely continued across all overlapping brackets and funnels on $(0, 0.400]$, and its linearized radial ($\ell = 0$) pulsation operator $\mathcal{L}(\sigma_0)$ has exact Morse index
$$N_{<0}(\sigma_0) = 0.$$
In particular, the entire sub-Kaup ground-state branch $(0, \sigma_c)$ down to the Newtonian limit $\sigma_0 \to 0^+$ admits no exponentially growing radial mode.
\end{theorem}
```

<!-- statement
id: thm-sub
label: PROVED
certificate: [results/results_branch_cert.txt, results/results_cert.txt]
-->

To bridge the sub-Kaup and super-Kaup regimes without leaving any excluded neighborhood around the critical point, we isolate the turning point on the explicit rational interval $[\sigma_L, \sigma_R] = [0.271038, 0.271078]$.

```{=latex}
\begin{theorem}[Unique simple Kaup turning point and transverse crossing]\label{thm.kaup}
On the Kaup window $[\sigma_L, \sigma_R] = [0.271038, 0.271078]$, the uniquely identified funnel-resident ground-state branch is $C^2$ (real-analytic) and satisfies
\begin{gather*}
M'(\sigma_L) \in [+3.299166 \times 10^{-5},\; +1.394004 \times 10^{-4}] > 0,\\
M'(\sigma_R) \in [-1.240028 \times 10^{-4},\; -1.844520 \times 10^{-5}] < 0,\\
M''(\sigma_0) \in [-7.0180,\; -0.8113] < 0,\\
\omega_0'(\sigma_0) \in [-0.4045,\; -0.4036] < 0 \qquad \forall \sigma_0 \in [\sigma_L, \sigma_R],
\end{gather*}
where $\omega_0(\sigma_0) \in (0, 1)$ is the physical asymptotic oscillation frequency. Consequently:
\begin{enumerate}[label=(\arabic*)]
\item There is a unique turning point $\sigma_c \in (\sigma_L, \sigma_R)$ with $M'(\sigma_c) = 0$, it is simple ($M''(\sigma_c) < 0$), and the Kaup mass satisfies
$$M_{\max} = M(\sigma_c) \in [0.633000847,\; 0.633000875].$$
\item Across the entire window $[\sigma_L, \sigma_R]$, the shifted Morse-index counts at the exact rational thresholds $\Lambda = \pm 1/500$ satisfy
$$N_{<-1/500}(\sigma_0) = 0 \qquad \text{and} \qquad N_{<+1/500}(\sigma_0) = 1,$$
with strict Riccati gluing and tail positivity excluding both endpoints $\pm 1/500$ from $\mathrm{spec}(\mathcal{L}(\sigma_0))$. Hence $\mathcal{L}(\sigma_0)$ has a unique simple eigenvalue $\Omega_0^2(\sigma_0) \in (-1/500, +1/500)$, isolated from the rest of the spectrum by $\Omega_1^2(\sigma_0) > +1/500 > 0$.
\item For every $\sigma_0 \in [\sigma_L, \sigma_R]$, one has $0 \in \mathrm{spec}(\mathcal{L}(\sigma_0))$ if and only if $M'(\sigma_0) = 0$ (hence $\sigma_0 = \sigma_c$), and at $\sigma_c$ the eigenvalue $\Omega_0^2(\sigma_0)$ crosses zero transversely with negative slope
$$\frac{d\Omega_0^2}{d\sigma_0}(\sigma_c) \int_0^\infty H(r)^2 \|v_0(r)\|^2 \, dr = -\frac{M''(\sigma_c)\,\omega_0'(\sigma_c)}{H_\infty\,\omega_0(\sigma_c)} < 0,$$
where $v_0 \not\equiv 0$ is the static-tangent zero mode at $\sigma_c$ and $H_\infty = \lim_{r \to \infty} H(r) > 0$. In particular, $\Omega_0^2(\sigma_0) > 0$ on $[\sigma_L, \sigma_c)$, $\Omega_0^2(\sigma_c) = 0$, and $\Omega_0^2(\sigma_0) < 0$ on $(\sigma_c, \sigma_R]$.
\end{enumerate}
\end{theorem}
```

<!-- statement
id: thm-kaup
label: PROVED
certificate: results/results_cert.txt
-->

Above the Kaup turning point, the single destabilized radial mode persists across the certified super-Kaup segment.

```{=latex}
\begin{theorem}[Global super-Kaup radial linear instability]\label{thm.sup}
For every real central amplitude $\sigma_0 \in (\sigma_c, 0.400]$, the ground-state mini-boson star along the same uniquely continued funnel-resident branch has exact Morse index
$$N_{<0}(\sigma_0) = 1,$$
corresponding to precisely one simple exponentially growing linear radial instability mode.
\end{theorem}
```

<!-- statement
id: thm-sup
label: PROVED
certificate: [results/results_branch_cert.txt, results/results_cert.txt]
-->

In the scalar field convention $\sigma = \sqrt{8\pi}\,|\Phi|$ used here, dividing by $\sqrt{2}$ converts to the $\sqrt{4\pi}\,|\Phi|$ convention of Table 2 in Santos, Benone, and Herdeiro [SBH24]. Our certified turning-point interval $\sigma_c \in [0.271038, 0.271078]$ gives $\sigma_c/\sqrt{2} \in [0.191652, 0.191682]$, matching their three-digit Table 2 critical value $0.192$, while the certified physical frequency $\omega_0(\sigma_c) \in [0.85303998, 0.85305718]$ and ADM mass $M_{\max} \in [0.633000847, 0.633000875]$ match their reported $0.853$ and $0.633$. Figure 1 illustrates the global mass curve $M(\sigma_0)$ on $(0, 0.400]$ alongside the certified turning-point window.

![Ground-state mini-boson star ADM mass $M(\sigma_0)$ on $(0, 0.400\rbrack$ and zoom onto the certified Kaup turning-point window $\lbrack \sigma_L, \sigma_R \rbrack = \lbrack 0.271038, 0.271078 \rbrack$. In panel (a), the continuous gray curve is a floating-point shooting illustration, the outer blue circles ($N_{<0}=0$) and red squares ($N_{<0}=1$) mark the well-separated certified point checks, and the inset resolves the three near-peak checks at $0.270$, $0.271$, and $0.272$. Panel (b) shows the certified window, an illustrative concave profile ($M'' < 0$) matching the certified endpoint slopes, and the 7-digit enclosure of $M_{\max}$.](figures/fig1_kaup_mass.pdf)

<!-- audio-description
Two-panel figure. Panel (a) plots ADM mass M against central scalar amplitude sigma_0 from 0 to 0.400: a smooth curve rises from zero to the Kaup peak around 0.271 and decreases toward 0.61 at 0.400, with outer blue circular markers at 0.200 and 0.250 and outer red square markers at 0.300 and 0.350, plus an inset zoom on [0.2695, 0.2725] separating the three near-peak checks at 0.270, 0.271, and 0.272 across the amber Kaup window. Panel (b) zooms onto the Kaup window [0.271038, 0.271078], showing an illustrative downward-opening parabolic curve inside the certified concavity bounds rising on the left (M' > 0) and falling on the right (M' < 0), bounded inside a horizontal green strip at M_max in [0.633000847, 0.633000875], with a dotted vertical line and offset label marking sigma_c.
-->

The remainder of the paper establishes the mathematical and computational architecture behind Theorems 1.1, 1.2, and 1.3. Section 2 states the rational Einstein-Klein-Gordon system and proves the exterior shooting dichotomy. Section 3 derives the self-adjoint pulsation operator, the 5-component Plücker compound formulation, and the Riccati tail obstruction. Section 4 introduces the conformal symplectic desingularization down to $\varepsilon = 0$, and Section 5 proves the zero-mode characterization and transverse crossing across the Kaup window. Section 6 presents the quantitative verification results and proofs of Theorems 1.1 to 1.3.

# Rational Background Equations and Exterior Shooting Dichotomy {#sec.bg}

## Purely Rational System and Gauge Conventions {#sec.bg.ode}

To avoid all transcendental evaluations in the differential equations and Taylor recurrences, we introduce the rational metric and scalar variables
$$A = e^{\lambda}, \qquad C = e^{-\nu}, \qquad H = e^{(\lambda-\nu)/2} = \sqrt{AC}, \qquad \phi = \sigma, \qquad \psi = \sigma'. \tag{2.1}$$
We fix the **origin gauge** $\nu(0) = 0$ so that $A(0) = C(0) = H(0) = 1$, $\phi(0) = \sigma_0 > 0$, and $\psi(0) = 0$. Throughout the paper, we distinguish strictly between two frequencies: $\tilde{\omega} > 1$ denotes the **origin-gauge coordinate frequency** appearing in the initial-value differential equations, whereas
$$\omega_0 = \tilde{\omega}\,e^{-\nu(\infty)/2} = \tilde{\omega}\sqrt{C_\infty} \in (0, 1), \qquad C_\infty = \lim_{r \to \infty} C(r), \tag{2.2}$$
denotes the **physical frequency** measured by an asymptotic observer, where $A(r) \to 1$ and $C(r)/A(r) \to C_\infty$ monotonically from above.

In the variables (2.1), the static four-dimensional spherical Einstein-Klein-Gordon equations take the purely rational form
$$\begin{aligned}
A' &= -\frac{A(A-1)}{r} + r A\left(A(\tilde{\omega}^2 C + 1)\phi^2 + \psi^2\right), \\
C' &= -\frac{C(A-1)}{r} - r C\left(A(\tilde{\omega}^2 C - 1)\phi^2 + \psi^2\right), \\
H' &= -\left(\frac{A-1}{r} - r A \phi^2\right) H, \\
\phi' &= \psi, \\
\psi' &= -\left(\frac{2}{r} + \frac{A-1}{r} - r A \phi^2\right)\psi - A(\tilde{\omega}^2 C - 1)\phi.
\end{aligned} \tag{2.3}$$
Differentiating along (2.3) yields $\frac{d}{dr}(H^2 - AC) = -2\left(\frac{A-1}{r} - rA\phi^2\right)(H^2 - AC)$, so the initial condition $H(0)^2 = A(0)C(0) = 1$ enforces $H^2 \equiv AC$ identically. The local Misner-Sharp mass $m(r) = \frac{r}{2}(1 - A(r)^{-1})$ satisfies
$$m'(r) = \frac{1}{2}r^2\left((\tilde{\omega}^2 C + 1)\phi^2 + A^{-1}\psi^2\right) > 0, \tag{2.4}$$
so $m(r)$ increases monotonically from below to the ADM mass $M = \lim_{r \to \infty} m(r)$.

## Exterior-Invariance Shooting Dichotomy {#sec.bg.shoot}

Fix a central amplitude $\sigma_0 > 0$ (or a compact interval $[\sigma_a, \sigma_b]$), an exterior matching radius $R^* > 0$, and a candidate frequency bracket $[\tilde{\omega}_{\mathrm{lo}}, \tilde{\omega}_{\mathrm{hi}}]$. In the reciprocal coordinate $u = 1/r \in [0, 1/R^*]$, define explicit quadratic barrier functions
$$\rho_{\mathrm{lo}}(u) = -\kappa_{\mathrm{lo}} + c_1 u + (c_2 - B_2) u^2 < \rho_{\mathrm{hi}}(u) = -\kappa_{\mathrm{hi}} + c_1 u + (c_2 + B_2) u^2 \le -k_{\mathrm{dec}} < 0, \tag{2.5}$$
and the exterior funnel tube
$$\mathcal{F} = \left\{(r, \phi, \psi) : r \ge R^*,\; \phi > 0,\; \rho_{\mathrm{lo}}(1/r) \le \frac{\psi}{\phi} \le \rho_{\mathrm{hi}}(1/r)\right\}. \tag{2.6}$$
On $\{\phi > 0\}$, the logarithmic derivative $\rho = \psi/\phi$ satisfies the Riccati equation
$$\rho' = -\rho^2 - p(r)\rho + q_{\mathrm{bg}}(r), \qquad p(r) = \frac{2}{r} + \frac{A-1}{r} - rA\phi^2, \qquad q_{\mathrm{bg}}(r) = -A(\tilde{\omega}^2 C - 1). \tag{2.7}$$
To certify global existence and exponential decay inside $[\tilde{\omega}_{\mathrm{lo}}, \tilde{\omega}_{\mathrm{hi}}]$ without circularity, we verify three conditions on $[0, 1/R^*]$ in interval arithmetic.

```{=latex}
\begin{lemma}[Exterior-invariance first-exit shooting dichotomy]\label{lem.shoot}
Fix $\sigma_0 > 0$ and $[\tilde{\omega}_{\mathrm{lo}}, \tilde{\omega}_{\mathrm{hi}}]$ such that for every $\tilde{\omega} \in [\tilde{\omega}_{\mathrm{lo}}, \tilde{\omega}_{\mathrm{hi}}]$ the regular origin solution of \textup{(2.3)} satisfies $\phi(r; \tilde{\omega}) > 0$ on $[0, R^*]$, $\phi(R^*) \le \phi_{\max}$, and $(m(R^*), C(R^*)/A(R^*)) \in M_{\mathrm{iv}} \times C_{\infty,\mathrm{iv}}$. Suppose that:
\begin{enumerate}[label=(\arabic*)]
\item The tail parameters satisfy $k_{\mathrm{dec}} R^* > 1$, $2 k_{\mathrm{dec}} R^* > 3$, and $2 M_{\min} / (R^*)^2 > R^* \phi_{\max}^2$, and the closed-form exponential tail integrals bound $\Delta m_{\mathrm{int}} \le \Delta m_{\mathrm{boot}}$ and $\Delta \nu_{\mathrm{int}} \le \delta_{\mathrm{tail}}$ across the bootstrap enclosures $M_{\mathrm{iv}}$, $C_{\infty,\mathrm{iv}}$, $\omega_{0,\mathrm{iv}}$, and $\kappa_{\mathrm{iv}} = (1 - \omega_{0,\mathrm{iv}}^2)^{1/2}$.
\item For all $u \in [0, 1/R^*]$ and all parameter values in these bootstrap enclosures, the Riccati barrier residuals satisfy
\begin{gather*}
\mathrm{lhs}(\rho_{\mathrm{hi}}) := -\rho_{\mathrm{hi}}^2 - p\,\rho_{\mathrm{hi}} + q_{\mathrm{bg}} - \rho_{\mathrm{hi}}' > 0,\\
\mathrm{lhs}(\rho_{\mathrm{lo}}) := -\rho_{\mathrm{lo}}^2 - p\,\rho_{\mathrm{lo}} + q_{\mathrm{bg}} - \rho_{\mathrm{lo}}' < 0,
\end{gather*}
where $\rho_b' = -u^2 \frac{d\rho_b}{du}$.
\item \textup{(First-exit endpoint classification.)} At $\tilde{\omega} = \tilde{\omega}_{\mathrm{lo}}$, either $\rho(R^*) > \rho_{\mathrm{hi}}(1/R^*)$ or the trajectory enters $\mathcal{F}$ at $R^*$ and makes a verified first exit above $\rho_{\mathrm{hi}}$ at some finite radius $r_1 > R^*$ while strictly satisfying $\phi(r) > 0$ and $\rho(r) > \rho_{\mathrm{lo}}(1/r)$ on all of $[R^*, r_1]$. Symmetrically, at $\tilde{\omega} = \tilde{\omega}_{\mathrm{hi}}$, either $\rho(R^*) < \rho_{\mathrm{lo}}(1/R^*)$ or the trajectory enters $\mathcal{F}$ at $R^*$ and makes a verified first exit below $\rho_{\mathrm{lo}}$ at some finite radius $r_2 > R^*$ while strictly satisfying $\phi(r) > 0$ and $\rho(r) < \rho_{\mathrm{hi}}(1/r)$ on all of $[R^*, r_2]$.
\end{enumerate}
Then on every finite resident prefix $[R^*, T]$ ($T \ge R^*$) along which a trajectory remains in $\mathcal{F}$, the bootstrap enclosures hold unconditionally at every $r \in [R^*, T]$. Consequently, the first-exit sets
\begin{gather*}
\mathcal{U}_+ = \left\{\tilde{\omega} \in [\tilde{\omega}_{\mathrm{lo}}, \tilde{\omega}_{\mathrm{hi}}] : \text{first exit from }\mathcal{F}\text{ on }[R^*, \infty)\text{ occurs above }\rho_{\mathrm{hi}}\right\},\\
\mathcal{U}_- = \left\{\tilde{\omega} \in [\tilde{\omega}_{\mathrm{lo}}, \tilde{\omega}_{\mathrm{hi}}] : \text{first exit from }\mathcal{F}\text{ on }[R^*, \infty)\text{ occurs below }\rho_{\mathrm{lo}}\right\}
\end{gather*}
(with $\rho(R^*) > \rho_{\mathrm{hi}}(1/R^*)$ counted in $\mathcal{U}_+$ and $\rho(R^*) < \rho_{\mathrm{lo}}(1/R^*)$ in $\mathcal{U}_-$) are open, disjoint, and nonempty, and the complement $[\tilde{\omega}_{\mathrm{lo}}, \tilde{\omega}_{\mathrm{hi}}] \setminus (\mathcal{U}_+ \cup \mathcal{U}_-)$ is nonempty. Every $\tilde{\omega}_*$ in this complement yields a global positive solution $\phi(r) > 0$ on $[0, \infty)$ remaining inside $\mathcal{F}$ for all $r \ge R^*$, with rigorous exponential decay
$$0 < \phi(r) \le \phi(R^*)\,e^{-k_{\mathrm{dec}}(r - R^*)} \le \phi_{\max}\,e^{-k_{\mathrm{dec}}(r - R^*)} \qquad \forall r \ge R^*.$$
\end{lemma}
```

<!-- statement
id: lem-shoot
label: PROVED
-->

```{=latex}
\begin{proof}
We first establish the bootstrap bounds on every finite resident prefix $[R^*, T]$ without assuming infinite residence. Suppose $\tilde{\omega} \in [\tilde{\omega}_{\mathrm{lo}}, \tilde{\omega}_{\mathrm{hi}}]$ and the trajectory remains in $\mathcal{F}$ for all $r \in [R^*, T]$ (so $\phi(r) > 0$ and $\rho_{\mathrm{lo}}(1/r) \le \rho(r) \le \rho_{\mathrm{hi}}(1/r) \le -k_{\mathrm{dec}} < 0$ on $[R^*, T]$). Integrating $\phi'/\phi = \rho \le -k_{\mathrm{dec}}$ from $R^*$ to any $r \in [R^*, T]$ gives $0 < \phi(r) \le \phi(R^*) e^{-k_{\mathrm{dec}}(r - R^*)} \le \phi_{\max} e^{-k_{\mathrm{dec}}(r - R^*)}$. Since $k_{\mathrm{dec}} R^* > 1$ and $2 k_{\mathrm{dec}} R^* > 3$, the functions $r \phi(r)^2$, $r^2 \phi(r)^2$, and $r^3 \phi(r)^2$ are strictly decreasing on $[R^*, T]$ (as $\frac{d}{dr}(r^3 \phi^2) = r^2 \phi^2(3 + 2 r \rho) \le r^2 \phi^2(3 - 2 k_{\mathrm{dec}} R^*) < 0$). Meanwhile $m'(r) > 0$ gives $m(r) \ge m(R^*) \ge M_{\min}$, and factoring $A(r) \ge 1$ out of $\nu'(r) = (A - 1)/r + r\bigl(A(\tilde{\omega}^2 C - 1)\phi^2 + \psi^2\bigr) = A\bigl(2 m/r^2 + r((\tilde{\omega}^2 C - 1)\phi^2 + A^{-1}\psi^2)\bigr)$ and dropping the nonnegative terms yields $\nu'(r) \ge A(r)(2 m(r)/r^2 - r \phi(r)^2) = (A(r)/r^2)(2 m(r) - r^3 \phi(r)^2) \ge (A(r)/r^2)(2 M_{\min} - (R^*)^3 \phi_{\max}^2) > 0$ by $2 M_{\min}/(R^*)^2 > R^* \phi_{\max}^2$ and monotone decrease of $r^3 \phi^2$. Integrating the positive integrands $m'(s)$ and $\nu'(s) + \lambda'(s)$ over the finite prefix $[R^*, r] \subset [R^*, T]$ yields
$$0 \le m(r) - m(R^*) \le \int_{R^*}^\infty \text{(upper envelope)} = \Delta m_{\mathrm{int}} \le \Delta m_{\mathrm{boot}},$$
and likewise $0 \le (\nu(r) + \lambda(r)) - (\nu(R^*) + \lambda(R^*)) \le \Delta \nu_{\mathrm{int}} \le \delta_{\mathrm{tail}}$ for every $r \in [R^*, T]$. Thus $m(r) \in M_{\mathrm{iv}}$, $C(r)/A(r) \in C_{\infty,\mathrm{iv}}$, and all coefficients $p(r)$, $q_{\mathrm{bg}}(r)$ stay strictly inside the bootstrap enclosures at every $r \in [R^*, T]$.

Consequently, at any first boundary contact $r_0 \ge R^*$ of a resident prefix $[R^*, r_0]$ with $\partial\mathcal{F}$, condition (2) applies unconditionally at $r_0$: if $\rho(r_0) = \rho_{\mathrm{hi}}(1/r_0)$ then $(\rho - \rho_{\mathrm{hi}})'(r_0) = \mathrm{lhs}(\rho_{\mathrm{hi}}) > 0$, forcing a strictly transverse upward first exit from $\mathcal{F}$; symmetrically, if $\rho(r_0) = \rho_{\mathrm{lo}}(1/r_0)$ then $(\rho - \rho_{\mathrm{lo}})'(r_0) = \mathrm{lhs}(\rho_{\mathrm{lo}}) < 0$, forcing a strictly transverse downward first exit. By continuous dependence on $\tilde{\omega}$ on compact intervals $[0, r_0 + \delta]$ and strict transversality at the first exit, both $\mathcal{U}_+$ and $\mathcal{U}_-$ are open in $[\tilde{\omega}_{\mathrm{lo}}, \tilde{\omega}_{\mathrm{hi}}]$. Because $\rho_{\mathrm{lo}}(u) < \rho_{\mathrm{hi}}(u)$ on $[0, 1/R^*]$, a trajectory cannot simultaneously make its first exit above $\rho_{\mathrm{hi}}$ and below $\rho_{\mathrm{lo}}$, so $\mathcal{U}_+ \cap \mathcal{U}_- = \emptyset$. Condition (3) verifies $\tilde{\omega}_{\mathrm{lo}} \in \mathcal{U}_+$ and $\tilde{\omega}_{\mathrm{hi}} \in \mathcal{U}_-$ strictly via classified first exits while ruling out any opposite earlier exit on every step $[r_k, r_{k+1}]$. Since $[\tilde{\omega}_{\mathrm{lo}}, \tilde{\omega}_{\mathrm{hi}}]$ is connected, $[\tilde{\omega}_{\mathrm{lo}}, \tilde{\omega}_{\mathrm{hi}}] \setminus (\mathcal{U}_+ \cup \mathcal{U}_-)$ is nonempty. Any $\tilde{\omega}_*$ in this complement has no finite first exit from $\mathcal{F}$, so it stays in $\mathcal{F}$ on $[R^*, T]$ for every $T \ge R^*$, giving $\phi(r) > 0$ globally on $[0, \infty)$, exponential decay $\phi(r) \le \phi(R^*) e^{-k_{\mathrm{dec}}(r - R^*)}$, and global validity of the bootstrap enclosures for $M$, $C_\infty$, $\omega_0$, and $\kappa$.
\end{proof}
```

Both C99 certifiers enforce this exact first-exit rule in interval arithmetic: they integrate through $[0, R^*]$ (or $[0, X^*]$) certifying $\phi > 0$ on every step, check the initial boundary at $R^*$ against both barriers, and then march step by step past $R^*$ with a certified step enclosure of $\rho$, immediately rejecting if the opposite barrier is ever approached before a classified first exit occurs on the intended side. The exact same finite-prefix dichotomy holds in the rescaled coordinate $x = \sqrt{\varepsilon}\,r$ developed in Section 4, with $\rho(x) = g(x)/f(x)$ and $u = 1/x \in [0, 1/X^*]$: for every $\varepsilon > 0$, substituting (4.1) and $m = \sqrt{\varepsilon}\,\hat{m}$ into (2.3) gives $\nu_x / (\varepsilon A) = 2\hat{m}/x^2 + x\bigl((\tilde{\omega}^2 C - 1) f^2 + \varepsilon g^2 / A\bigr) \ge (2\hat{m} - x^3 f^2)/x^2 > 0$ whenever $k_{\mathrm{dec}} X^* > 1$, $2 k_{\mathrm{dec}} X^* > 3$, and $2 \hat{M}_{\min} > (X^*)^3 f_{\max}^2$ (guaranteeing $C(x) = e^{-\nu(x)} \le C(X^*)$ unconditionally on every resident prefix for $\varepsilon > 0$, while $C \equiv 1$ identically at $\varepsilon = 0$).

# Self-Adjoint Pulsation Operator, Plücker Lift, and Riccati Obstruction {#sec.puls}

## Symbolic Derivation of the Pulsation System {#sec.puls.liouville}

We perturb the spherically symmetric ground state $(\lambda, \nu, \phi)$ by radial harmonic perturbations of frequency $\Omega$:
$$\lambda(t, r) = \lambda_0(r) + \epsilon\,\delta\lambda(r)\cos(\Omega t), \qquad \nu(t, r) = \nu_0(r) + \epsilon\,\delta\nu(r)\cos(\Omega t),$$
$$\Phi(t, r) = e^{-i\tilde{\omega} t}\frac{\phi(r)}{\sqrt{8\pi}}\left(1 + \epsilon\,\delta\phi_1(r)\cos(\Omega t) + i\,\epsilon\,\delta\phi_2(r)\sin(\Omega t)\right).$$
Following Kain [Kai21], we start directly from the four-dimensional spherically symmetric metric $g_{\mu\nu} = \mathrm{diag}(-e^\nu, e^\lambda, r^2, r^2 \sin^2\theta)$, compute the Christoffel symbols, Ricci tensor, Einstein tensor $G_{\mu\nu}$, complex scalar stress-energy tensor $T_{\mu\nu}$, and covariant Klein-Gordon operator $\Box\Phi - \Phi = 0$, and extract the $O(\epsilon^1)$ linearized field equations in `code/derive_puls_coeffs.py`. Using the momentum constraint $G_{tr} = 8\pi T_{tr}$ to express $\delta\lambda = 2 r \phi (\psi\,\delta\phi_1 - \phi\,\zeta)$ in terms of $(\delta\phi_1, \zeta)$ with $\zeta = -(\tilde{\omega}/\Omega)\,\delta\phi_2'$, eliminating the auxiliary metric perturbation
$$W = (\tilde{\omega}\,\delta\nu + 2\Omega\,\delta\phi_2)\phi = \tilde{\omega}\,\delta\nu\,\phi + 2\Omega f_2 \qquad (f_2 = \phi\,\delta\phi_2)$$
algebraically from $G^t{}_t = 8\pi T^t{}_t$, and verifying the Bianchi/Noether conservation identity $\mathrm{Im}(\Box\Phi - \Phi) = 0$ identically, we obtain the reduced second-order system from the real Klein-Gordon equation and $G^r{}_r - G^t{}_t$.

Under the invertible Liouville map
$$w_1(r) = r\,\phi(r)\,e^{(\nu(r) - \lambda(r))/4} = r\,\phi(r)\,H(r)^{-1/2}, \qquad v_1 = w_1\,\delta\phi_1, \qquad v_2 = -\frac{w_1}{q}\,\zeta, \qquad q = \tilde{\omega} H, \tag{3.1}$$
first-principles symbolic algebra verification (85 exact zero-residual checks) derives directly from the covariant 4D Einstein-Klein-Gordon tensors the exact symmetric second-order system
$$\begin{aligned}
v_1'' + 2 q v_2' - V_{11} v_1 - (V_{12} - q') v_2 &= -\Omega^2 H^2 v_1, \\
v_2'' - 2 q v_1' - (V_{12} + q') v_1 - V_{22} v_2 &= -\Omega^2 H^2 v_2,
\end{aligned} \tag{3.2}$$
with exact zero residual against the discrete potential coefficients ($V_{11}$, $V_{12}$, $V_{22}$) implemented in our interval certifiers, and simultaneously derives the exact $\Omega^2$-weight matrix $W_{\mathrm{op}}(r) = H(r)^2 I_2$. Introducing the canonical momentum $p = v' + Q v$ with skew-symmetric coupling
$$Q(r) = \begin{pmatrix} 0 & q(r) \\ -q(r) & 0 \end{pmatrix}, \qquad V(r) = \begin{pmatrix} V_{11}(r) & V_{12}(r) \\ V_{12}(r) & V_{22}(r) \end{pmatrix} = V(r)^T, \tag{3.3}$$
casts (3.2) into the $2 \times 2$ linear Hamiltonian system
$$v' = p - Q v, \qquad p' = Q^T p + \left(V - Q^T Q - \Omega^2 H^2 I_2\right) v. \tag{3.4}$$

Near $r = 0$, the explicit potential satisfies $V_{11}(r) = O(1)$, $V_{12}(r) = -2\tilde{\omega}/r + O(r)$, and $V_{22}(r) = 2/r^2 + O(1)$, while on $[R^*, \infty)$ the coefficients $V, Q, H$ are uniformly bounded with $H$ bounded away from zero. By Hardy's inequality $\int_0^\infty r^{-2} v_2^2\,dr \le 4 \int_0^\infty (v_2')^2\,dr$ and Young's inequality $\frac{4\tilde{\omega}}{r}|v_1 v_2| \le r^{-2} v_2^2 + 4\tilde{\omega}^2 v_1^2$, the closed lower-semibounded quadratic form
$$q_\sigma[v] = \int_0^\infty \left(\|v' + Q v\|^2 + v^T (V - Q^T Q) v\right) dr$$
has the constant, $\sigma_0$-independent Friedrichs form domain $\mathcal{D} = H^1_0((0, \infty); \mathbb{R}^2)$ (the closure of $C^\infty_c((0, \infty); \mathbb{R}^2)$ in the form norm, which coincides with the $H^1_0$ norm). At $r = 0$, the $v_2$ channel is limit-point (regular exponent $2$, singular exponent $-1 \notin L^2(0, 1)$) and the $v_1$ channel carries the Friedrichs Dirichlet condition $v_1(0) = 0$ (regular exponent $1$, matching finite $\delta\phi_1(0)$), so the regular $2 \times 2$ matrix solution $(U(r); P(r))$ satisfies $v_1 \sim r$, $v_2 \sim r^2$, and $\det U(r) \sim c_0 r^3 > 0$ on $(0, r_0]$.

**Singular-endpoint Morse index via finite-interval exhaustion.** Because $C^\infty_c((0, \infty); \mathbb{R}^2)$ is a form core for $\mathcal{L}(\sigma_0)$ on $\mathcal{D}$, the Morse index $N_{<\Lambda}(\sigma_0)$ at any real shift $\Lambda$ (in particular $\Lambda = 0$ and $\Lambda = \pm 1/500$) equals the monotone limit of the regular Dirichlet Morse indices on compact exhaustions $[\delta, b] \subset (0, \infty)$:
$$N_{<\Lambda}(\sigma_0) = \sup_{\delta \downarrow 0,\; b \uparrow \infty} N_{<\Lambda}([\delta, b]).$$
On each regular interval $[\delta, b]$, the classical matrix Sturm-Liouville conjugate-point theorem equates $N_{<\Lambda}([\delta, b])$ to the number of conjugate points in $(\delta, b)$ of the Dirichlet frame $(U_\delta; P_\delta)$ with $U_\delta(\delta) = 0$, $P_\delta(\delta) = I_2$. Because our origin certificate establishes $\det U(r) > 0$ on $(0, r_0]$ and $(U; P)$ is Lagrangian ($U^T P = P^T U$), direct differentiation confirms that $(U_\delta; P_\delta)$ satisfies on $(\delta, r_0]$ the exact reduction-of-order representation
$$U_\delta(r) = U(r)\!\left(\int_\delta^r \big(U(s)^T U(s)\big)^{-1}\,ds\right)U(\delta)^T, \qquad P_\delta(r) = P(r)\!\left(\int_\delta^r \big(U(s)^T U(s)\big)^{-1}\,ds\right)U(\delta)^T + (U(r)^T)^{-1} U(\delta)^T.$$
In particular, $\det U_\delta(r) > 0$ for all $r \in (\delta, r_0]$, so $(U_\delta; P_\delta)$ has no conjugate points in $(\delta, r_0]$. Right-multiplying by the invertible constant matrix $N_\delta := (U(\delta)^T)^{-1} S(\delta)^{-1}$, where $S(\delta) := \int_\delta^{r_0} (U(s)^T U(s))^{-1}\,ds \succ 0$, preserves all conjugate points and the Riccati matrix $R_\delta = P_\delta U_\delta^{-1}$ identically, and evaluates at $r_0$ to
$$\widetilde{U}_\delta(r_0) = U(r_0), \qquad \widetilde{P}_\delta(r_0) = P(r_0) + (U(r_0)^T)^{-1} S(\delta)^{-1}.$$
Because $U(s) = \mathrm{diag}(s, s^2)(I_2 + O(s))$ as $s \downarrow 0$, we have $\lambda_{\min}(S(\delta)) \ge c_1(\delta^{-1} - r_0^{-1}) \to \infty$, hence $\|S(\delta)^{-1}\| = O(\delta) \to 0$ as $\delta \downarrow 0$. By continuous dependence of the smooth linear Hamiltonian ODE (3.4) on the compact interval $[r_0, R^*]$, the normalized frames $(\widetilde{U}_\delta; \widetilde{P}_\delta) = (U_\delta N_\delta; P_\delta N_\delta)$ converge in $C^1([r_0, R^*])$ to $(U; P)$ as $\delta \downarrow 0$. Since our certificate proves that $y_1(r_0), y_1(R^*) \neq 0$ and that every zero of $y_1 = \det U$ in $(r_0, R^*)$ is simple, $\det U_\delta$ has the exact same number of zeros in $(r_0, R^*)$ for all sufficiently small $\delta > 0$. Moreover, $R_\delta(R^*) = \widetilde{P}_\delta(R^*)\widetilde{U}_\delta(R^*)^{-1} \to P(R^*) U(R^*)^{-1} = R(R^*)$ as $\delta \downarrow 0$, transferring the certified strict Riccati gluing inequality $R(R^*) + K(R^*) \succ 0$ directly to $R_\delta(R^*) + K(R^*) \succ 0$ for all sufficiently small $\delta > 0$; combined with the certified tail coercivity $M_{\mathrm{tail}} \succ 0$ in (3.7), this yields $R_\delta(r) + K(r) \succ 0$ on $[R^*, b]$ for every $b \ge R^*$, forbidding any conjugate point of $(U_\delta; P_\delta)$ on $[R^*, b]$. Hence for all sufficiently small $\delta \in (0, r_0)$ and all $b \ge R^*$, $N_{<\Lambda}([\delta, b])$ stabilizes identically to the certified count of simple zeros of $y_1(r) = \det U(r)$ in $(r_0, R^*)$.

**Reconstruction of admissible physical perturbations.** Conversely, every eigenmode $v = (v_1, v_2) \in \mathcal{D}$ of $\mathcal{L}(\sigma_0) v = \Omega^2 H^2 v$ with coordinate frequency $\Omega^2 = -\gamma^2 < 0$ ($\gamma > 0$, i.e. $\Omega = i\gamma$) reconstructs a regular, exponentially decaying physical solution of the full linearized 4D Einstein-Klein-Gordon system. Indeed, because the right-hand side of (3.2) carries $-\Omega^2 H(r)^2 \to (\gamma H_\infty)^2$ with physical asymptotic growth rate $\gamma_{\mathrm{phys}} = \gamma H_\infty > 0$ (matching $\omega_0 = \tilde{\omega} H_\infty$), symbolic verification in `code/derive_puls_coeffs.py` proves that the asymptotic dispersion determinant of (3.2) at coordinate $\Omega = i\gamma$ factors identically as
$$\left(\mu^2 - \left(1 - (\omega_0 + i\gamma H_\infty)^2\right)\right)\left(\mu^2 - \left(1 - (\omega_0 - i\gamma H_\infty)^2\right)\right) = 0,$$
whose decaying roots satisfy $\mathrm{Re}(\mu) > (\kappa^2 + (\gamma H_\infty)^2)^{1/2} > \kappa$. Thus $v_1(r), v_2(r)$ decay strictly faster than $\phi(r) \sim r^{c_1} e^{-\kappa r}$ as $r \to \infty$. Inverting (3.1) gives $\delta\phi_1 = v_1 / w_1$ and $\zeta = -(q/w_1) v_2$, both regular at $r = 0$ ($\delta\phi_1 = O(1)$, $\zeta = O(r)$) and exponentially decaying at infinity; then $\delta\lambda = 2 r \phi (\psi\,\delta\phi_1 - \phi\,\zeta)$, $W$ from the Hamiltonian constraint $G^t{}_t = 8\pi T^t{}_t$, $\delta\phi_2(r) = (\Omega/\tilde{\omega})\int_r^\infty \zeta(s)\,ds$, and $\delta\nu = (W/\phi - 2\Omega\,\delta\phi_2)/\tilde{\omega}$ all decay exponentially as $r \to \infty$, are regular at $r = 0$, and satisfy all four linearized Einstein-Klein-Gordon equations (including $\mathrm{Im}(\mathrm{KG}) = 0$ via Bianchi/Noether conservation). At $\Omega^2 = 0$, the static-tangent eigenmode $v_0 = v^{\mathrm{stat}}(\sigma_c)$ reconstructs directly from the physical static branch variation $(\partial_\sigma \lambda, \partial_\sigma \nu, \partial_\sigma \phi / \phi, \delta\phi_2 = 0, \delta\tilde{\omega} = \tilde{\omega}'(\sigma_c))$.

## Five-Component Plücker Compound Lift and Riccati Tail Obstruction {#sec.puls.plucker}

To propagate $\det U(r)$ without matrix inversion or determinant cancellation, we lift the $4 \times 2$ Lagrangian frame $(U; P)$ to its Plücker coordinates in $\Lambda^2(\mathbb{R}^4)$:
$$\begin{aligned}
y_1 &= \det U, & y_2 &= u_{11}p_{12} - p_{11}u_{12}, \\
y_3 &= u_{11}p_{22} - p_{21}u_{12}, & y_4 &= u_{21}p_{12} - p_{11}u_{22}, \\
y_5 &= u_{21}p_{22} - p_{21}u_{22}, & y_6 &= \det P, \qquad s_{\mathrm{symp}} = y_2 + y_5 = (U^T P - P^T U)_{12}.
\end{aligned} \tag{3.5}$$
Because (3.4) is Hamiltonian ($V_{12} = V_{21}$), symbolic verification proves with exact zero residual that $s_{\mathrm{symp}}' \equiv 0$ and that the Plücker quadric $I_{\mathrm{Plk}} = y_1 y_6 + y_2^2 + y_3 y_4$ satisfies $I_{\mathrm{Plk}}' \equiv 0$, reducing (3.5) to a closed $5 \times 5$ linear system for $(y_1, y_2, y_3, y_4, y_6)$ whose first component is $y_1 = \det U$ with $y_1' = y_3 - y_4$. Whenever $y_1 \neq 0$, the symmetric Riccati matrix $R = P U^{-1}$ satisfies $R_{11} = -y_4/y_1$, $R_{12} = y_2/y_1$, $R_{22} = y_3/y_1$, and $\det R = y_6/y_1$.

To certify that no conjugate point occurs on $[R^*, \infty)$ and that $\Lambda$ itself is strictly excluded from $\mathrm{spec}(\mathcal{L}(\sigma_0))$, we construct an explicit dyadic symmetric $2 \times 2$ Riccati witness $K(r) = K_0 + K_1 u + K_2 u^2$ ($u = 1/r$) targeting a **strictly positive** asymptotic residual $M_{\mathrm{tail}}(0) \succ 0$ (by shifting the asymptotic CARE target at $u = 0$ by a positive coercivity margin rather than enforcing an unshifted zero-residual CARE equality at infinity) and set $W_{\mathrm{pot}} = V - Q^T Q - \Lambda H^2 I_2$. Completing the square gives
$$\begin{aligned}
\|v' + Q v\|^2 + v^T W_{\mathrm{pot}} v
&= \|v' + Q v + K v\|^2 \\
&\quad - \frac{d}{dr}(v^T K v) + v^T M_{\mathrm{tail}} v,
\end{aligned} \tag{3.6}$$
where $M_{\mathrm{tail}} = W_{\mathrm{pot}} + K' - K^2 - (K Q - Q K)$. Integrating (3.6) along any regular solution matrix $(U; P)$ with $R = P U^{-1}$ on $[R^*, b]$ yields
$$\begin{aligned}
v(b)^T \left(R(b) + K(b)\right) v(b)
&= v(R^*)^T \left(R(R^*) + K(R^*)\right) v(R^*) \\
&\quad + \int_{R^*}^b \|v' + Q v + K v\|^2\,dr + \int_{R^*}^b v^T M_{\mathrm{tail}} v\,dr.
\end{aligned} \tag{3.7}$$
Using Lohner's affine QR representation [Loh87] $y = m + Q_{\mathrm{qr}} z$ (which maintains orthogonal basis conditioning and avoids coordinate wrapping during ODE propagation) at $r = R^*$, the projective ratios $y_k/y_1$ and
$$\det(R + K) = \frac{y_6 - K_{22} y_4 - 2 K_{12} y_2 + K_{11} y_3}{y_1} + (K_{11} K_{22} - K_{12}^2)$$
cancel the common exponential growth mode algebraically. Certifying $R(R^*) + K(R^*) \succ 0$ (via its exact smaller eigenvalue $\lambda_{\min} = 2\det / (\mathrm{tr} + (\max(0, \mathrm{tr}^2 - 4\det))^{1/2}) > 0$) and $M_{\mathrm{tail}}(u) \ge \mu_0 I_2 \succ 0$ uniformly on $[0, 1/R^*]$ implies three consequences simultaneously: (i) $R(b) + K(b) \succ 0$ for all $b \ge R^*$, forbidding any conjugate point on $[R^*, \infty)$; (ii) for every $v \in C^\infty_c((R^*, \infty))$, $\langle v, (\mathcal{L} - \Lambda H^2) v \rangle \ge \mu_0 \|v\|_{L^2}^2$, so the essential spectrum satisfies $\inf \mathrm{spec}_{\mathrm{ess}}(\mathcal{L}(\sigma_0)) \ge \Lambda + \mu_0 / \sup_{r \ge R^*} H^2 > \Lambda$; and (iii) $\Lambda$ cannot be an eigenvalue of $\mathcal{L}(\sigma_0)$, because any nonzero eigenfunction $v = U c \in \mathcal{D}$ has $v(R^*) \neq 0$ (since $y_1(R^*) \neq 0$) and $\liminf_{b \to \infty}(|v(b)|^2 + |p(b)|^2) = 0$, contradicting the strictly positive lower bound $v(R^*)^T (R(R^*) + K(R^*)) v(R^*) > 0$ as $b \to \infty$ in (3.7). Thus $\Lambda \notin \mathrm{spec}(\mathcal{L}(\sigma_0))$.

# Conformal Symplectic Desingularization Down to the Newtonian Limit {#sec.branch}

In standard radial coordinates $r$, the ground-state star radius diverges as $R \sim \sigma_0^{-1/2} \to \infty$ while $\tilde{\omega}^2 - 1 \sim \sigma_0 \to 0$ as $\sigma_0 \to 0^+$. Rather than patching an external asymptotic theorem on $(0, \sigma_{\min}]$, we desingularize both the background and pulsation equations down to $\varepsilon = \sigma_0 = 0$.

Set $\varepsilon = \sigma_0 \ge 0$, introduce the rescaled coordinate $x = \sqrt{\varepsilon}\,r$, and define the $\varepsilon$-regular variables
$$A = 1 + \varepsilon a(x), \qquad C = 1 - \varepsilon c(x), \qquad \phi = \varepsilon f(x), \qquad \psi = \varepsilon^{3/2} g(x), \qquad \tilde{\omega}^2 = 1 + \varepsilon \gamma, \tag{4.1}$$
with $a(0) = c(0) = 0$, $f(0) = 1$, and $g(0) = 0$. In these variables, the background equations (2.3) are polynomial in $\varepsilon$ with no division by $\varepsilon$. At $\varepsilon = 0$, they reduce to the dimensionless Newtonian Schrödinger-Poisson ground-state system
$$a' = -\frac{a}{x} + 2 x f^2, \qquad c' = \frac{a}{x}, \qquad f' = g, \qquad g' = -\frac{2}{x} g - (\gamma - c) f, \tag{4.2}$$
with uniform exterior matching radius $X^* \in [7.5, 11.5]$ across all $\varepsilon \in [0, 0.400]$.

For the $\Omega^2 = 0$ pulsation system (3.4), a direct rescaling leaves $O(1/\varepsilon)$ singular terms because $q(r) = \tilde{\omega} H(r) \to 1$ while $1/r = \sqrt{\varepsilon}/x$. We eliminate all $1/\varepsilon$ terms by a two-step congruence:

1. Apply the symmetric symplectic shear $T_{\mathrm{sh}} = \begin{pmatrix} I_2 & 0 \\ S & I_2 \end{pmatrix}$ with $S = \begin{pmatrix} 0 & -1 \\ -1 & r^{-1} + \psi/\phi \end{pmatrix}$, which preserves the upper block $U$ identically and therefore leaves all conjugate points ($\det U = 0$) unchanged.
2. Apply the constant conformal scaling $D_{\mathrm{sc}} = \mathrm{diag}(\sqrt{\varepsilon}, 1, \varepsilon, \varepsilon^{3/2})$, which satisfies $D_{\mathrm{sc}}^T J D_{\mathrm{sc}} = \varepsilon^{3/2} J$ and preserves all conjugate points via $\det \hat{U}(x) = \varepsilon^{-1/2} \det U(x/\sqrt{\varepsilon})$.

Symbolic algebra verification proves with exact zero residual that the resulting $4 \times 4$ Hamiltonian matrix $\hat{H}(x; \varepsilon) = \begin{pmatrix} \hat{A}_H & \hat{B}_H \\ \hat{C}_H & -\hat{A}_H^T \end{pmatrix}$ is polynomial and smooth in $\varepsilon$ down to $\varepsilon = 0$:
$$\hat{A}_H = \begin{pmatrix} 0 & -Q_\varepsilon \\ 2 + \varepsilon Q_\varepsilon & -\hat{s} \end{pmatrix}, \qquad \hat{B}_H = \begin{pmatrix} 1 & 0 \\ 0 & \varepsilon \end{pmatrix} \succeq 0, \qquad \hat{C}_H = \begin{pmatrix} c_{11} & c_{12} \\ c_{12} & c_{22} \end{pmatrix}, \tag{4.3}$$
where $Q_\varepsilon = (q^2 - 1)/(\varepsilon(q + 1))$ and $\hat{s} = 1/x + g/f$ contain no division by $\varepsilon$. Three structural properties allow our rescaled branch certifier to verify the closed slab $[0, 0.004]$ containing $\varepsilon = 0$:

- **Origin non-degeneracy at $\varepsilon = 0$:** With $s = x^2$, the regular origin solution satisfies
  $$\frac{\det \hat{U}(x)}{x^3} = \frac{\varepsilon}{3}\alpha_1(s) + s\left(\alpha_1(s)\hat{\beta}_2(s) - \beta_1(s)\hat{\alpha}_2(s)\right),$$
  with $\alpha_1(0) = 1$ and $\alpha_1(0)\hat{\beta}_2(0) - \beta_1(0)\hat{\alpha}_2(0) = \frac{4}{45} + O(\varepsilon) > 0$. Certifying $\varepsilon \ge 0$, $\alpha_1(s) > 0$, and $\alpha_1\hat{\beta}_2 - \beta_1\hat{\alpha}_2 > 0$ on $[0, x_0^2]$ proves $\det \hat{U}(x) > 0$ on $(0, x_0]$ simultaneously for $\varepsilon = 0$ and all $\varepsilon > 0$.
- **Stabilizing CARE target at $\varepsilon = 0$:** In the asymptotic limit $x \to \infty$ at $\varepsilon = 0$, the unshifted continuous algebraic Riccati equation $\hat{C}_\infty + K_\infty \hat{A}_\infty + \hat{A}_\infty^T K_\infty - K_\infty \hat{B}_\infty K_\infty = 0$ admits the explicit positive-definite stabilizing solution
  $$K_\infty = \begin{pmatrix} 3\hat{\kappa} & \frac{5}{2}\hat{\kappa}^2 \\ \frac{5}{2}\hat{\kappa}^2 & 2\hat{\kappa}^3 \end{pmatrix} \succ 0, \qquad \hat{\kappa} = \lim_{\varepsilon \to 0^+} \frac{\kappa}{\sqrt{\varepsilon}},$$
  verified to exact zero symbolic residual; the certifier then shifts this asymptotic CARE target by a positive coercivity margin so that $\hat{M}_{\mathrm{tail}}(0) \succ 0$ strictly at $u = 0$ as well as on $(0, 1/X^*]$.
- **Semi-definiteness at $\varepsilon = 0$ vs. open enclosure for $\varepsilon > 0$:** At the degenerate endpoint $\varepsilon = 0$ itself, $\hat{B}_H = \mathrm{diag}(1, 0)$ is only semi-definite, so the Sturm-Liouville Morse-index theorem is applied for $\varepsilon > 0$ rather than at $\varepsilon = 0$. Because the rescaled interval certifier verifies the open inequalities $\det \hat{U}/x^3 > 0$, $\lambda_{\min}(\hat{R} + \hat{K}) > 0$, and $\lambda_{\min}(\hat{M}_{\mathrm{tail}}) > 0$ uniformly across the entire closed slab $\varepsilon \in [0, 0.004]$, every $\varepsilon \in (0, 0.004]$ lies strictly inside the certified enclosure where $\hat{B}_H = \mathrm{diag}(1, \varepsilon) \succ 0$ is positive definite. Thus Theorem 1.1 holds on all of $(0, \sigma_c)$ without relying on any external small-amplitude stability theorem.
- **Global branch uniqueness and overlapping-bracket continuation:** On every single one of the 3,404 leaves covering $[0, 0.271038]$ and $[0.271078, 0.400]$, `code/mbs_branch_cert.c` certifies the rescaled first-critical-point non-decay inequality ($\eta_1 < q_{x,\min}$ and $\eta_0/(q_{x,\min} - \eta_1) < -f_\gamma(X^*)$), which rules out two distinct funnel-resident solutions $\gamma_1 < \gamma_2$ inside the same leaf bracket directly via the interpolated resident-state difference proof of Lemma 5.2(2) (applied to the rescaled divided differences $G = -(f_2 - f_1)/(\gamma_2 - \gamma_1)$, $\delta\hat{m}$, and $\delta\hat{z}$ without assuming intermediate shots are resident or that the resident set is connected). To identify solutions across adjacent leaves and across independent calculations (never relying on amplitude adjacency alone), the certifier additionally verifies: (i) internal seam gluing across every leaf boundary via first-exit shooting inside the intersection of the two adjacent leaf brackets with funnel egress into both leaves; (ii) shard-independent canonical endpoint bridges at $X_{\mathrm{can}} = 7.5$ at both endpoints of all 112 tasks, gluing all 110 inter-task boundaries transitively across shards; and (iii) explicit Kaup-to-rescaled bridges proving that both Kaup-window endpoints ($\sigma_L, \sigma_R$ at $R^* = 19$) and all seven Table-1 amplitudes ($0.200 \dots 0.350$ at $R^* \in [16, 22]$) enclose the exact same unique funnel-resident ground-state solution as the actual covering leaves of the 112-task branch cover (via task endpoints for $0.200, 0.270, 0.271, \sigma_L, \sigma_R, 0.272, 0.300$, and via direct canonical-bracket checks against both adjacent covering leaves at the interior slice boundaries $0.250$ in task 062 and $0.350$ in task 099). In each of these nine bridges, `code/mbs_kaup_cert.c` exports certified exact dyadic bounds $(k_{\mathrm{dec,kaup}}, \rho_{\mathrm{abs,kaup}}, \kappa_{\mathrm{kaup}})$ from the incoming unscaled source funnel (ranging over $k_{\mathrm{dec,kaup}} \in [0.462646, 0.561768]$ and $\rho_{\mathrm{abs,kaup}} \in [0.479003, 0.604737]$ across the nine amplitudes; full hexadecimal tuples in `results/results_cert.txt`), and `code/mbs_branch_cert.c` carries those independent bounds through the rescaling $x = \sqrt{\sigma_0}\,r$ via directed rounding to obtain $k_{\mathrm{dec,src}} = \mathrm{lo}(k_{\mathrm{dec,kaup}}/\sqrt{\sigma_0}) \in [0.949560, 1.034508]$, $\rho_{\mathrm{abs,src}} = \mathrm{hi}(\rho_{\mathrm{abs,kaup}}/\sqrt{\sigma_0}) \in [1.022191, 1.071086]$, and $\hat{\kappa}_{\mathrm{src}} = \kappa_{\mathrm{kaup}}/\sqrt{\sigma_0}$. Direct residence in $\mathcal{F}_{\mathrm{can}}$ is checked on $[7.5, X_{\mathrm{hi}}]$ for $X_{\mathrm{hi}} \ge \sqrt{\sigma_0}\,R_{\mathrm{kaup}}$ ($X_{\mathrm{hi}} \in [9.46875, 10.43750]$), and strict egress of $\mathcal{F}_{\mathrm{can}}$ on $[X_{\mathrm{hi}}, \infty)$ is certified exclusively against the independent source-derived tail bounds built from $(k_{\mathrm{dec,src}}, \rho_{\mathrm{abs,src}})$, the unmultiplied inequality $2\hat{M}_{\min} > X_{\mathrm{hi}}^3 f_{\max}^2$, and the hull of the recomputed and directly transferred $\hat{\kappa}_{\mathrm{src}}$; `code/run_cert.sh` and `code/replay.sh` cross-check all nine `[BRIDGE-EXPORT]` and `[BRIDGE-IMPORT]` tuples for exact byte equality.

Figure 2 shows the certified Riccati gluing and tail coercivity margins across all 112 tasks (contiguous amplitude intervals partitioned for independent verification) subdivided into 3,404 leaves (terminal adaptive subintervals on which the interval tests close without further bisection), covering both conformal segments and the intermediate Kaup window.

![Certified Riccati interface gluing margin $\min \lambda_{\min}(\hat{R} + \hat{K})$ (top) and Riccati tail coercivity margin $\min \lambda_{\min}(\hat{M}_{\mathrm{tail}})$ (bottom) across all 112 contiguous tasks covering $\lbrack 0, 0.271038 \rbrack$ (blue, $N_{<0}=0$) and $\lbrack 0.271078, 0.400 \rbrack$ (red, $N_{<0}=1$), together with the shifted-eigenvalue minima across the Kaup window $\lbrack 0.271038, 0.271078 \rbrack$ (amber).](figures/fig2_branch_margins.pdf)

<!-- audio-description
Two stacked semi-log bar charts spanning sigma_0 from 0 to 0.400. The top panel shows the minimum eigenvalue margin min lambda_min(R + K) strictly above zero across all 74 sub-Kaup tasks (blue, at least 0.4624 near 0 and at least 0.0158 overall), the Kaup window shifted-operator margin (amber, at least 0.0022), and all 38 super-Kaup tasks (red, at least 0.2397). The bottom panel shows min lambda_min(M_tail) strictly positive everywhere: at least 0.00391 on [0, 0.004], above 0.00391 across the rest of the sub-Kaup branch, 0.00187 across the Kaup window, and at least 0.04527 on the super-Kaup branch.
-->

Across all 112 tasks (3,404 leaves) covering $[0, 0.271038]$ and $[0.271078, 0.400]$, both positivity margins remain strictly bounded above zero and cover $[0, 0.400]$ without any amplitude gap when combined with the Kaup turning-point window.

# Zero-Gap Crossing Across the Kaup Window {#sec.crossing}

To close the Kaup turning-point window $[\sigma_L, \sigma_R] = [0.271038, 0.271078]$ with zero gap, we combine three lemmas establishing zero-mode characterization, $H^1$ kernel equivalence, spectral isolation, and transverse crossing.

```{=latex}
\begin{lemma}[Static-tangent zero modes]\label{lem.stat}
Let $(\delta A, \delta C, \delta\phi, \delta\psi, \delta\tilde{\omega})$ be any solution of the linearized static Einstein-Klein-Gordon equations \textup{(2.3)} around a ground-state background $(\sigma_0, \tilde{\omega}_*)$. Setting $\delta\lambda = \delta A / A$, $\delta\phi_1 = \delta\phi / \phi$, and $\zeta = -(\delta\lambda - 2 r \psi\,\delta\phi)/(2 r \phi^2)$ in the Liouville map \textup{(3.1)} yields an exact solution of $\mathcal{L}(\sigma_0) v = 0$. Consequently, the two-dimensional space of solutions of $\mathcal{L}(\sigma_0) v = 0$ regular at $r = 0$ is spanned by the branch tangent $v^{(1)} = v^{\mathrm{stat}}$ (varying $\sigma_0$ along $\tilde{\omega} = \tilde{\omega}_*(\sigma_0)$) and the fixed-$\sigma_0$ frequency tangent $v^{(2)} = v^{\tilde{\omega}}$ (varying $\tilde{\omega}$ at fixed $\sigma_0$).
\end{lemma}
```

<!-- statement
id: lem-stat
label: PROVED
certificate: results/derive_puls_coeffs.txt
-->

```{=latex}
\begin{proof}
Symbolic algebra verification confirms with exact zero residual that substituting $(\delta\phi_1, \zeta)$ from any solution of the linearized static system into both components of the pulsation operator at $\Omega^2 = 0$ vanishes identically. At $r = 0$, both $v^{(1)}$ and $v^{(2)}$ are regular because $\delta A = O(r^2)$, $\delta\phi = O(1)$, and $\delta\psi = O(r)$, giving $v_1 = O(r)$ and $v_2 = O(r^2)$. They are linearly independent whenever $\phi_{\tilde{\omega}} \not\equiv 0$ (indeed $\phi_{\tilde{\omega}}(0) = 0$ while $\partial_{\sigma_0}\phi(0) = 1$), so they span the two-dimensional origin-regular kernel of $\mathcal{L}(\sigma_0)$.
\end{proof}
```

Next we exclude the fixed-$\sigma_0$ frequency variation $v^{(2)}$ from $L^2((0, \infty), H^2 dr)$ and characterize square-integrability of $v^{(1)}$.

```{=latex}
\begin{lemma}[Decaying-tail matching map, non-decay of $\phi_{\tilde{\omega}}$, and $H^1$ kernel equivalence]\label{lem.kernel}
Across the Kaup window $[\sigma_L, \sigma_R] = [0.271038, 0.271078]$, the certified solution satisfies:
\begin{enumerate}[label=(\arabic*)]
\item For $g(r) = -\phi_{\tilde{\omega}}(r)$ at fixed $\sigma_0$, one has $g(R^*) > 0$ and $g'(R^*) > 0$ at $R^* = 19$, and no critical point $r_0 > R^*$ with $g'(r_0) = 0$ can occur (with certified Gronwall contraction $\eta_1 < q_{\min}$); hence $-\phi_{\tilde{\omega}}(r) \ge -\phi_{\tilde{\omega}}(R^*) > 0$ for all $r \ge R^*$.
\item Near every certified funnel solution $(\bar{\sigma}_0, \bar{\tilde{\omega}})$, there exists an explicit real-analytic ($C^\omega$) decaying-tail matching map $\Psi(\sigma_0, \tilde{\omega})$ whose zeros correspond bijectively to exponentially decaying exterior solutions in the funnel, and part (1) gives $\partial_{\tilde{\omega}}\Psi(\bar{\sigma}_0, \bar{\tilde{\omega}}) \neq 0$. Consequently, the implicit function theorem produces a unique local real-analytic ($C^2$) funnel-resident branch $\tilde{\omega}_*(\sigma_0)$ inside the bracket, and overlapping-bracket continuation across $R^* = 18, 19, 22$ and the rescaled cover identifies all calculations as one single global funnel-resident branch.
\item Along the branch tangent $v^{(1)}$, one has $v^{(1)} \in H^1_0((0, \infty); \mathbb{R}^2)$ if and only if $M'(\sigma_0) = 0$. More precisely, if $M'(\sigma_0) \neq 0$, then $|v_2^{(1)}(r)|$ grows exponentially like $r^{-1} \phi(r)^{-1}$ as $r \to \infty$, so $v^{(1)} \notin L^2((0, \infty), H^2\,dr; \mathbb{R}^2)$.
\end{enumerate}
Consequently, for every $\sigma_0 \in [\sigma_L, \sigma_R]$, $0 \in \mathrm{spec}(\mathcal{L}(\sigma_0))$ if and only if $M'(\sigma_0) = 0$ (i.e., $\sigma_0 = \sigma_c$).
\end{lemma}
```

<!-- statement
id: lem-kernel
label: PROVED
certificate: results/results_cert.txt
-->

```{=latex}
\begin{proof}
For part (1), if a first critical point $r_0 > R^*$ existed with $g'(r_0) = 0$ and $g''(r_0) \le 0$, then $0 < g(R^*) \le g(r) \le g(r_0) = M_0$ on $[R^*, r_0]$ and $\int_{R^*}^{r_0} |g'(r)|\,dr = M_0 - g(R^*) \le M_0$. Integrating the linearized background equations for $(m_{\tilde{\omega}}, \nu_{\tilde{\omega}} + \lambda_{\tilde{\omega}})$ from $R^*$ to $r_0$ gives a linear Gronwall bound $q_{\min} M_0 \le \eta_0 + \eta_1 M_0$ with $\eta_1 < q_{\min}$ and $\eta_0 / (q_{\min} - \eta_1) < g(R^*)$, a contradiction. Our turning-point interval certifier establishes this strict inequality across all 80 contiguous mean-value-theorem (MVT) subintervals of $[\sigma_L, \sigma_R]$ (computing all lower denominators and Gronwall factors strictly in interval arithmetic). Since $H(r) \to H_\infty > 0$, we obtain $|v_1^{(2)}(r)| = r H(r)^{-1/2} g(r) \ge c\,r \to \infty$, so $v^{(2)} \notin L^2((0, \infty), H^2\,dr)$. Thus any zero mode $v = c_1 v^{(1)} + c_2 v^{(2)} \in L^2((0, \infty), H^2\,dr)$ must have $c_2 = 0$.

For part (2), we construct the decaying-tail matching map directly on the weighted Banach space $E_0 = \{u \in C^1_\alpha([R^*, \infty)) : u(R^*) = 0\}$ equipped with $\|u\|_{E_0} = \sup_{r \ge R^*} e^{\alpha(r - R^*)}(|u(r)| + |u'(r)|)$, where $\alpha = \frac{1}{2} k_{\mathrm{dec}} \in (0, \bar{\kappa})$ and $\bar{\kappa} = (1 - \bar{\omega}_0^2)^{1/2} > 0$ is the asymptotic decay rate of a certified funnel solution $(\bar{A}, \bar{C}, \bar{\phi}, \bar{\psi})$ at $(\bar{\sigma}_0, \bar{\tilde{\omega}})$. Given boundary data $(A_R, C_R, \phi_R, \tilde{\omega})$ near $(\bar{A}, \bar{C}, \bar{\phi})(R^*)$ and $\bar{\tilde{\omega}}$, and $u \in E_0$, set $\phi(r) = \phi_R \frac{R^*}{r} e^{-\bar{\kappa}(r - R^*)} + u(r)$ and solve the coupled forward Volterra metric equations for $(A[\phi], C[\phi])$ on $[R^*, \infty)$ from $(A_R, C_R)$; since $\phi, \phi' \in C^0_\alpha([R^*, \infty))$, the source terms $r^2(\phi^2 + (\phi')^2)$ are integrable with real-analytic Fr\'echet dependence on $(u, A_R, C_R, \phi_R, \tilde{\omega})$. The reference spherical Yukawa operator $L_{\mathrm{ref}} u = u'' + \frac{2}{r} u' - \bar{\kappa}^2 u$ with Dirichlet condition $u(R^*) = 0$ has explicit bounded inverse $L_{\mathrm{ref}}^{-1} : C^0_\alpha([R^*, \infty)) \to E_0$ given by the Green's kernel
$$(L_{\mathrm{ref}}^{-1} f)(r) = -\frac{1}{2\bar{\kappa} r}\int_{R^*}^\infty \left(e^{-\bar{\kappa}|r-s|} - e^{-\bar{\kappa}(r+s-2R^*)}\right) s f(s)\,ds,$$
which is bounded on $C^0_\alpha$ because $0 < \alpha < \bar{\kappa}$. Decaying tail solutions in $E_0$ with data $(A_R, C_R, \phi_R, \tilde{\omega})$ are precisely the zeros of the real-analytic map $F_{\mathrm{tail}} : E_0 \times \mathbb{R}^4 \to E_0$,
$$F_{\mathrm{tail}}(u;\, A_R, C_R, \phi_R, \tilde{\omega}) := u - L_{\mathrm{ref}}^{-1}\!\left[\left(q_{\mathrm{bg}}[\phi] - \bar{\kappa}^2\right)\phi - \left(p[\phi] - \frac{2}{r}\right)\phi'\right].$$
At the certified solution $\bar{u}$, the asymptotic frequency matches $\bar{\omega}_0$ identically, so $q_{\mathrm{bg}}[\bar{\phi}](r) - \bar{\kappa}^2 = O(r^{-1}) \to 0$, $p[\bar{\phi}](r) - \frac{2}{r} = O(r^{-2}) \to 0$, and the nonlocal metric-variation terms carry factors of $\bar{\phi}(r), \bar{\psi}(r) = O(e^{-\bar{\kappa} r})$. By Arzel\`a-Ascoli on weighted spaces with vanishing tails, $D_u(F_{\mathrm{tail}} - \mathrm{Id})(\bar{u}) : E_0 \to E_0$ is compact, so $D_u F_{\mathrm{tail}}(\bar{u})$ is Fredholm of index $0$. Any $v \in \ker D_u F_{\mathrm{tail}}(\bar{u})$ solves the linearized exterior system on $[R^*, \infty)$ with $\delta A(R^*) = \delta C(R^*) = \delta\phi(R^*) = 0$, $\delta\tilde{\omega} = 0$, and $v \in C^1_\alpha([R^*, \infty))$. If $v \not\equiv 0$, reversing sign if needed gives $v'(R^*) > 0$ and $v(r) \to 0$ as $r \to \infty$, forcing a first positive maximum $r_0 > R^*$ with $v(r_0) = M_0 > 0$, $v'(r_0) = 0$, $v''(r_0) \le 0$. Since $X(R^*) = 0$ and $\delta\tilde{\omega} = 0$, the exact same Gronwall estimate of part (1) yields $q_{\min} M_0 \le \eta_1 M_0$ with $\eta_1 < q_{\min}$, forcing $M_0 = 0$, a contradiction. Hence $D_u F_{\mathrm{tail}}(\bar{u})$ is an isomorphism, and the Banach-space implicit function theorem produces a unique local real-analytic tail solution map $(A_R, C_R, \phi_R, \tilde{\omega}) \mapsto \phi_{\mathrm{tail}}$ in $E_0$.

Composing this real-analytic tail map with the real-analytic origin flow $Y_{\mathrm{orig}}(R^*; \sigma_0, \tilde{\omega}) = (A_R, C_R, \phi_R, \psi_R)$ defines the real-analytic scalar decaying-tail matching defect
$$\Psi(\sigma_0, \tilde{\omega}) := \psi_R(\sigma_0, \tilde{\omega}) - \partial_r \phi_{\mathrm{tail}}(R^*;\, A_R, C_R, \phi_R, \tilde{\omega}),$$
whose zeros $\Psi(\sigma_0, \tilde{\omega}) = 0$ are in one-to-one correspondence with exponentially decaying funnel solutions near $(\bar{\sigma}_0, \bar{\tilde{\omega}})$. If $\partial_{\tilde{\omega}}\Psi(\bar{\sigma}_0, \bar{\tilde{\omega}}) = 0$, then the fixed-$\sigma_0$ variations of the origin and tail flows match in all four components $(A, C, \phi, \psi)$ at $r = R^*$, forcing $\phi_{\tilde{\omega}} \equiv \delta\phi_{\mathrm{tail}} \in C^1_\alpha([R^*, \infty))$ to decay exponentially as $r \to \infty$, contradicting part (1). Therefore $\partial_{\tilde{\omega}}\Psi(\bar{\sigma}_0, \bar{\tilde{\omega}}) \neq 0$, and the implicit function theorem yields a unique local real-analytic (in particular $C^2$) branch $\tilde{\omega}_*(\sigma_0)$ whose branch derivatives satisfy $\partial_{\sigma_0}\phi, \partial_{\sigma_0}^2\phi \in C^1_\alpha([R^*, \infty))$.

To prove global uniqueness inside each certified bracket $I = [\tilde{\omega}_{\mathrm{lo}}, \tilde{\omega}_{\mathrm{hi}}]$ without assuming the funnel-resident set is connected or that intermediate shots stay resident, suppose for contradiction that $\tilde{\omega}_1 < \tilde{\omega}_2$ in $I$ both yield funnel-resident solutions $Z_j = (m_j, \nu_j, \phi_j, \psi_j, \tilde{\omega}_j)$ ($j = 1, 2$) at fixed $\sigma_0$. Because both $Z_1$ and $Z_2$ remain in $\mathcal{F}$ for all $r \ge R^*$, both satisfy every bootstrap tail bound unconditionally on $[R^*, \infty)$; by convexity of every interval bound (and $\nu_j' > 0 \implies C_j = e^{-\nu_j} \le C_{\max}$), their pointwise straight-line interpolation $Z_\theta(r) = (1 - \theta) Z_1(r) + \theta Z_2(r)$ ($\theta \in [0, 1]$) satisfies the exact same tail envelopes on $[R^*, \infty)$ for every $\theta \in [0, 1]$. Set $\Delta\tilde{\omega} = \tilde{\omega}_2 - \tilde{\omega}_1 > 0$ and form the divided differences $G(r) = -(\phi_2 - \phi_1)/\Delta\tilde{\omega}$, $\delta m = (m_2 - m_1)/\Delta\tilde{\omega}$, $\delta\lambda = (\lambda_2 - \lambda_1)/\Delta\tilde{\omega}$, and $\delta\nu = (\nu_2 - \nu_1)/\Delta\tilde{\omega}$. On the compact interior $[0, R^*]$, the origin IVP is smooth across all of $I$, so the one-dimensional mean value theorem on $[\tilde{\omega}_1, \tilde{\omega}_2] \subset I$ gives $G(R^*) \ge g_{R,\mathrm{lo}} > 0$, $G'(R^*) > 0$, and $X(R^*) := |\delta m(R^*)| + |\delta(\nu + \lambda)(R^*)| \le X_R$ using the certified interval enclosures at $R^*$. On $[R^*, \infty)$, applying the fundamental theorem of calculus along $Z_\theta(r)$ to the metric equations for $m'$ and $(\nu + \lambda)'$ (with $|\delta\lambda| \le \frac{2 A_{\max}}{R^*} |\delta m|$ and $|\delta A| \le \frac{2 A_{\max}^2}{R^*} |\delta m|$) and rewriting the scalar difference via the exact bilinear identity $a_2 b_2 - a_1 b_1 = \frac{a_1+a_2}{2}(b_2 - b_1) + (a_2 - a_1)\frac{b_1+b_2}{2}$ together with
$$q_{\mathrm{bg},2} - q_{\mathrm{bg},1} = (A_2 - A_1)(1 - \tilde{\omega}_2^2 C_2) - A_1\!\left((\tilde{\omega}_2^2 - \tilde{\omega}_1^2) C_2 + \tilde{\omega}_1^2 (C_2 - C_1)\right)$$
(where $1 - \tilde{\omega}_2^2 C_2 \in (0, 1)$ on the resident trajectory $Z_2$, and identically $q_{x,2} - q_{x,1} = -\varepsilon(a_2 - a_1) w_{2,2} - A_1((\gamma_2 - \gamma_1) C_2 - (1 + \varepsilon\gamma_1)(c_2 - c_1))$ with $|w_{2,2}| \le w_{2,\max}$ in the rescaled variables of Section 4) shows that if $G$ had a first critical point $r_0 > R^*$ with $G'(r_0) = 0$, $G''(r_0) \le 0$, and $G(r_0) = M_0 \ge G(R^*) > 0$, then $\frac{1}{2}(q_{\mathrm{bg},1}(r_0) + q_{\mathrm{bg},2}(r_0)) \ge q_{\min}$ and the exact certified contraction bounds ($\varepsilon_1 < \frac{1}{2}$, $\eta_1 < q_{\min}$) yield $q_{\min} M_0 \le \eta_0 + \eta_1 M_0$, contradicting $\eta_0/(q_{\min} - \eta_1) < g_{R,\mathrm{lo}} \le M_0$. Hence $G'(r) > 0$ and $G(r) \ge G(R^*) > 0$ for all $r \ge R^*$, contradicting $G(r) = -(\phi_2(r) - \phi_1(r))/\Delta\tilde{\omega} \to 0$ as $r \to \infty$. Therefore the funnel-resident solution is strictly unique inside every certified bracket. Across the Kaup window, Section [2c] of \texttt{code/mbs\_kaup\_cert.c} explicitly verifies that every $R^* = 18$ slice bracket $W_{18}(\sigma)$ sits strictly inside the corresponding $R^* = 19$ slice bracket $W_{19}(\sigma)$ with certified egress into $\mathcal{F}_{19}$, that all 79 internal slice boundaries satisfy $W_{18}(\sigma_{j+1}) \subset W_{19,j}(\sigma_{j+1}) \cap W_{19,j+1}(\sigma_{j+1})$ with egress into both adjacent funnels, and that both $R^* = 22$ endpoint brackets ($\sigma_L, \sigma_R$) bridge through a common $R^* = 19$ point funnel into both $\mathcal{F}_{22}$ and $\mathcal{F}_{19}$. Together with the rescaled seam gluing and Kaup-to-rescaled bridges of Section 4, all calculations identify one single global funnel-resident real-analytic branch across $(0, 0.400]$.

For part (3), since part (2) already establishes $\partial_{\sigma_0}\phi, \partial_{\sigma_0}^2\phi \in C^1_\alpha([R^*, \infty))$, the first- and second-order variational systems satisfy the certified maximum-principle tail bounds $|\partial_{\sigma_0}\phi(r)| \le M_1 e^{-\alpha(r - R^*)}$ and $|\partial_{\sigma_0}\psi(r)| \le M_1' e^{-\alpha(r - R^*)}$ on $[R^*, \infty)$ with $\alpha = \frac{1}{2} k_{\mathrm{dec}}$ (verified via linear homotopy $t \in [0, 1]$ on the inhomogeneous terms, with unique trivial solution at $t = 0$ by part (1)), and bound $|\delta m^{(1)}(r) - M'(\sigma_0)|$ via \textup{(2.4)}. Specifically, differentiating $m'(r)$ along the branch gives
$$\partial_r(\delta m^{(1)}(r)) = \frac{1}{2}r^2\,\partial_{\sigma_0}\!\left((\tilde{\omega}^2 C + 1)\phi^2 + A^{-1}\psi^2\right) = O\!\left(r^2 e^{-(k_{\mathrm{dec}} + \alpha) r}\right),$$
so integrating from $r$ to $\infty$ yields
$$\delta m^{(1)}(r) = M'(\sigma_0) + O\!\left(r^2 e^{-(k_{\mathrm{dec}} + \alpha) r}\right), \qquad \delta\lambda^{(1)}(r) = A(r)\,\frac{2\,\delta m^{(1)}(r)}{r}.$$
Substituting $\delta\lambda^{(1)}$ and $\psi = \rho\phi$ into the Liouville formula \textup{(3.1)} for $v_2^{(1)}$ gives
\begin{equation}
v_2^{(1)}(r) = \frac{A(r)\,\delta m^{(1)}(r)}{\tilde{\omega} H(r)^{3/2}\,r\,\phi(r)} - \frac{r\,\rho(r)\,\partial_{\sigma_0}\phi(r)}{\tilde{\omega} H(r)^{3/2}}. \tag{5.1}
\end{equation}
The second term in \textup{(5.1)} decays as $O(r e^{-\alpha r}) \in L^2((R^*, \infty), H^2\,dr)$. For the first term, inside the exterior funnel \textup{(2.6)} across all 80 subintervals of $[\sigma_L, \sigma_R]$, the certifier logs $\omega_0 \in [0.85303998, 0.85305718]$, decay rate $\kappa = (1 - \omega_0^2)^{1/2} \in [0.52181745, 0.52184557]$, $k_{\mathrm{dec}} \ge 0.517758$, and $\rho(r) \ge \rho_{\mathrm{lo}}(1/r) \ge -\kappa_{\mathrm{lo}} + c_1/r - O(1/r^2)$, and enforces $k_{\mathrm{dec}} + \alpha = \frac{3}{2} k_{\mathrm{dec}} \ge 0.776638 > 0.521896 \ge \kappa_{\mathrm{lo}} > \kappa$ (with $\kappa_{\mathrm{lo}} \ge \kappa + 5 \times 10^{-5}$), whence $\phi(r) \ge c_\phi r^{c_1} e^{-\kappa_{\mathrm{lo}} r}$ with $\kappa_{\mathrm{lo}} < k_{\mathrm{dec}} + \alpha$. Therefore the remainder ratio $r e^{-(k_{\mathrm{dec}} + \alpha) r} / \phi(r)$ decays exponentially as $r \to \infty$. If $M'(\sigma_0) \neq 0$, the leading ADM metric-variation term $\frac{M'(\sigma_0)}{\tilde{\omega} H_\infty^{3/2} r \phi(r)}$ diverges exponentially like $r^{-1-c_1} e^{+\kappa r}$, so $v^{(1)} \notin L^2((0, \infty), H^2\,dr)$. Conversely, if $M'(\sigma_0) = 0$ (i.e., $\sigma_0 = \sigma_c$), then $\delta m^{(1)}(r) = O(r^2 e^{-(k_{\mathrm{dec}} + \alpha) r})$ cancels the $1/\phi(r)$ growth, leaving $|v_2^{(1)}(r)| = O(r^{1-c_1} e^{-(k_{\mathrm{dec}} + \alpha - \kappa_{\mathrm{lo}}) r}) + O(r e^{-\alpha r})$, and by \textup{(3.4)} the derivatives $(v^{(1)})'$ enjoy the same exponential decay; hence $v^{(1)} \in H^1_0((0, \infty); \mathbb{R}^2)$. Finally, because $M'(\sigma_L) > 0$, $M'(\sigma_R) < 0$, and $M''(\sigma_0) < 0$ across $[\sigma_L, \sigma_R]$, $\sigma_c$ is the unique zero of $M'$ in $[\sigma_L, \sigma_R]$.
\end{proof}
```

We now combine spectral isolation on the common form domain with the exact Wronskian slope identity at $\sigma_c$.

```{=latex}
\begin{lemma}[Spectral isolation and turning-point slope identity]\label{lem.slope}
Across all 40 contiguous MVT subintervals of $[\sigma_L, \sigma_R] = [0.271038, 0.271078]$, the Kaup certifier establishes $N_{<-1/500}(\sigma_0) = 0$ and $N_{<+1/500}(\sigma_0) = 1$ at the exact rational thresholds $\Lambda = \pm 1/500$, together with strict Riccati gluing and tail positivity excluding both endpoints $\pm 1/500$ from $\mathrm{spec}(\mathcal{L}(\sigma_0))$. Consequently, $\mathcal{L}(\sigma_0)$ possesses a unique simple $C^2$ eigenvalue $\Omega_0^2(\sigma_0) \in (-1/500, +1/500)$ on $[\sigma_L, \sigma_R]$ with $\Omega_1^2(\sigma_0) > +1/500 > 0$. Moreover, at $\sigma_c$,
$$\frac{d\Omega_0^2}{d\sigma_0}(\sigma_c) \int_0^\infty H(r)^2 \|v_0(r)\|^2 \, dr = -\frac{M''(\sigma_c)\,\omega_0'(\sigma_c)}{H_\infty\,\omega_0(\sigma_c)} < 0.$$
\end{lemma}
```

<!-- statement
id: lem-slope
label: PROVED
certificate: [results/results_cert.txt, results/derive_puls_coeffs.txt]
-->

```{=latex}
\begin{proof}
Because binary64 $0.002$ exceeds exact $1/500$ by $3/72057594037927936000$, the certifier encloses the exact rational thresholds $\Lambda = \pm 1/500$ directly in interval arithmetic. By Section~\ref{sec.puls.plucker}, strict gluing $R(R^*) + K(R^*) \succ 0$ and strict tail coercivity $M_{\mathrm{tail}}(u) \succ 0$ on $[0, 1/R^*]$ exclude both $\Lambda = -1/500$ and $\Lambda = +1/500$ from $\mathrm{spec}(\mathcal{L}(\sigma_0))$ (point and essential spectrum alike). To apply Kato perturbation theory on the constant form domain $\mathcal{D} = H^1_0((0, \infty); \mathbb{R}^2)$, we also bound $\rho_1 := \partial_\sigma \rho$ and $\rho_2 := \partial_\sigma^2 \rho$ (which enter $V_{12}$ and $V_{22}$) uniformly on $(0, \infty) \times [\sigma_L, \sigma_R]$. On $[0, R^*]$, $\phi > 0$ uniformly and the origin flow is smooth, so $\rho, \rho_1, \rho_2$ are uniformly bounded. On $[R^*, \infty)$, differentiating the Riccati equation \textup{(2.7)} along the $C^\omega$ branch yields $\rho_k' - \mu(r)\rho_k = F_k(r)$ ($k = 1, 2$), where $\mu(r) := -2\rho(r) - p(r)$, $F_1 := -p_1\rho + q_1$, and $F_2 := -2\rho_1^2 - 2 p_1\rho_1 - p_2\rho + q_2$ (with $p_k = \partial_\sigma^k p$ and $q_k = \partial_\sigma^k q_{\mathrm{bg}}$). Because $\rho(r) \le -k_{\mathrm{dec}} < 0$ and $p(r) \to 0$ uniformly, there exists $R_1 \ge R^*$ independent of $\sigma_0 \in [\sigma_L, \sigma_R]$ such that $\mu(r) \ge k_{\mathrm{dec}} > 0$ for all $r \ge R_1$. Moreover, $E(r) := r^2 H(r)^{-1} \phi(r)^2$ satisfies $E'/E = 2/r - H'/H + 2\rho = p + 2\rho = -\mu$, so $(E \rho_k)' = E F_k$. Crucially, the $\phi^2$ denominator cancels identically in $E(r)\rho_1(r) = r^2 H^{-1}(\psi_1\phi - \psi\phi_1) = O(r^2 e^{-(k_{\mathrm{dec}} + \alpha)r}) \to 0$ as $r \to \infty$, so integrating backward from $\infty$ gives
$$\rho_1(r) = -\int_r^\infty \exp\!\left(-\int_r^s \mu(t)\,dt\right) F_1(s)\,ds \implies |\rho_1(r)| \le \frac{\sup_{s \ge R_1} |F_1(s)|}{k_{\mathrm{dec}}} \qquad \forall r \ge R_1,$$
which is finite uniformly on $[\sigma_L, \sigma_R]$ because the certified first-derivative bounds keep $p_1, q_1$ uniformly bounded on $[R^*, \infty)$. Next, differentiating $\psi = \rho\phi$ twice gives $\psi_2 = \rho_2\phi + 2\rho_1\phi_1 + \rho\phi_2$, hence $E(r)\rho_2(r) = r^2 H^{-1}\phi(\psi_2 - \rho\phi_2 - 2\rho_1\phi_1) = O(r^2 e^{-(k_{\mathrm{dec}} + \alpha)r}) \to 0$ as $r \to \infty$ (using the uniform bound on $\rho_1$), so the exact same backward integral bounds $|\rho_2(r)| \le \sup_{s \ge R_1}|F_2(s)| / k_{\mathrm{dec}}$ uniformly on $[R_1, \infty) \times [\sigma_L, \sigma_R]$. Consequently, on the constant form domain $\mathcal{D} = H^1_0((0, \infty); \mathbb{R}^2)$, the leading singular term $V_{22} = 2/r^2 + O(1)$ is independent of $\sigma_0$, while $\partial_\sigma^k V_{11}$, $\partial_\sigma^k V_{22}$, $\partial_\sigma^k Q$, $\partial_\sigma^k H$ are uniformly bounded on $(0, \infty)$ and $\partial_\sigma^k V_{12} = -2(\partial_\sigma^k\tilde{\omega})/r + O(1)$ is form-bounded on $H^1_0$ by Hardy's inequality for $k = 0, 1, 2$. Hence the normalized Friedrichs operators $\widetilde{\mathcal{L}}(\sigma_0) = H(\sigma_0)^{-1} \mathcal{L}(\sigma_0) H(\sigma_0)^{-1}$ on the fixed Hilbert space $L^2((0, \infty); \mathbb{R}^2)$ form a $C^2$ family of form-bounded perturbations on the common form domain $\mathcal{D}$ with constant spectral gap around $\Gamma = \{|z| = 1/500\}$. By Kato's perturbation theory for $C^2$ form-domain families, the Riesz projection $P(\sigma_0) = (2\pi i)^{-1}\oint_\Gamma (z - \widetilde{\mathcal{L}}(\sigma_0))^{-1}\,dz$ is $C^2$ in operator norm with constant rank $1$, yielding a unique simple $C^2$ eigenvalue branch $\Omega_0^2(\sigma_0) \in (-1/500, +1/500)$ and normalized eigenfunction $v_0(\sigma_0) \in \mathcal{D}$ separated from the rest of the spectrum by $\Omega_1^2(\sigma_0) > +1/500$. Since $N_{<0}(\sigma_L) = 0$ and $N_{<0}(\sigma_R) = 1$, and $\Omega_0^2(\sigma_0) = 0$ occurs exclusively at $\sigma_0 = \sigma_c$ by Lemma~\ref{lem.kernel}, we have $\Omega_0^2(\sigma_0) > 0$ on $[\sigma_L, \sigma_c)$ and $\Omega_0^2(\sigma_0) < 0$ on $(\sigma_c, \sigma_R]$.

For the crossing slope at $\sigma_c$, differentiating $\mathcal{L}(\sigma) v^{\mathrm{stat}}(\sigma) = 0$ with respect to $\sigma$ at $\sigma = \sigma_c$ yields $\mathcal{L}'(\sigma_c) v_0 = -\mathcal{L}(\sigma_c) \dot{v}^{\mathrm{stat}}$, where $v_0 = v^{\mathrm{stat}}(\sigma_c) \in \mathcal{D}$ and $\dot{v}^{\mathrm{stat}} = \partial_\sigma v^{\mathrm{stat}}|_{\sigma_c}$ grows asymptotically via $M''(\sigma_c) \neq 0$. Because the canonical momentum is $p_v = v' + Q v$ with $Q^T = -Q$, the exact Green bracket for any $u, w$ is
$$u^T p_w - p_u^T w = u^T (w' + Q w) - (u' + Q u)^T w = u^T w' - (u')^T w + 2 u^T Q w$$
(verified symbolically to zero residual in \texttt{code/derive\_puls\_coeffs.py}). Applying the Feynman-Hellmann identity on $\mathcal{D}$ and Green's identity on $[0, R]$ (where the origin boundary term vanishes by regularity $v_1 = O(r), v_2 = O(r^2)$) gives
$$\begin{aligned}
\frac{d\Omega_0^2}{d\sigma_0}(\sigma_c) \int_0^\infty H^2 \|v_0\|^2 \, dr
&= -\lim_{R \to \infty} \langle v_0, \mathcal{L}(\sigma_c) \dot{v}^{\mathrm{stat}} \rangle_{[0, R]} \\
&= \lim_{R \to \infty} \left[ v_0^T \dot{p}^{\mathrm{stat}} - p_0^T \dot{v}^{\mathrm{stat}} \right]_R \\
&= \lim_{R \to \infty} \left[ v_0^T (\dot{v}^{\mathrm{stat}})' - (v_0')^T \dot{v}^{\mathrm{stat}} + 2 v_0^T Q \dot{v}^{\mathrm{stat}} \right]_R.
\end{aligned}$$

To evaluate this limit with uniform remainder control and without differentiating asymptotic $O(\cdot)$ remainders, we obtain every derivative directly from the exact ODEs and backward integral representations on $[R^*, \infty)$. From exponential decay of $(\phi, \psi)$ and direct integration of \textup{(2.4)} and $\nu'(r)$, $m(r) = M + O(r^2 e^{-2 k_{\mathrm{dec}} r})$, $A(r) = (1 - 2M/r)^{-1} + O(r e^{-2 k_{\mathrm{dec}} r})$, $C(r) = C_\infty A(r) + O(r e^{-2 k_{\mathrm{dec}} r})$, and $q(r) = \omega_0(1 + 2M/r + O(r^{-2}))$, giving $p(r) = 2/r + 2M/r^2 + O(r^{-3})$ and $q_{\mathrm{bg}}(r) = \kappa^2 + 2M(1 - 2\omega_0^2)/r + 4M^2(1 - 3\omega_0^2)/r^2 + O(r^{-3})$. Because the fixed-width funnel \textup{(2.5)} alone does not shrink $\kappa_{\mathrm{lo}} - \kappa_{\mathrm{hi}}$ to zero, we derive the true asymptotic expansion of $\rho$ from the Riccati equation \textup{(2.7)} via backward remainder estimates: writing $\rho = -\kappa + y$, the funnel keeps $\rho(r) \le -k_{\mathrm{dec}} < 0$ and $y$ bounded, so $\mu_1(r) := \kappa - \rho(r) - p(r) \ge \kappa > 0$ for all $r \ge R_1$, and \textup{(2.7)} reads $y' - \mu_1(r) y = g_1(r) := \kappa p(r) + (q_{\mathrm{bg}}(r) - \kappa^2) = -2\kappa c_1/r + O(r^{-2})$ with $c_1 = -1 + M(2\omega_0^2 - 1)/\kappa$. Integrating backward against $\exp(-\int_r^s \mu_1(t)\,dt) \le e^{-\kappa(s - r)}$ yields $|y(r)| = |\int_r^\infty \exp(-\int_r^s \mu_1(t)\,dt) g_1(s)\,ds| = O(r^{-1})$. Iterating the same backward integral for $z_1 = y - c_1/r$ (whose residual is $g_2(r) = -2\kappa c_2/r^2 + O(r^{-3})$, where $c_2$ is the exact $O(r^{-2})$ Riccati balance constant) and then for $z_2 = z_1 - c_2/r^2$ (whose residual is $O(r^{-3})$) yields $\rho(r) = -\kappa + c_1/r + c_2/r^2 + O(r^{-3})$; substituting this algebraically into \textup{(2.7)} gives $\rho'(r) = -c_1/r^2 + O(r^{-3})$ without differentiating remainders. At $\sigma_c$ (where $M'(\sigma_c) = 0$), the ratio $f_1 = \partial_{\sigma_0}\phi / \phi$ has $f_1' = \rho_1$ satisfying $(E f_1')' = E F_1$ with $F_1 = q_1 - p_1 \rho = -2\omega_0 \omega_0'(1 + 4M/r) + O(r^{-2})$ and $\mu(r) = 2\kappa - 2(c_1 + 1)/r + O(r^{-2})$; applying the backward integral to $f_1' - \frac{\omega_0 \omega_0'}{\kappa} - \frac{c_f}{r}$ (where $c_f = \dot{c}_1 = M\omega_0\omega_0'(3 - 2\omega_0^2)/\kappa^3$) yields $f_1'(r) = \frac{\omega_0 \omega_0'}{\kappa} + \frac{c_f}{r} + O(r^{-2})$, and integrating $f_1'$ from $R^*$ to $r$ gives $f_1(r) = \frac{\omega_0 \omega_0'}{\kappa} r + c_f \ln r + L_0 + O(r^{-1})$. Substituting $(f_1, f_1')$ into the linearized mass ODE \textup{(2.4)} matches $m_1'(r)/\phi(r)^2$ algebraically through $O(r^3)$, $O(r^2 \ln r)$, and $O(r^2)$ with $O(r \ln r)$ remainder, and integrating against $\phi(s)^2$ from $r$ to $\infty$ yields $m_1(r)/\phi(r)^2$ explicitly through $O(r^3)$, $O(r^2 \ln r)$, and $O(r^2)$ with $O(r \ln r)$ remainder; dividing by $r$ in \textup{(5.1)} therefore gives $v_1/\phi$, $v_2/\phi$, and the ODE-derived $v_2'/\phi$ uniformly through $O(r^2)$, $O(r \ln r)$, and $O(r)$ with $O(\ln r)$ remainder. For $\dot{v}^{\mathrm{stat}}$, $\dot{v}_1$ and $\dot{v}_1'$ decay exponentially ($O(r e^{-\alpha r})$), while differentiating \textup{(5.1)} at $M'(\sigma_c) = 0$ gives $\dot{v}_2(r) = \frac{M''(\sigma_c)}{\omega_0 \sqrt{H_\infty}\,r\,\phi(r)}(1 - M/r + O(r^{-2}))$ and the exact ODE gives $\dot{v}_2'(r)/\dot{v}_2(r) = -1/r - \rho(r) + O(r^{-2})$ with zero differentiation of remainders. Symbolic verification in \texttt{code/derive\_puls\_coeffs.py} confirms that the ODE-derived $v_2'/\phi$ matches the leading terms through $O(r)$, that all $O(R^2)$ and $O(R\ln R)$ terms in $[v_2 (-1/R - \rho) - v_2' + 2 q v_1]_R / \phi(R)$ cancel identically, and that multiplying by $\dot{v}_2(R)\phi(R) = \frac{M''(\sigma_c)}{\omega_0 \sqrt{H_\infty}\,R}(1 + O(R^{-1}))$ yields
$$\left[ v_0^T (\dot{v}^{\mathrm{stat}})' - (v_0')^T \dot{v}^{\mathrm{stat}} + 2 v_0^T Q \dot{v}^{\mathrm{stat}} \right]_R = -\frac{M''(\sigma_c)\,\omega_0'(\sigma_c)}{H_\infty\,\omega_0(\sigma_c)} + O\!\left(\frac{\ln R}{R}\right),$$
which converges as $R \to \infty$ to $-M''(\sigma_c)\,\omega_0'(\sigma_c)/(H_\infty\,\omega_0(\sigma_c))$.
Because the turning-point interval certifier proves $M''(\sigma_0) \in [-7.0180, -0.8113] < 0$ and $\omega_0'(\sigma_0) \in [-0.4045, -0.4036] < 0$ across all 80 subintervals while $H_\infty > 0$, $\omega_0(\sigma_c) > 0$, and $\int_0^\infty H^2 \|v_0\|^2\,dr > 0$ (since $\omega_0'(\sigma_c) \neq 0$ ensures $v_0 \not\equiv 0$), we conclude $\frac{d\Omega_0^2}{d\sigma_0}(\sigma_c) < 0$.
\end{proof}
```

Figure 3 summarizes the 40-subinterval spectral isolation band $(-1/500, +1/500)$ across $[\sigma_L, \sigma_R]$ together with the emergence of the certified super-Kaup conjugate point $r_z(\sigma_0)$.

![Shifted-eigenvalue spectral isolation on $\lbrack \sigma_L, \sigma_R \rbrack$ and super-Kaup conjugate-point emergence. In panel (a), 40 contiguous MVT subintervals certify $N_{<-1/500}=0$ and $N_{<+1/500}=1$, trapping the unique simple eigenvalue $\Omega_0^2(\sigma_0)$ (blue illustrative curve) as it crosses zero transversely at $\sigma_c$. Panel (b) plots the certified conjugate points $r_z(\sigma_0)$ for $\sigma_0 > \sigma_c$ alongside the shifted $\Lambda=+1/500$ conjugate-point interval across the narrow Kaup window $\lbrack \sigma_L, \sigma_R \rbrack$.](figures/fig3_spectral_crossing.pdf)

<!-- audio-description
Two-panel figure across the Kaup region. Panel (a) displays the spectral isolation band across 40 contiguous MVT subintervals of [0.271038, 0.271078]: a green lower region shows N_{<-1/500}=0, an orange upper region marks the continuous essential/higher bound Lambda > +1/500, and a smooth decreasing blue illustrative curve passes transversely from above zero on the left to below zero on the right, crossing zero inside a red box labeling sigma_c in (sigma_L, sigma_R). Panel (b) plots conjugate-point radii r_z(sigma_0) decreasing monotonically from r_z = 14.50 at sigma_0 = 0.272 through 9.39 at 0.300 to 7.14 at 0.350, alongside an amber vertical interval bar on the narrow Kaup window [0.271038, 0.271078] at r_z in [9.56250, 9.71875] for the Lambda=+1/500 shifted problem.
-->

With opposite mass-slope signs, uniform spectral isolation, $H^1$ kernel equivalence, and a negative crossing slope established on the Kaup window, the global stability transition reduces to assembling the certified enclosures across each segment of $(0, 0.400]$.

# Certified Quantitative Results {#sec.results}

Table 1 records the seven individual point certifications straddling $\sigma_c \in (0.271038, 0.271078)$ (with matching radii $R^* \in [16, 22]$ and Riccati margins $\lambda_{\min}(R{+}K) \ge 0.0012$, $\lambda_{\min}(M_{\mathrm{tail}}) \ge 0.00060$ across all seven amplitudes). All decimal endpoints are produced by exact multi-precision outward conversion (independent of `printf` rounding), the conjugate-point brackets are exact $1/32$ dyadic grid intervals, and exact IEEE-754 `%a` hexadecimal endpoints for every entry are archived in `results/results_cert.txt`.

```{=latex}
\begingroup\footnotesize
```

| $\sigma_0$ | $N_{<0}$ | ADM mass $M$ | Physical frequency $\omega_0$ | Conjugate point $r_z$ |
|:--------|:-------:|:---------------------------------------|:-----------------------------------|:---------------------------|
| 0.200 | 0 | $[0.620882222,0.620882446]$ | $[0.88420511,0.88420514]$ | none |
| 0.250 | 0 | $[0.632078206,0.632078360]$ | $[0.86176966,0.86176968]$ | none |
| 0.270 | 0 | $[0.632998582,0.632998662]$ | $[0.85347656,0.85347658]$ | none |
| 0.271 | 0 | $[0.633000788,0.633000866]$ | $[0.85307201,0.85307202]$ | none |
| 0.272 | 1 | $[0.632999057,0.632999132]$ | $[0.85266841,0.85266843]$ | $[14.46875,14.53125]$ |
| 0.300 | 1 | $[0.631468526,0.631468713]$ | $[0.84175546,0.84175549]$ | $[9.37500,9.40625]$ |
| 0.350 | 1 | $[0.622867046,0.622867410]$ | $[0.82411629,0.82411634]$ | $[7.12500,7.15625]$ |

: Certified ground-state backgrounds and exact radial Morse indices at seven central amplitudes straddling $\sigma_c$ (outward-rounded decimals; exact $1/32$ dyadic grid $r_z$ endpoints; exact `%a` hex enclosures in `results/results_cert.txt`).

```{=latex}
\endgroup
```

Notice that $\sigma_0 = 0.271$ lies roughly $5.8 \times 10^{-5}$ below $\sigma_c$ with zero unstable modes, whereas $\sigma_0 = 0.272$ lies roughly $9.4 \times 10^{-4}$ above $\sigma_c$ with one unstable mode whose conjugate point enters at the exact dyadic interval $r_z \in [14.46875, 14.53125]$ (`[0x1.cfp+3, 0x1.d1p+3]`).

Across the Kaup turning-point window $[\sigma_L, \sigma_R] = [0.271038, 0.271078]$, the turning-point interval certifier proves the opposite endpoint derivatives $M'(\sigma_L) \in [+3.299166 \times 10^{-5}, +1.394004 \times 10^{-4}]$ and $M'(\sigma_R) \in [-1.240028 \times 10^{-4}, -1.844520 \times 10^{-5}]$, the 80-subinterval concave enclosure $M''(\sigma_0) \in [-7.0180, -0.8113] < 0$, the frequency slope $\omega_0'(\sigma_0) \in [-0.4045, -0.4036] < 0$, $\phi_{\tilde{\omega}}$ non-decay on all 80 subintervals, and the concave Kaup mass bound
$$M_{\max} = M(\sigma_c) \in [0.633000847,\; 0.633000875],$$
computed via the endpoint concavity estimate
$$\max\!\left(M(\sigma_L),\, M(\sigma_R)\right) \le M(\sigma_c) \le \min\!\left(M(\sigma_L) + \frac{M'(\sigma_L)^2}{2 c},\; M(\sigma_R) + \frac{M'(\sigma_R)^2}{2 c}\right),$$
where $c = \inf(-M'') \ge 0.8113$. Simultaneously, the 40-subinterval shifted cover at $R^* = 18$ with exact rational thresholds $\Lambda = \pm 1/500$ certifies $N_{<-1/500} = 0$ ($\min \lambda_{\min}(R+K) \ge 0.0248$, $\min \lambda_{\min}(M_{\mathrm{tail}}) \ge 0.00642$) and $N_{<+1/500} = 1$ ($\min \lambda_{\min}(R+K) \ge 0.0022$, $\min \lambda_{\min}(M_{\mathrm{tail}}) \ge 0.00187$, $r_z \in [9.56250, 9.71875]$), strictly excluding both endpoints $\pm 1/500$ from $\mathrm{spec}(\mathcal{L}(\sigma_0))$. Section [2c] of `results/results_cert.txt` further certifies overlapping-bracket continuation across $R^* = 18, 19, 22$ and all 79 internal slice boundaries.

Table 2 summarizes the continuous global branch partition certified across all sub-Kaup, Kaup-window, and super-Kaup segments, with exact rational endpoint matching at $0.271038 = 271038/10^6$ and $0.271078 = 271078/10^6$ and explicit Kaup-to-rescaled branch identity bridges at $\sigma_L$, $\sigma_R$, and all seven Table-1 amplitudes.

```{=latex}
\begingroup\footnotesize
```

| Segment | Interval | Modes | Tasks | Leaves | Min $R{+}K$ | Min tail |
|:-------------------------|:------------------------|:---------:|--------:|---------:|------------:|------------:|
| Sub-Kaup ($\varepsilon \ge 0$) | $[0.000000,0.271038]$ | 0 | 74 | 1,893 | $\ge 0.0158$ | $\ge 0.00391$ |
| Kaup window | $[0.271038,0.271078]$ | 0 to 1 | 80+40 | 120 | $\ge 0.0022$ | $\ge 0.00187$ |
| Super-Kaup | $[0.271078,0.400000]$ | 1 | 38 | 1,511 | $\ge 0.2397$ | $\ge 0.04527$ |

: Global zero-gap partition of the ground-state mini-boson star branch on $[0, 0.400]$ (outward-rounded decimal lower bounds; exact `%a` hex values in `results/`).

```{=latex}
\endgroup
```

With the certified bounds and branch-identity bridges verified across all three segments of $(0, 0.400]$, the proofs of the three main theorems follow immediately.

```{=latex}
\begin{proof}[Proof of Theorem~\ref{thm.kaup}]
Combining the turning-point derivative, overlapping-bracket continuation ($R^* = 18, 19, 22$), and shifted spectral bounds summarized in Section~\ref{sec.results} with Lemma~\ref{lem.shoot} and the Section~\ref{sec.puls} finite-interval exhaustion and Riccati obstruction establishes a uniquely identified real-analytic ($C^2$) branch along $[\sigma_L, \sigma_R]$, opposite-sign slopes $M'(\sigma_L) > 0$ and $M'(\sigma_R) < 0$, uniform strict concavity $M''(\sigma_0) < 0$, and $\omega_0'(\sigma_0) < 0$. By Rolle's theorem and monotonicity of $M'$, $\sigma_c \in (\sigma_L, \sigma_R)$ is unique and satisfies the concave enclosure for $M_{\max}$. Shifted Pl\"ucker-Riccati certification at the exact rational thresholds $\Lambda = \pm 1/500$ yields $N_{<-1/500} = 0$ and $N_{<+1/500} = 1$ uniformly on $[\sigma_L, \sigma_R]$ with $\pm 1/500 \notin \mathrm{spec}(\mathcal{L}(\sigma_0))$, and Lemmas~\ref{lem.stat}, \ref{lem.kernel}, and \ref{lem.slope} establish the kernel equivalence $0 \in \mathrm{spec}(\mathcal{L}(\sigma_0)) \iff M'(\sigma_0) = 0$ together with the transverse crossing slope at $\sigma_c$.
\end{proof}

\begin{proof}[Proof of Theorem~\ref{thm.sub}]
Across all 74 sub-Kaup tasks (1,893 leaves) covering $[0, \sigma_L]$ with exact rational matching at $\sigma_L = 0.271038$, the rescaled conformal interval certificate verifies the finite-prefix first-exit shooting dichotomy of Section~\ref{sec.branch}, rescaled non-decay of $f_\gamma$ on every leaf, internal seam gluing, canonical $X_{\mathrm{can}} = 7.5$ inter-task bridges, the Kaup-to-rescaled bridge at $\sigma_L$, positive origin non-degeneracy $\det \hat{U}/x^3 > 0$, positive Pl\"ucker-Riccati gluing $\hat{R} + \hat{K} \succ 0$, and strict Riccati tail coercivity $\hat{M}_{\mathrm{tail}} \succ 0$. For every $\sigma_0 = \varepsilon \in (0, \sigma_L]$, $\hat{B}_H = \mathrm{diag}(1, \varepsilon) \succ 0$ is strictly positive definite inside this certified open enclosure, giving $N_{<0}(\sigma_0) = 0$ along the uniquely continued branch. On $(\sigma_L, \sigma_c)$, Theorem~\ref{thm.kaup} gives $\Omega_0^2(\sigma_0) > 0$ with $N_{<-1/500} = 0$, hence $N_{<0}(\sigma_0) = 0$.
\end{proof}

\begin{proof}[Proof of Theorem~\ref{thm.sup}]
On $(\sigma_c, \sigma_R]$, Theorem~\ref{thm.kaup} establishes $\Omega_0^2(\sigma_0) < 0$ while $\Omega_1^2(\sigma_0) > +1/500 > 0$, so $N_{<0}(\sigma_0) = 1$. Across all 38 super-Kaup tasks (1,511 leaves) covering $[\sigma_R, 0.400]$ with exact rational matching and Kaup-to-rescaled bridging at $\sigma_R = 0.271078$, the rescaled conformal interval certificate establishes branch uniqueness and continuation via $f_\gamma$ non-decay, seam gluing, and canonical bridges, one simple zero of $\det \hat{U}(x)$ at the finite conjugate point $x_z$, and strict Riccati positivity $\hat{R}(X^*) + \hat{K}(X^*) \succ 0$ and $\hat{M}_{\mathrm{tail}} \succ 0$, proving $N_{<0}(\sigma_0) = 1$ throughout $(\sigma_c, 0.400]$.
\end{proof}
```

# Concluding remarks {#sec.concluding}

We have established the first rigorous global proof, to our knowledge, of the radial linear stability transition of four-dimensional Einstein-Klein-Gordon mini-boson stars across the Kaup turning point. On the entire sub-Kaup branch $\sigma_0 \in (0, \sigma_c)$ down to the Newtonian limit, the linearized radial pulsation operator has Morse index zero; across the Kaup window $[\sigma_L, \sigma_R] = [0.271038, 0.271078]$, the ADM mass has a unique simple maximum $M_{\max} \in [0.633000847, 0.633000875]$ at $\sigma_c$, and the isolated ground eigenvalue $\Omega_0^2(\sigma_0)$ crosses zero transversely with negative slope; and on the super-Kaup segment $(\sigma_c, 0.400]$, the operator has exact Morse index one.

The mechanism covering $(0, 0.400]$ without gaps is twofold. First, the conformal symplectic shear and scaling eliminate all $O(1/\varepsilon)$ coordinate singularities in the small-amplitude limit $\varepsilon = \sigma_0 \to 0^+$, transforming the pulsation equations into a polynomial-in-$\varepsilon$ system whose Riccati tail trap remains strictly coercive on closed intervals containing $\varepsilon = 0$, while leaf-wise $f_\gamma$ non-decay, internal seam gluing, and canonical bridges continue one unique funnel-resident real-analytic branch across all 112 tasks. Second, within the Kaup window, the combination of exact rational shifted-eigenvalue Morse counts ($N_{<-1/500} = 0$ and $N_{<+1/500} = 1$ with $\pm 1/500 \notin \mathrm{spec}(\mathcal{L})$), certified non-decay of $\phi_{\tilde{\omega}}$, the explicit real-analytic decaying-tail matching map, and the $2 M'/r$ ADM metric-variation asymptotics pins the unique zero crossing to $M'(\sigma_0) = 0$ and gives its sign via the exact turning-point boundary Wronskian.

Compared with the classical numerical and variational stability picture of Kaup [Kau68], Gleiser [Gle88], Gleiser and Watkins [GW89], Lee and Pang [LP89], and Seidel and Suen [SS90], and building on the shooting existence theorem of Bizoń and Wasserman [BW00] and the radial pulsation formulation of Kain [Kai21], these results close the ground-state stability transition without ad hoc exterior truncation or asymptotic matching gaps. They also certify the ground-state mini-boson star entry in the three-digit critical table of Santos, Benone, and Herdeiro [SBH24] to seven-digit accuracy in $M_{\max}$.

Two scope boundaries apply to these results. First, Theorems 1.1, 1.2, and 1.3 govern linearized spherically symmetric ($\ell = 0$) radial perturbations of the ground-state branch (reconstructing regular, exponentially decaying physical solutions of the linearized 4D Einstein-Klein-Gordon system); non-radial ($\ell \ge 1$) modes and nonlinear orbital or asymptotic stability are not treated. Second, the super-Kaup branch is certified up to $\sigma_0 = 0.400$, well past the Kaup peak $\sigma_c \approx 0.271058$, and our uniqueness and real-analytic ($C^2$) continuation guarantees apply specifically to funnel-resident positive exponentially decaying solutions inside the certified frequency brackets and exterior funnels across $(0, 0.400]$ (first-exit shooting alone does not rule out hypothetical non-resident positive decaying shots outside those funnels).

# Code and data {#sec.code}

The code and data are archived at https://github.com/mik-tf/mini-boson-star-kaup (DOI: 10.5281/zenodo.25620866). Verification rests on first-principles symbolic computer algebra, strict IEEE-754 binary64 C99 interval arithmetic, UndefinedBehaviorSanitizer checks, and built-in negative control checks.

The symbolic verification script `code/derive_puls_coeffs.py` (SymPy) starts directly from the four-dimensional spherically symmetric metric, Christoffel symbols, Ricci, Einstein, and stress-energy tensors, and covariant Klein-Gordon operator, and verifies all 85 background, linearization, Green-bracket, dispersion, Plücker, conformal-rescaling, CARE, static-tangent, and turning-point Wronskian identities with exact zero symbolic residual (`results/derive_puls_coeffs.txt`). Both C99 interval certifiers (`code/mbs_kaup_cert.c` and `code/mbs_branch_cert.c`) are compiled with `gcc` using strict IEEE-754 binary64 flags:
```bash
-std=c99 -Wall -Wextra -Werror -ffp-contract=off \
  -frounding-math -fno-fast-math -mno-fma -fno-builtin
```
Directed rounding uses explicit x86_64 MXCSR upward rounding (`RC=+inf`) with flush-to-zero and denormals-are-zero explicitly cleared (`FTZ=0, DAZ=0`), intervals stored as `[-n, h]`, full interval arithmetic for all lower denominators, reciprocals, and barriers, retained midpoint deviations on shifted leaf brackets, and exact multi-precision outward decimal conversion alongside IEEE-754 `%a` hexadecimal endpoints (never relying on MXCSR alone for `printf` rounding). Disassembly (`objdump -d`) and dynamic-link inspection (`ldd`) confirm zero FMA, zero hardware square-root, zero x87 instructions, and zero `libm` dependency across all four `-O0` and `-O2` binaries (with tool outputs captured under `set -euo pipefail` so disassembly or linkage failures cannot be suppressed), and UndefinedBehaviorSanitizer (`-fsanitize=undefined -fno-sanitize-recover=all`) reports zero runtime diagnostics along all executed paths of the certified Kaup and 8-shard branch runs (a dynamic check on executed paths rather than a static proof over unexecuted failure branches), while producing byte-identical outputs to `-O0` and `-O2`. Both `mbs_kaup_cert` and 8-shard `mbs_branch_cert` (112 tasks, 3,404 leaves) produce byte-identical outputs across `-O0`, `-O2`, and UBSan, with 9/9 machine-checked `[BRIDGE-EXPORT]` == `[BRIDGE-IMPORT]` source-funnel transfers, recorded in `results/results_cert.txt`, `results/results_branch_cert.txt`, `results/results_branch_spot.txt`, and `results/audit_cert.txt` with SHA-256 digests in `SHA256SUMS`. Eleven built-in negative control checks across both certifiers verify rejection of wrong mode counts, corrupted Riccati tail witnesses, shifted frequency brackets, and broken self-adjointness.

To run the fast verification suite (85 symbolic identities, fresh-directory `-O0`/`-O2`/UBSan compilation, 4-binary machine-code audit, full `mbs_kaup_cert` at `-O0 == -O2 == UBSan`, 9/9 bridge export/import cross-check, Newtonian shard 0/112 at `-O0 == -O2 == UBSan`, and `-O2` turning-point-endpoint spot shards 73/112 and 74/112) or the full 8-shard `-O0 == -O2 == UBSan` 112-task reproduction:
```bash
bash code/replay.sh
bash code/run_cert.sh
```
The figure script `figures/make_figures.py` reads the certified text outputs to produce all manuscript figures.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Piotr Bizoń and Arthur Wasserman, whose shooting existence proof in *On existence of mini-boson stars* [BW00], together with Ben Kain's radial pulsation formulation in *Boson stars and their radial oscillations* [Kai21], provides the analytical foundation on which this work builds.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, figures, literature search and drafting.

# References {#sec.references .unnumbered}

**[BW00]** P. Bizoń and A. Wasserman, *On existence of mini-boson stars*, Commun. Math. Phys. **215** (2000), 357-373, doi:10.1007/s002200000307, arXiv:gr-qc/0002034.

**[CRS23]** E. Chávez Nambo, A. A. Roque, and O. Sarbach, *Are nonrelativistic ground state $\ell$-boson stars only stable for $\ell = 0$ and $\ell = 1$?*, Phys. Rev. D **108** (2023), 124065, doi:10.1103/PhysRevD.108.124065, arXiv:2310.18405.

**[CDRS24]** E. Chávez Nambo, A. Diez-Tejedor, A. A. Roque, and O. Sarbach, *Linear stability of nonrelativistic self-interacting boson stars*, Phys. Rev. D **109** (2024), 104011, doi:10.1103/PhysRevD.109.104011, arXiv:2402.07998.

**[Fra24]** E. Franzin, *Mini boson stars in higher dimensions are radially unstable*, arXiv:2408.07651 (2024).

**[Gle88]** M. Gleiser, *Stability of boson stars*, Phys. Rev. D **38** (1988), 2376-2385, doi:10.1103/PhysRevD.38.2376.

**[GW89]** M. Gleiser and R. Watkins, *Gravitational stability of scalar matter*, Nucl. Phys. B **319** (1989), 733-746, doi:10.1016/0550-3213(89)90627-5.

**[Kai21]** B. Kain, *Boson stars and their radial oscillations*, Phys. Rev. D **103** (2021), 123003, doi:10.1103/PhysRevD.103.123003, arXiv:2106.01740.

**[Kau68]** D. J. Kaup, *Klein-Gordon Geon*, Phys. Rev. **172** (1968), 1331-1342, doi:10.1103/PhysRev.172.1331.

**[LP89]** T. D. Lee and Y. Pang, *Stability of mini-boson stars*, Nucl. Phys. B **315** (1989), 477-516, doi:10.1016/0550-3213(89)90365-9.

**[Loh87]** R. J. Lohner, *Enclosing the solutions of ordinary initial and boundary value problems*, in E. Kaucher, U. Kulisch, and Ch. Ullrich (eds.), *Computer Arithmetic: Scientific Computation and Programming Languages*, B. G. Teubner, Stuttgart, 1987, 255-286.

**[SBH24]** N. M. Santos, C. L. Benone, and C. A. R. Herdeiro, *Radial stability of spherical bosonic stars and critical points*, arXiv:2404.07257 (2024).

**[SS90]** E. Seidel and W. Suen, *Dynamical evolution of boson stars: Perturbing the ground state*, Phys. Rev. D **42** (1990), 384-403, doi:10.1103/PhysRevD.42.384.

**[Waz47]** T. Ważewski, *Sur un principe topologique de l'examen de l'allure asymptotique des intégrales des équations différentielles ordinaires*, Ann. Soc. Polon. Math. **20** (1947), 279-313.
