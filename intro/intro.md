---
title: "When does a self-gravitating quantum cloud tip over? An introduction to mini-boson star stability"
description: "A plain-language companion introduction to Radial stability of four-dimensional mini-boson stars across the Kaup mass."
author: "Michaël Perreault"
date: "2026-12-26"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "When does a boson star tip over?"
header-includes:
  - \usepackage{float}
  - \floatplacement{figure}{H}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** A self-gravitating cloud of massive quantum particles can hold itself up against gravity by wave pressure, forming a smooth compact star with no hard surface and no event horizon. As more particles are squeezed into the core, the star's total mass climbs to a peak, the Kaup mass, and then begins to fall. Across the ground-state family of spherically symmetric mini-boson stars up to central field amplitude $\sigma_0 = 0.400$, crossing that peak switches linearized spherically symmetric ($\ell = 0$) perturbations from linear radial stability to radial linear instability: for every $\sigma_0$ below the Kaup peak down to the Newtonian limit, all radial linear modes remain bounded and oscillatory, whereas above the peak up to $\sigma_0 = 0.400$ a single unstable linear radial mode grows exponentially. Proving this stability switch cleanly with no excluded gaps on $(0, 0.400]$ requires turning the coupled gravity-matter pulsation equations into a symmetric spectral problem and certifying every slice of the branch in directed-rounding interval arithmetic. It accompanies the research paper *Radial stability of four-dimensional mini-boson stars across the Kaup mass*.

**Keywords.** boson stars; Kaup mass; gravitational stability; Einstein-Klein-Gordon equations; Sturm-Liouville theory; interval arithmetic; computer-assisted proof.

*Version 1.1, 2026-12-26. DOI: [10.5281/zenodo.25620866](https://doi.org/10.5281/zenodo.25620866). This text is licensed under CC BY 4.0.*

# Clouds held together by gravity {#sec.clouds}

Stars made of ordinary matter hold themselves up against gravity with thermal pressure or degenerate electron pressure. A *mini-boson star* is a theoretical compact object made instead from a massive complex scalar field, a cloud of identical spin-zero bosons governed by the coupled Einstein and Klein-Gordon equations [Kau68]. Because quantum wave mechanics resists squeezing a cloud into too small a volume, wave dispersion balances gravitational attraction to form a smooth, horizonless ball whose density peaks at the center and fades exponentially outward.

Every ground-state mini-boson star is determined by a single number: the central field amplitude $\sigma_0$. When $\sigma_0$ is tiny, the star is wide, dilute, and nearly Newtonian; as $\sigma_0$ increases, gravity pulls the cloud tighter and the total mass $M(\sigma_0)$ rises. Yet general relativity sets a limit. At a critical central amplitude $\sigma_c \approx 0.271$, the total mass reaches a maximum, $M_{\max} \approx 0.633$ in natural units, called the *Kaup mass*. Beyond $\sigma_c$, squeezing the center harder actually produces a lighter star.

![Illustrative radial field profiles $\sigma(r)$ (panel a) and the ground-state mass curve $M(\sigma_0)$ across the Kaup crest (panel b). Below $\sigma_c \approx 0.271$ all linearized radial modes oscillate without growth; past the peak up to $\sigma_0 = 0.400$ a single linear radial mode grows exponentially.](figures/fig1_cloud_tipping.pdf)

<!-- audio-description
Two-panel explanatory figure. Panel (a) shows three decaying radial field profiles sigma(r): a wide low-amplitude curve starting at 0.08 in blue, a medium-width critical Kaup curve starting at 0.271 in dashed amber, and a narrow tall over-compressed curve starting at 0.38 in red. Panel (b) shows ADM mass M(sigma_0) rising across a blue-shaded sub-Kaup branch (0 growing linear modes, oscillatory) to the Kaup mass peak M_max = 0.633, then falling into a red-shaded super-Kaup branch (1 growing linear mode above sigma_c up to 0.400).
-->

Figure 1 shows both effects side by side. On the left, raising the central amplitude pulls the cloud inward into a narrower peak. On the right, the mass climbs smoothly to the Kaup crest and then turns downward.

# Why the peak is a tipping point {#sec.tipping}

Physicists long expected that the Kaup peak separates stable stars from unstable ones. Gleiser and Watkins [GW89] computed radial oscillation frequencies numerically and saw the fundamental squared frequency $\Omega_0^2$ pass through zero near $M_{\max}$; Lee and Pang [LP89] gave a variational turning-point argument; and Seidel and Suen [SS90] watched numerical evolutions oscillate below $M_{\max}$ and collapse or migrate above it.

Still, a numerical curve and a heuristic argument leave three gaps if one wants a theorem:

1. **The whole branch down to zero amplitude.** Near $\sigma_0 = 0$, a star's radius grows like $\sigma_0^{-1/2}$, so ordinary numerical integration breaks down before reaching the Newtonian regime.
2. **Inside the crest itself.** Knowing that the mode count is $0$ at $\sigma_0 = 0.271$ and $1$ at $\sigma_0 = 0.272$ does not rule out two eigenvalues crossing in opposite directions inside the gap between them.
3. **Why $M' = 0$ is the only zero mode.** One has to prove rigorously that a static perturbation along the star family can be square-integrable only when the mass derivative $dM/d\sigma_0$ vanishes, rather than merely checking that it solves the differential equation locally.

As of our December 2026 search across arXiv, OpenAlex, Crossref, Zenodo, GitHub, and a static Lean Zulip archive up to 25 October 2026, no analytical proof existed in four dimensions: Bizoń and Wasserman [BW00] proved existence of the equilibrium profiles without stability, and Santos, Benone, and Herdeiro [SBH24] showed that mass extrema do not always trigger a stability switch in general models. Closing all three gaps therefore required a unified mathematical and computational proof.

# How the proof closes every gap {#sec.method}

The accompanying research paper resolves the ground-state branch $\sigma_0 \in (0, 0.400]$ for linearized spherically symmetric ($\ell = 0$) perturbations in three coordinated pieces, with zero excluded gaps.

First, we rewrite the linearized radial oscillation equations, starting from Kain's formulation [Kai21], as a symmetric $2 \times 2$ Sturm-Liouville eigenvalue problem. In this symmetric form, every squared oscillation frequency $\Omega^2$ is real, and the number of unstable radial modes ($\Omega^2 < 0$) equals the number of radial points where a $2 \times 2$ matrix built from two independent radial oscillation solutions becomes singular (its determinant hits zero). To avoid numerical cancellation when integrating outward, we evolve pair-determinant coordinates built from those two solutions so that exponentially growing components cancel algebraically, and we seal off the infinite exterior $r \ge R^*$ using explicit exponential-decay barrier bounds.

Second, to reach all the way down to $\sigma_0 \to 0^+$, we rescale the radial coordinate to $x = \sqrt{\sigma_0}\,r$ and apply an exact coordinate and variable transformation that preserves oscillation zero crossings while factoring out every $1/\sigma_0$ singularity identically. A deterministic interval verifier checks 74 sub-Kaup segments (subdivided adaptively into 1,893 smaller interval pieces until each piece passes) from $\sigma_0 = 0$ up to $\sigma_L = 0.271038$ with zero unstable radial modes, and 38 super-Kaup segments (subdivided into 1,511 interval pieces) from $\sigma_R = 0.271078$ up to $0.400$ with one unstable radial mode.

Third, across the narrow window $[\sigma_L, \sigma_R] = [0.271038, 0.271078]$ containing the peak, we verify that the mass curve is strictly concave ($M'' < 0$, pinning $M_{\max} \in [0.633000847, 0.633000875]$), show that changing the trial frequency at fixed central amplitude never produces a decaying exterior tail, prove that the slow $2M'/r$ falloff of the perturbed gravitational metric prevents any star with nonzero mass slope $M' = dM/d\sigma_0$ from having finite total oscillation energy (square-integrable amplitude over all space), and verify on 40 contiguous subintervals at the exact rational thresholds $\pm 1/500$ that zero eigenvalues lie below $-1/500$ and exactly one lies below $+1/500$ with both endpoints strictly excluded from the spectrum. Thus one simple eigenvalue $\Omega_0^2(\sigma_0)$ crosses zero transversely at $\sigma_c$, and the rest of the spectrum lies strictly above $+1/500$.

# Trusting the verification {#sec.trust}

Every algebraic identity behind the four-dimensional covariant field equations, the oscillation operator, the pair-determinant evolution equations, the small-amplitude rescaling, and the turning-point slope formula is checked symbolically from first principles with exact zero residual across 85 symbolic tests. Both interval verification programs use strict upward rounding in standard double precision with no external math library calls, verified byte-identically at `-O0`, `-O2`, and under UndefinedBehaviorSanitizer, and built-in negative-control checks confirm that invalid mode counts, corrupted exterior-tail bounds, shifted frequency brackets, and broken symmetry are rejected.

# Acknowledgements {#sec.ack .unnumbered}

We are grateful to Piotr Bizoń and Arthur Wasserman, whose existence proof in *On existence of mini-boson stars* [BW00], together with Ben Kain's radial pulsation formulation in *Boson stars and their radial oscillations* [Kai21], provides the analytical foundation on which this work builds.

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic), Gemini (Google) and Grok (xAI) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {#sec.read .unnumbered}

The full argument, including every lemma, symbolic derivation, interval enclosure, and reproducibility command, is given in the accompanying research paper *Radial stability of four-dimensional mini-boson stars across the Kaup mass*.

# References {#sec.refs .unnumbered}

**[BW00]** P. Bizoń and A. Wasserman, *On existence of mini-boson stars*, Commun. Math. Phys. **215** (2000), 357-373, doi:10.1007/s002200000307, arXiv:gr-qc/0002034.

**[GW89]** M. Gleiser and R. Watkins, *Gravitational stability of scalar matter*, Nucl. Phys. B **319** (1989), 733-746, doi:10.1016/0550-3213(89)90627-5.

**[Kai21]** B. Kain, *Boson stars and their radial oscillations*, Phys. Rev. D **103** (2021), 123003, doi:10.1103/PhysRevD.103.123003, arXiv:2106.01740.

**[Kau68]** D. J. Kaup, *Klein-Gordon Geon*, Phys. Rev. **172** (1968), 1331-1342, doi:10.1103/PhysRev.172.1331.

**[LP89]** T. D. Lee and Y. Pang, *Stability of mini-boson stars*, Nucl. Phys. B **315** (1989), 477-516, doi:10.1016/0550-3213(89)90365-9.

**[SBH24]** N. M. Santos, C. L. Benone, and C. A. R. Herdeiro, *Radial stability of spherical bosonic stars and critical points*, arXiv:2404.07257 (2024).

**[SS90]** E. Seidel and W. Suen, *Dynamical evolution of boson stars: Perturbing the ground state*, Phys. Rev. D **42** (1990), 384-403, doi:10.1103/PhysRevD.42.384.
