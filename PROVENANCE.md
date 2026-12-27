# Provenance

Paper: "Radial stability of four-dimensional mini-boson stars across the Kaup mass", author Michaël Perreault. Dates are local time (UTC-5). Commits are those of the research repository.

## Timeline

| Date | Step | Commit |
|---|---|---|
| 2026-12-23 | Day 1-2 initial kill test: certified background shooting, 5-component Plücker frame, Riccati tail trap at seven central amplitudes, and 80-subinterval MVT cover of the Kaup turning point. | `4943100c` |
| 2026-12-24 | Conformal symplectic rescaling down to the Newtonian limit (`mbs_branch_cert.c`, 112 tasks, 3,404 leaves), shifted-eigenvalue spectral isolation on `[0.271038, 0.271078]`, and 72-identity symbolic verification (`derive_puls_coeffs.py`). | `a9f8b13f` |
| 2026-12-24 | Paper manuscript, companion introduction, publication figures, literature/news/bibliography checks, explicit $H^1$ kernel lemma, and verification suite packaging. | the commits that add this folder |
| 2026-12-26 | Version 1.1 audit repair: finite-prefix first-exit shooting, explicit real-analytic decaying-tail matching map, overlapping-bracket continuation (`R*=18, 19, 22`, internal seams, canonical `X_can=7.5`, and Kaup-to-rescaled bridges), interval denominators and retained shift deviations, multi-precision outward decimal and `%a` hex endpoints, exact `+/- 1/500` thresholds, first-principles 85-identity tensor CAS derivation, `+2 u^T Q w` Green bracket with ODE-derived remainders, finite-interval exhaustion, and UBSan (`-O0 == -O2 == UBSan`) verification. | v1.1 local repair commit |

Working records (literature, news, Zulip, and bibliography checks, along with archived earlier audit records) are kept in the research repository outside the public release file list. The certified program outputs and SHA-256 checksums are in `results/` and `SHA256SUMS`.

## Authorship

- Named author: Michaël Perreault, ORCID 0009-0003-0017-7658.
- AI tools were used under the author's direction, as described in the paper (`Claude (Anthropic)`, `Gemini (Google)`, and `Grok (xAI)`). None of them is a named author.
- Any independent review or gate assessment files in the research repository were written by AI sessions and do not constitute external human peer review.
- Prior work by others is cited in the paper.
