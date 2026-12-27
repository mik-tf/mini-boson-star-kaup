# Radial stability of four-dimensional mini-boson stars across the Kaup mass

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.1, 2026-12-26.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25620866.svg)](https://doi.org/10.5281/zenodo.25620866)

A computer-assisted proof that the ground-state family of four-dimensional spherically symmetric mini-boson stars transitions from radial linear stability to a single unstable mode across the Kaup mass maximum, with zero gap on central amplitudes `(0, 0.400]`.

## Main results

- **Sub-Kaup branch `(0, sigma_c)` (Theorem 1.1):** For every real central scalar amplitude in `(0, sigma_c)` down to the Newtonian limit, there is a unique funnel-resident ground-state mini-boson star in the certified frequency bracket and exterior funnel (continued across all overlapping brackets and funnels as one real-analytic branch), and its linearized radial pulsation operator has exact Morse index `N_{<0} = 0`.
- **Unique simple Kaup turning point (Theorem 1.2):** On `[0.271038, 0.271078]`, `M''(sigma_0) < 0` everywhere, yielding a unique simple maximum `M_max in [0.633000847, 0.633000875]` at `sigma_c`. Shifted Morse-index certification at the exact rational thresholds `Lambda = +/- 1/500` (`N_{<-1/500} = 0`, `N_{<+1/500} = 1`, with both endpoints strictly excluded from the spectrum) isolates a unique simple ground eigenvalue crossing zero transversely at `sigma_c`.
- **Super-Kaup branch `(sigma_c, 0.400]` (Theorem 1.3):** Every configuration in `(sigma_c, 0.400]` has exact Morse index `N_{<0} = 1`.

## Contents

- `mini-boson-star-kaup.pdf` and `paper.md`: the research manuscript.
- `intro/`: a plain-language companion introduction and figure.
- `figures/`: the manuscript figures and `make_figures.py`.
- `code/`: SymPy symbolic verification (`derive_puls_coeffs.py`), C99 interval certifiers (`mbs_kaup_cert.c`, `mbs_branch_cert.c`), `replay.sh`, and `run_cert.sh`.
- `results/`: certified outputs, symbolic log, and machine-code audit.
- `SHA256SUMS`: SHA-256 checksums covering verification scripts and certified outputs.
- `PROVENANCE.md`: timeline and authorship record.

## Verification

On x86-64 Linux with `gcc` and Python 3 (with `sympy`, plus `numpy`, `scipy`, and `matplotlib` for figures):

```bash
bash code/replay.sh
bash code/run_cert.sh
```

`code/replay.sh` runs all 85 first-principles symbolic zero-residual checks, compiles both C99 certifiers at `-O0`, `-O2`, and UBSan (`-fsanitize=undefined -fno-sanitize-recover=all`), audits all four `-O0`/`-O2` binaries for zero FMA, zero hardware square-root, zero x87, and zero `libm`, verifies `mbs_kaup_cert` (`-O0 == -O2 == UBSan`) byte-for-byte against `results/results_cert.txt`, cross-checks all 9 Kaup-to-rescaled source-funnel bridge transfers, verifies Newtonian shard 0/112 (`-O0 == -O2 == UBSan`), and replays turning-point spot shards 73/112 and 74/112 (`-O2`). `code/run_cert.sh` runs the complete 8-shard 112-task `-O0 == -O2 == UBSan` branch suite plus 3 spot shards and 9/9 bridge cross-checks.

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
