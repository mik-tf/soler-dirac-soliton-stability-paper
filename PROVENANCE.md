# Provenance

This file records how the paper was made. Certificates and checks can be repeated from `code/`.

## Timeline

| Date | Step |
|---|---|
| 2026-12-25 | Analytic proofs of tail bounds, Krawczyk setup, Evans symmetry, zero multiplicity, and Vakhitov-Kolokolov transition |
| 2026-12-25 | Self-contained zero-libm IEEE-754 interval C99 certifier `code/soler_cert.c` built at `-O0` and `-O2` with byte-identical transcripts in `results/` |
| 2026-12-25 | Independent 50-digit `mpmath` cross-check (`code/mpcheck.py`) across 60 enclosure values |
| 2026-12-25 | Companion introduction (`intro/intro.md`) and manuscript figures (`figures/`) |
| 2026-12-25 | Residual-risk upgrades: outward printing audit (`code/print_audit.py`), paired sabotage controls (`code/run_all.sh`), and 2,654-point boundary scan (`code/boundary_scan.py`, `results/residual_risk_audit_2026-12-25.txt`) |
| 2026-12-25 | Independent cross-family AI referee rounds and writing review |
| 2026-12-25 | Release metadata staging |

## Not done

No human referee has examined the proof. MathSciNet and Google Scholar were not accessible during the literature search. The boundary scan is a high-precision numerical check, not a proof. Perturbations outside the radial sector and eigenvalues with `|Im lambda| > 8(1 - omega)` are not covered. There is no Lean formalization.

## Authorship

The author is Michaël Perreault. The use of AI is stated in the paper.
