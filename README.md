# Certified Branch, Turning Point, and Spectral Stability of 3D Nonlinear Dirac Solitons (Soler Model)

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.1, 2026-12-26. (DOI: [10.5281/zenodo.25643727](https://doi.org/10.5281/zenodo.25643727))

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25643727.svg)](https://doi.org/10.5281/zenodo.25643727)

We prove with computer assistance that the 3D cubic Soler model (mass `m = 1`) has a real-analytic, radially nondegenerate branch of positive spin-1/2 solitary waves for all frequencies `omega` in `[0.8, 1)`, that its charge `Q(omega)` has a unique nondegenerate minimum at `omega_c` in `[0.93585, 0.93604]`, and that in the radial sector within `|Im lambda| <= 8(1 - omega)` there is exactly one unstable eigenvalue (real and simple) for `omega > omega_c` and none for `omega <= omega_c`.

## Main results

- **Branch existence and nondegeneracy (Theorem 1.1):** Over `0.8 <= omega < 1`, the solitary-wave branch is positive, exponentially decaying, real-analytic, and radially nondegenerate, certified across 34 Taylor-model cells covering `0 <= epsilon <= 1/9`.
- **Unique charge turning point (Theorem 1.2):** `Q(omega)` has a single critical point `omega_c` in `[0.93585, 0.93604]`, with `Q' < 0` on `[0.8, omega_c)`, `Q' > 0` on `(omega_c, 1)`, and `Q''(omega_c) > 0`.
- **Radial spectral count (Theorem 1.3):** In the radial sector and strip `|Im lambda| <= 8(1 - omega)`, there is one real simple unstable eigenvalue for `omega in (omega_c, 1)` and none for `omega in [0.8, omega_c]`.
- **Certificate and checks:** Verified by a zero-libm IEEE-754 C99 interval certifier (`code/soler_cert.c`), a 50-digit `mpmath` cross-check (`code/mpcheck.py`), an outward printing audit (`code/print_audit.py`), 12 paired sabotage controls, and a 2,654-point boundary scan (`code/boundary_scan.py`).

## Contents

- `soler-dirac-soliton-stability-paper.pdf` and `paper.md`: the research manuscript.
- `intro/`: a plain-language companion introduction (`intro.md`, `intro.pdf`).
- `figures/`: the manuscript figures (`charge`, `growth`).
- `code/`: C99 interval certifier (`soler_cert.c`, `tm.h`, `prop.h`, `cells.h`), verification scripts (`run_all.sh`, `replay.sh`, `mpcheck.py`, `boundary_scan.py`, `print_audit.py`, `check_counts.py`, `make_figures.py`), and `replay_record.txt`.
- `results/`: archived certificate transcripts (`profile.txt`, `evans.txt`, `points.txt`, `sign0.txt`, `mpcheck.txt`, `boundary_scan.txt`, `residual_risk_audit_2026-12-25.txt`, `ubsan_audit_2026-12-26.txt`) and `SHA256SUMS`.
- `PROVENANCE.md`: timeline and authorship record.

### Version 1.1 notes (2026-12-26)

- Replaced a flattened 2D array index in `code/prop.h` (`tacc`) with explicit nested indexing (`H[q][i+p][j]`, `N[q][i+p][j]`), preserving exact arithmetic while eliminating C99 array-bounds undefined behavior.
- Added exact hex float output `[%a]` of `worst` `(2 rad/|F|)^2` in `results/evans.txt`, clarified `Re F` / `F/alpha` sign wording in `results/sign0.txt`, and tightened the x87 mnemonic regex in `code/replay.sh`.
- Re-verified `-O0 == -O2` byte identity, zero FMA / hwsqrt / x87 / libm, UBSan (`-fsanitize=undefined -fno-sanitize-recover=all`), 12 planted-fault controls, 50-digit `mpmath`, 2,654-point boundary scan, and outward printing audit.

## Verification

On x86-64 Linux with `gcc`, `objdump`, `ldd`, and Python 3 (with `mpmath`):

```bash
sh code/run_all.sh
```

`code/run_all.sh` compiles `code/soler_cert.c` at `-O2` and `-O0` with `-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin`, audits both binaries for zero FMA, zero hardware square root, zero x87, and zero `libm`, confirms byte-identical `-O0` and `-O2` transcripts matching `results/`, runs all 12 planted-fault controls, runs the 50-digit `mpmath` cross-check and 2,654-point boundary scan, audits outward decimal printing, and verifies `results/SHA256SUMS`.

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
