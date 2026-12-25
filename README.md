# Radial stability and the mass maximum of spherical one-node Proca (massive spin-1 vector) boson stars with central amplitude up to 0.4756

Michaël Perreault (ORCID 0009-0003-0017-7658), Independent researcher

Version 1.0.1, 2026-12-25.

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25641771.svg)](https://doi.org/10.5281/zenodo.25641771)

A computer-assisted proof that the spherical one-node family of four-dimensional Einstein-Proca boson stars forms a real-analytic branch on central amplitudes `(0, 0.4756]`, attains a unique mass maximum, and transitions from strict radial linear stability to a single exponentially growing radial mode at that maximum.

## Main results

- **Existence and binding (Theorem 1.1):** In units `4 pi G = mu = 1`, a real-analytic branch `f_0 -> w(f_0)` of static, spherically symmetric, asymptotically flat one-node Einstein-Proca stars exists for every central time-component amplitude `f_0 in (0, 0.4756]`. Along the branch, `f` has one simple zero, `g` has no zero, `0 < omega < 1`, and `M < mu Q`.
- **Certified maximum mass (Theorem 1.2):** The total mass `M` has a unique critical point `f_0^c in [0.132438, 0.132464]` with frequency at infinity `omega_c in [0.873547, 0.873633]` and maximum mass `M_max in [1.0581152, 1.0581159] M_Pl^2 / mu`.
- **Radial stability and instability (Theorem 1.3):** Charge-preserving radial perturbations reduce to a self-adjoint two-channel Sturm-Liouville operator whose unstable-mode count equals the zero count of an explicit static Jacobian. The spectrum is strictly positive for `0 < f_0 < f_0^c`, zero is a simple eigenvalue at `f_0 = f_0^c`, and exactly one exponentially growing radial mode exists for `f_0^c < f_0 <= 0.4756`.

## Contents

- `proca-vector-boson-star.pdf` and `paper.md`: the research manuscript.
- `intro/`: a plain-language companion introduction and figure.
- `figures/`: the manuscript figures and `make_figures.py`.
- `code/`: strict binary64 C99 interval certifier (`proca_cert.c`, `proca_seed.h`), `replay.sh`, `mpcheck.py`, `sabotage.py`, `audit_bounds.py`, `boundary_scan.py`, and SymPy algebra checks (`verify_bg.py`, `puls.py`, `zeromode.py`, `zmcheck.py`, `origin_lemma.py`, `lowest_mode.py`).
- `results/`: certified outputs, mpmath cross-checks, outward-rounding audit, sabotage controls, boundary scan, and algebra records.
- `SHA256SUMS`: SHA-256 checksums covering code and certified outputs.
- `PROVENANCE.md`: timeline and authorship record.

## Verification

On x86-64 Linux with `gcc`, `objdump`, and Python 3 (with `mpmath` and `sympy`):

```bash
mkdir -p build_replay
sh code/replay.sh build_replay
python3 code/mpcheck.py results/certificate_part_a.txt results/certificate_part_b.txt 0
python3 code/mpcheck.py results/certificate_part_a.txt results/certificate_part_b.txt 1
python3 code/sabotage.py build_replay
```

`code/replay.sh` compiles `code/proca_cert.c` at both `-O2` and `-O0` with `-std=c99 -fno-fast-math -ffp-contract=off -frounding-math -mno-fma -fno-builtin`, audits both binaries for zero FMA, zero hardware square root, zero x87, and zero `libm`, runs all 39 slabs in two overlapping halves, and verifies byte-for-byte identity between `-O0` and `-O2` (about three minutes with two processes).

## Licenses

The manuscripts and figures are under CC BY 4.0 (`LICENSE-paper.md`). The code is under the MIT license (`LICENSE`).
