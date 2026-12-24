# PC-3173: Stationary Line-Tying vs Periodic Ends in 3D Resistive-MHD Reconnection

**Status:** Partial computational sensitivity study (does **not** fully resolve PC-003173).

This repository packages a reproducible 8-run paired sensitivity study comparing stationary line-tied boundary conditions against periodic axial boundaries in 3D compressible resistive MHD (`d_i = 0`) with a moderate guide field (`B_g = 0.7`) and a localized X-line (`ell_x = 4.0`) at four axial lengths `L_z in {6, 12, 18, 24}` (in units of Harris sheet half-width `w_0 = 1`).

## Key Findings (at `t_end = 26.0 t_A`)

All 8 runs completed the full horizon `t = 0` to `26.0 t_A` with `finite_ok = true` and `105` diagnostic snapshots each:

| `L_z` | `dz` | `phi` (P / S) | `phi` S/P | `R_loc` (P / S) | `R_loc` S/P | `v_out` (P / S) | `v_out` S/P | `t_div,1%` (`R_loc`) | `t_rt,Az,bg` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6.0 | 0.09375 | 0.2929 / 0.0645 | 0.2204 | 0.0681 / 0.0149 | 0.2195 | 1.3410 / 0.0646 | 0.0482 | 2.51 | 1.28 |
| 12.0 | 0.18750 | 0.3449 / 0.1345 | 0.3900 | 0.0699 / 0.0289 | 0.4129 | 0.8878 / 0.0912 | 0.1028 | 5.01 | 5.11 |
| 18.0 | 0.28125 | 0.3646 / 0.2963 | 0.8126 | 0.0689 / 0.0576 | 0.8353 | 0.7738 / 0.4590 | 0.5931 | 9.01 | 8.94 |
| 24.0 | 0.37500 | 0.3828 / 0.3680 | 0.9614 | 0.0674 / 0.0665 | 0.9865 | 0.7231 / 0.7093 | 0.9809 | 11.01 | 12.78 |

- **Strong suppression for short domains (`L_z = 6, 12`):** Stationary line-tied ends reduce the final integrated parallel electric field `phi`, local peak `R_loc`, and outflow speed `v_out` by factors of ~4.5×–21× at `L_z = 6` and ~2.4×–9.7× at `L_z = 12`.
- **Monotonic convergence with axial length:** As `L_z` grows from `6` to `24` (`L_z / ell_x` from `1.5` to `6.0`), every final S/P ratio rises strictly monotonically toward `1` (`phi`: `0.220 → 0.390 → 0.813 → 0.961`; `R_loc`: `0.219 → 0.413 → 0.835 → 0.986`; `v_out`: `0.048 → 0.103 → 0.593 → 0.981`).
- **Alfvén transit-time scaling:** The onset of `> 1%` divergence in `R_loc` tracks the round-trip background guide-field Alfvén transit time `t_rt,Az,bg = (L_z - ell_x) / V_Az,bg` from the active X-line edges (`z = ±2`) to the ends (`z = ±L_z/2`) and back.

## Scope and Explicit Limitations

This study is strictly a **partial** result relative to the full PC-003173 statement:
- Stationary line-tying is approximated by ghost-cell reflection (antisymmetric `mx, my, mz, psi` and `Ex_ni, Ey_ni`; symmetric `rho, Bx, By, Bz, E` and `Ez_ni`).
- No driven footpoint motion, no twisted kink-unstable flux ropes, no Hall or kinetic physics (`d_i = 0`), and no 3D field-line mapping or connectivity-region flux-transfer rate are included.
- Fixed grid `[192, 96, 64]` implies `dz = L_z / 64` varies by 4× across the sweep (`0.09375` to `0.375`).
- The solver adapts a local PC-1310 3D resistive-Hall MHD finite-volume code (see header comment in `data/solve.cpp.gz`).

## Reproducible Verification

```sh
sh verify.sh
```

`verify.py` uses only the Python 3 standard library, validates SHA-256 digests and byte counts against `data/manifest.json`, checks all `solve.cpp` PC-3173 boundary-condition hooks, verifies finite values, `phi = R_glob * L_z`, `sum(Epar)*dz = phi`, and confirms strict monotonic convergence across `L_z`.

## Contents

- `proof.md` — Model specification, boundary conditions, quantitative analysis, and limitations
- `log.md` — Run inventory and verification log
- `candidate.json` — Machine-readable summary of verified results and limitations
- `verify.py` / `verify.sh` — Pure Python 3 stdlib verifier
- `check_output.txt` — Captured deterministic output of `sh verify.sh`
- `data/` — Lossless gzipped `problem.json.gz`, `solve.cpp.gz`, `results_0.json.gz`–`results_7.json.gz`, and `manifest.json`
