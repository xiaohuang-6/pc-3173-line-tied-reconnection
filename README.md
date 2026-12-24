# PC-3173: Stationary Line-Tying vs Periodic Ends in 3D Resistive-MHD Reconnection

**Status:** Partial computational sensitivity study (does **not** fully resolve PC-003173).

This repository packages a reproducible **24-run** sensitivity study comparing stationary line-tied boundary conditions against periodic axial boundaries in 3D compressible resistive MHD (`d_i = 0`) with a moderate guide field (`B_g = 0.7`) and a localized X-line (`ell_x = 4.0`) at four axial lengths `L_z in {6, 12, 18, 24}` (in units of Harris sheet half-width `w_0 = 1`): 8 baseline runs (`N_z = 64`, `t_end = 26.0`), 8 extended-horizon runs (`N_z = 64`, `t_end = 52.0`), and 8 axial-resolution runs (`N_z = 128, 256`, `t_end = 26.0`).

## Key Findings (finite-time result)

All 24 runs completed with `finite_ok = true`:

| `L_z` | `dz` (`N_z=64`) | `phi` S/P (`t=26` / `t=52`) | `R_loc` S/P (`t=26` / `t=52`) | `v_out` S/P (`t=26` / `t=52`) | `t_div,1%` (`R_loc`) | `t_rt,Az,bg` |
|---:|---:|---:|---:|---:|---:|---:|
| 6.0 | 0.09375 | 0.2204 / 0.1738 | 0.2195 / 0.1686 | 0.0482 / 0.0275 | 2.51 | 1.28 |
| 12.0 | 0.18750 | 0.3900 / 0.2645 | 0.4129 / 0.2748 | 0.1028 / 0.0378 | 5.01 | 5.11 |
| 18.0 | 0.28125 | 0.8126 / 0.5618 | 0.8353 / 0.6718 | 0.5931 / 0.3057 | 9.01 | 8.94 |
| 24.0 | 0.37500 | 0.9614 / 0.7826 | 0.9865 / 0.9217 | 0.9809 / 0.8100 | 11.01 | 12.78 |

- **Strong suppression for short domains (`L_z = 6, 12`):** Stationary line-tied ends strongly suppress `phi`, `R_loc`, and `v_out` at both `t = 26.0` and `t = 52.0`.
- **Finite-time monotonic ordering in `L_z` (including equal time after boundary arrival):** All three S/P ratios increase strictly monotonically with `L_z` at `t = 26.0`, at `t = 52.0`, and at equal elapsed time after background Alfvén arrival `dt_arr = t - t_rt,Az,bg in {15, 20, 25, 30, 35, 38} t_A` (e.g., at `dt_arr = 30 t_A`: `phi` S/P `0.2280 -> 0.3791 -> 0.7122 -> 0.8856`). **The ratios have not saturated by `t = 52.0`** and continue drifting slowly downward; this is explicitly a finite-time result.
- **Axial-resolution insensitivity (`dz` check at `t = 26.0`):** Refining `N_z` by 2×–4× (`Lz=6: Nz=128`, `Lz=12: Nz=128`, `Lz=24: Nz=128, 256`) shifts S/P ratios by at most `0.0049` (`phi`), `0.0059` (`R_loc`), and `0.0048` (`v_out`). At **matched `dz = 0.09375`** (`Lz = 6/12/24`, `Nz = 64/128/256`), `phi` S/P = `0.2204 -> 0.3950 -> 0.9613`, `R_loc` S/P = `0.2195 -> 0.4188 -> 0.9885`, and `v_out` S/P = `0.0482 -> 0.1075 -> 0.9851`.
- **Alfvén transit-time scaling:** The onset of `> 1%` divergence in `R_loc` tracks the round-trip background guide-field Alfvén transit time `t_rt,Az,bg = (L_z - ell_x) / V_Az,bg` from the active X-line edges (`z = ±2`) to the ends (`z = ±L_z/2`) and back.

## Scope and Explicit Limitations

This study is strictly a **partial, finite-time** result relative to the full PC-003173 statement:
- Stationary line-tying is approximated by ghost-cell reflection (antisymmetric `mx, my, mz, psi` and `Ex_ni, Ey_ni`; symmetric `rho, Bx, By, Bz, E` and `Ez_ni`).
- No driven footpoint motion, no twisted kink-unstable flux ropes, no Hall or kinetic physics (`d_i = 0`), and no 3D field-line mapping or connectivity-region flux-transfer rate are included.
- S/P ratios are still drifting downward at `t = 52.0 t_A`; late-time periodic runs show `max_divB_all` rising to `0.0289` and `dm` reaching `+0.1618` (vs `<= 0.00763` and `dm in [-0.1135, 0.0031]` for `t <= 26.0`).
- Axial resolution (`dz`) is checked up to `N_z = 256` (`dz = 0.09375` matched across `L_z = 6, 12, 24`); transverse spacing `dx = dy = 1/6` is fixed.
- The solver adapts a local PC-1310 3D resistive-Hall MHD finite-volume code (see header comment in `data/solve.cpp.gz`; `solve_ext.cpp.gz` adds only CLI overrides and matches `solve.cpp.gz` identically before `main()`).

## Reproducible Verification

```sh
sh verify.sh
```

`verify.py` uses only the Python 3 standard library, validates all 27/27 SHA-256 digests and byte counts against `data/manifest.json`, checks `solve.cpp` / `solve_ext.cpp` equivalence, verifies all 24 runs (`phi = R_glob * L_z`, `sum(Epar)*dz = phi`, `t=26` match), and confirms strict monotonicity at `t=26`, `t=52`, `dt_arr in {15,20,25,30,35,38}`, and matched `dz = 0.09375` (max axial refinement shift `<= 0.0059`).
- `check_output.txt` SHA-256: `2aa258b417f6d3a6ef2f688c8e81ddd9541545e22665da3c277337a5b5c441dd`

## Contents

- `proof.md` — Model specification, boundary conditions, quantitative analysis, and limitations
- `log.md` — Run inventory and verification log
- `candidate.json` — Machine-readable summary of verified results and limitations
- `verify.py` / `verify.sh` — Pure Python 3 stdlib verifier
- `check_output.txt` — Captured deterministic output of `sh verify.sh`
- `data/` — Lossless gzipped `problem.json.gz`, `solve.cpp.gz`, `results_0.json.gz`–`results_7.json.gz`, and `manifest.json`
