# Analysis of Stationary Line-Tied vs Periodic Axial Boundaries in 3D Resistive-MHD Reconnection (PC-003173)

## 1. Scope Statement

This note documents a **partial computational sensitivity study** for PC-003173 (*Impact of three-dimensional line-tying and non-periodic driven boundaries on magnetic reconnection*, posed in Ji et al., *Nature Reviews Physics* 4, 263–282 (2022), [arXiv:2202.09004](https://arxiv.org/abs/2202.09004), [doi:10.1038/s42254-021-00419-x](https://doi.org/10.1038/s42254-021-00419-x); restated as open in *The FLARE Facility*, [arXiv:2608.17332](https://arxiv.org/abs/2608.17332)). Recent 3D kinetic PKPM simulations by Pawlak, Juno, & TenBarge ([arXiv:2603.05855](https://arxiv.org/abs/2603.05855)) studied line-tied relaxation of two flux ropes at laboratory (LAPD) scales while leaving kink-unstable, driven, and multiscale regimes open.

Here we isolate a single controlled question in 3D compressible resistive MHD (`d_i = 0`): **at fixed upstream parameters, guide field, and localized X-line perturbation, how does replacing periodic axial ends with a stationary line-tying ghost-cell approximation alter the evolution of the reconnection electric field and exhaust outflow as a function of axial domain length `L_z`?**

We explicitly do **not** claim to solve: (i) driven footpoint motion, (ii) kink onset of twisted flux ropes, (iii) Hall or kinetic effects, or (iv) 3D field-line mapping and flux transfer between magnetic-connectivity regions.

## 2. Numerical Model and Boundary Conditions

The archived source `data/solve.cpp.gz` adapts a local PC-1310 3D compressible resistive-Hall MHD solver using Dedner GLM divergence cleaning (Dedner et al., *J. Comput. Phys.* 175(2), 645–673 (2002), [doi:10.1006/jcph.2001.6961](https://doi.org/10.1006/jcph.2001.6961)), second-order MUSCL (van Leer limiter) Rusanov/LLF finite-volume fluxes, and SSP-RK2 time integration. The PC-3173 configuration (`FLUID_PC=3173`) fixes:

- Grid: `N_x × N_y × N_z = 192 × 96 × 64` (so `dx = dy = 1/6 ≈ 0.1667`, while `dz = L_z / 64`).
- Transverse domain: `L_x = 32.0`, `L_y = 16.0` (in units of Harris sheet half-width `w_0 = 1`).
- Axial sweep: `L_z = 6(1 + floor(id/2)) in {6, 12, 18, 24}`, paired with `tied = id mod 2 in {0, 1}`.
- Plasma & resistivity: `B_0 = 1.0`, `B_g = 0.7`, `beta_bg = 0.4`, `rho_bg = 0.2`, `d_i = 0.0`, `eta_b = 0.004`, `eta_0 = 0.036`, `nu = 0.004`, `gamma = 5/3`, `t_end = 26.0`, `diag_dt = 0.25`.
- Initial state: isothermal Harris sheet with background density `rho_bg = 0.2` (peak total density `rho = 1.2` at `y = 0` since `p_bg = 0.5 * 0.4 = 0.2`, `T_0 = 1.0`, `dP = 0.5`), seeded by a GEM-like flux perturbation (`eps_b = 0.08`) multiplied by an axial envelope `f(z)` of active length `ell_x = 4.0` and taper width `dz_taper = 0.8`.

Transverse boundary conditions are identical across all 8 runs: zero-gradient outflow in `x` and conducting wall in `y` (`v_y = B_y = psi = 0`). Along `z`:

- **Periodic (`periodic_ends`, even `task_id`):** periodic wrap for all 9 conserved variables `(rho, m_x, m_y, m_z, B_x, B_y, B_z, E, psi)` and non-ideal electric field `E_ni`.
- **Stationary line-tied proxy (`stationary_ends`, odd `task_id`):** antisymmetric ghost cells for momentum and divergence-cleaning scalar `(m_x, m_y, m_z, psi)` and symmetric for `(rho, B_x, B_y, B_z, E)`; antisymmetric tangential non-ideal electric field `(E_x,ni, E_y,ni)` and symmetric `E_z,ni`; clamped MUSCL stencil indices at `k = 0` and `k = N_z`.

## 3. Verified Quantitative Results

All 24 runs (`8` baseline `t_end = 26.0`, `8` extended `t_end = 52.0`, and `8` axial-resolution checks at `t_end = 26.0`) completed with `finite_ok = true`. Key diagnostics satisfy the exact identities `phi(t) = R_glob(t) * L_z` and (at the peak active-rate snapshot) `phi_rate_peak = sum_k E_par(z_k) * dz` to within output precision (`< 2e-6`). `solve_ext.cpp` is verified to match `solve.cpp` identically prior to `main()` (adding only CLI overrides for `Nz`, `Lz`, `tied`, `t_end`, `diag_dt`, `max_steps`, and `label`), and reproduces the archived `t = 26.0` baseline within `max |dphi| = 3.60e-05`, `max |dR_loc| = 1.40e-05`, and `max |dv_out| = 2.84e-04` (snapshot-time rounding).

### 3.1 Final-state comparison (`t = 26.0 t_A`, `N_z = 64`)

| `L_z` | `dz` | `L_z / ell_x` | `steps` (P / S) | `phi` P / S (S/P) | `R_loc` P / S (S/P) | `v_out` P / S (S/P) | `dm` P / S | `dE` P / S |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 6.0 | 0.09375 | 1.5 | 3746 / 3509 | 0.292854 / 0.064535 (0.2204) | 0.068075 / 0.014942 (0.2195) | 1.3410 / 0.0646 (0.0482) | -0.1135 / -0.0037 | -0.1028 / -0.0024 |
| 12.0 | 0.18750 | 3.0 | 1955 / 1965 | 0.344889 / 0.134513 (0.3900) | 0.069890 / 0.028858 (0.4129) | 0.8878 / 0.0912 (0.1028) | -0.0635 / +0.0031 | -0.0507 / +0.0031 |
| 18.0 | 0.28125 | 4.5 | 1935 / 1950 | 0.364570 / 0.296261 (0.8126) | 0.068914 / 0.057566 (0.8353) | 0.7738 / 0.4590 (0.5931) | -0.0429 / -0.0186 | -0.0342 / -0.0142 |
| 24.0 | 0.37500 | 6.0 | 1934 / 1935 | 0.382791 / 0.368000 (0.9614) | 0.067406 / 0.066495 (0.9865) | 0.7231 / 0.7093 (0.9809) | -0.0322 / -0.0347 | -0.0258 / -0.0281 |

### 3.2 Peak diagnostics over `0 <= t <= 26.0`

- `L_z = 6`: Periodic reaches `R_active_peak = 0.049050` at `t_peak = 20.25` (`R_loc_max = 0.069433`), whereas stationary decays from its initial `t_peak = 0.0` value `R_active_peak = 0.026174` (`R_loc_max = 0.037191`, S/P = `0.5356`).
- `L_z = 12`: Periodic reaches `R_active_peak = 0.039568` at `t_peak = 24.01` (`R_loc_max = 0.070911`), while stationary peaks early at `t_peak = 6.01` with `R_active_peak = 0.021119` (`R_loc_max = 0.041303`, S/P = `0.5825`).
- `L_z = 18`: Both peak at `t_peak = 26.00`; `R_active_peak` is `0.038623` (P) vs `0.033940` (S), `R_loc_max` is `0.069077` (P) vs `0.057566` (S, S/P = `0.8334`).
- `L_z = 24`: Both peak at `t_peak = 26.00`; `R_active_peak` is `0.039326` (P) vs `0.038332` (S), `R_loc_max` is `0.067406` (P) vs `0.066495` (S, S/P = `0.9865`).

### 3.3 Causal consistency with axial Alfvén transit time

In the initial state, the guide-field Alfvén speed is `V_Az,bg = B_g / sqrt(rho_bg) = 0.7 / sqrt(0.2) ≈ 1.565 V_A0` in the upstream background and `V_Az,sheet = 0.7 / sqrt(1.2) ≈ 0.639 V_A0` at the sheet center. For a perturbation leaving the active X-line edges (`z = ±2`) to travel to the ends (`z = ±L_z/2`) and return, the total path length is `L_z - ell_x`:

| `L_z` | Path `L_z - ell_x` | `t_rt,Az,bg` | `t_rt,Az,sheet` | First `|S-P|/P > 1%` (`R_loc`) | First `|S-P|/P > 5%` (`R_loc`) | Max `|S-P|/P` (`R_loc` / `phi`) |
|---:|---:|---:|---:|---:|---:|---:|
| 6.0 | 2.0 | 1.28 | 3.13 | 2.51 | 2.76 | 0.7805 / 0.7796 |
| 12.0 | 8.0 | 5.11 | 12.52 | 5.01 | 8.51 | 0.6135 / 0.6100 |
| 18.0 | 14.0 | 8.94 | 21.91 | 9.01 | 16.00 | 0.1786 / 0.1874 |
| 24.0 | 20.0 | 12.78 | 31.30 | 11.01 | none | 0.0302 / 0.0386 |

For `L_z >= 12`, the first `> 1%` divergence agrees closely with `t_rt,Az,bg` (slightly earlier at `L_z = 24` due to finite `dz_taper = 0.8` and fast magnetosonic speed exceeding `V_Az,bg`). At `L_z = 24`, the slower sheet-center round-trip time (`31.3 t_A`) exceeds `t_end = 26.0 t_A`, consistent with `R_loc` and `phi` never diverging by more than `3.9%` during `t <= 26.0`.

### 3.4 Extended horizon (`t_end = 52.0 t_A`) and equal-time-after-arrival comparison

To test whether the monotonic ordering depends on evaluating all boxes at a single early time `t = 26.0`, all 8 `N_z = 64` runs were rerun to `t_end = 52.0 t_A` (`209` snapshots each, `ext_t52_0.json.gz`–`ext_t52_7.json.gz`):

| `L_z` | `steps` (P / S) | `phi` P / S (S/P) at `t=52` | `R_loc` P / S (S/P) at `t=52` | `v_out` P / S (S/P) at `t=52` |
|---:|---:|---:|---:|---:|
| 6.0 | 9962 / 7064 | 0.270952 / 0.047079 (0.1738) | 0.062258 / 0.010496 (0.1686) | 1.4836 / 0.0408 (0.0275) |
| 12.0 | 4756 / 3935 | 0.354968 / 0.093881 (0.2645) | 0.070121 / 0.019270 (0.2748) | 1.5322 / 0.0578 (0.0378) |
| 18.0 | 4401 / 4064 | 0.388725 / 0.218367 (0.5618) | 0.068121 / 0.045762 (0.6718) | 1.3964 / 0.4268 (0.3057) |
| 24.0 | 4241 / 4107 | 0.436320 / 0.341475 (0.7826) | 0.067858 / 0.062544 (0.9217) | 1.1385 / 0.9222 (0.8100) |

Comparing at **equal elapsed time after background guide-field Alfvén arrival** (`dt_arr = t - t_rt,Az,bg`):

| `dt_arr` (`t_A`) | `L_z = 6` (`phi` / `R_loc` / `v_out` S/P) | `L_z = 12` | `L_z = 18` | `L_z = 24` |
|---:|---:|---:|---:|---:|
| 15 | 0.3086 / 0.3015 / 0.2139 | 0.5332 / 0.5315 / 0.2300 | 0.8313 / 0.8354 / 0.6545 | 0.9512 / 0.9680 / 0.9239 |
| 20 | 0.2706 / 0.2785 / 0.0923 | 0.3925 / 0.3951 / 0.1105 | 0.7455 / 0.7795 / 0.5496 | 0.9344 / 0.9637 / 0.8746 |
| 25 | 0.2213 / 0.2190 / 0.0496 | 0.3640 / 0.3816 / 0.1091 | 0.7204 / 0.8071 / 0.5079 | 0.9083 / 0.9675 / 0.8104 |
| 30 | 0.2280 / 0.2247 / 0.0527 | 0.3791 / 0.3867 / 0.1141 | 0.7122 / 0.8424 / 0.4903 | 0.8856 / 0.9810 / 0.7276 |
| 35 | 0.2200 / 0.2214 / 0.0469 | 0.4094 / 0.4342 / 0.0839 | 0.6767 / 0.8102 / 0.4083 | 0.8305 / 0.9384 / 0.7077 |
| 38 | 0.1965 / 0.1907 / 0.0238 | 0.3714 / 0.3859 / 0.0534 | 0.6431 / 0.7736 / 0.4013 | 0.7952 / 0.9222 / 0.7691 |

All three S/P ratios remain **strictly increasing with `L_z`** at `t = 52.0` and at every `dt_arr in {15, 20, 25, 30, 35, 38} t_A`. **Honest non-saturation statement:** the ratios have **not** saturated to a steady state by `t = 52.0` (e.g., at `L_z = 24`, `phi` S/P declines from `0.9614` at `t = 26` to `0.7826` at `t = 52`, and `R_loc` S/P declines from `0.9865` to `0.9217`); hence the observed monotonic approach to periodic evolution is explicitly a **finite-time** result over `t <= 52 t_A` (and `dt_arr <= 38 t_A`).

### 3.5 Axial resolution convergence check (`t_end = 26.0 t_A`)

To separate the `L_z` trend from the 4× variation in `dz = L_z / 64`, 8 additional runs were performed (`Lz = 6` at `N_z = 128`, `Lz = 12` at `N_z = 128`, and `Lz = 24` at `N_z = 128` and `256`), including an exact **matched `dz = 0.09375`** sequence across `L_z in {6, 12, 24}`:

| `L_z` | `N_z` | `dz` | `steps` (P / S) | `phi` S/P (`|diff|` vs `N_z=64`) | `R_loc` S/P (`|diff|`) | `v_out` S/P (`|diff|`) | `max divB` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 6.0 | 64 | 0.09375 | 3746 / 3509 | 0.2204 (baseline) | 0.2195 (baseline) | 0.0482 (baseline) | 0.00763 |
| 6.0 | 128 | 0.04688 | 7496 / 7021 | 0.2208 (0.0004) | 0.2195 (0.0000) | 0.0494 (0.0013) | 0.00381 |
| 12.0 | 64 | 0.18750 | 1955 / 1965 | 0.3900 (baseline) | 0.4129 (baseline) | 0.1028 (baseline) | 0.00720 |
| 12.0 | 128 | 0.09375 | 3477 / 3496 | 0.3950 (0.0049) | 0.4188 (0.0059) | 0.1075 (0.0048) | 0.00542 |
| 24.0 | 64 | 0.37500 | 1934 / 1935 | 0.9614 (baseline) | 0.9865 (baseline) | 0.9809 (baseline) | 0.00330 |
| 24.0 | 128 | 0.18750 | 1936 / 1939 | 0.9617 (0.0003) | 0.9883 (0.0018) | 0.9846 (0.0037) | 0.00490 |
| 24.0 | 256 | 0.09375 | 3442 / 3450 | 0.9613 (0.0001) | 0.9885 (0.0020) | 0.9851 (0.0042) | 0.00399 |

Across 2×–4× axial refinement, every S/P ratio shifts by at most **`0.0049` (`phi`), `0.0059` (`R_loc`), and `0.0048` (`v_out`)**. At **matched `dz = 0.09375`** (`Lz = 6/12/24` with `Nz = 64/128/256`), the ratios rise strictly monotonically: `phi` S/P = `0.2204 -> 0.3950 -> 0.9613`, `R_loc` S/P = `0.2195 -> 0.4188 -> 0.9885`, and `v_out` S/P = `0.0482 -> 0.1075 -> 0.9851`.

## 4. Limitations and Numerical Caveats

1. **Finite-time horizon (non-saturation):** Even at `t_end = 52.0 t_A` (`t - t_rt,Az,bg` up to `39.2 t_A`), the S/P ratios continue drifting slowly downward rather than reaching a steady-state plateau.
2. **Axial resolution checked; transverse resolution fixed:** Axial refinement (`N_z` up to `256`, matched `dz = 0.09375`) confirms insensitivity of the S/P ratios to `dz` (`<= 0.0059` shift at `t = 26.0`). Transverse grid spacing `dx = dy = 1/6` is held fixed.
3. **Boundary-condition approximation:** The stationary ends reflect velocity and tangential `E_ni` at ghost cells without implementing a full conducting-wall electromagnetic boundary or driven footpoint shear.
4. **Open-boundary conservation drift:** Zero-gradient `x` outflow permits mass and energy exchange with the exterior (`dm in [-0.1135, 0.0031]` and `dE in [-0.1028, 0.0031]` for `t <= 26.0`; rising to `dm in [-0.1324, 0.1618]` and `dE in [-0.1430, 0.0906]` by `t = 52.0`).
5. **Divergence cleaning:** `max |div B| * h_min / B_0` stays below `0.007633` across all 16 `t <= 26.0` runs (baseline + resolution checks) and reaches `0.028915` in the late-time `t = 52.0` periodic `L_z = 12` run.
6. **Missing target physics of PC-003173:** Twisted flux-rope kinking, Hall/kinetic physics, driven end motions, and 3D field-line-mapping flux-transfer diagnostics remain open.

## 5. References

1. H. Ji et al., *Magnetic reconnection in the era of exascale computing and multiscale experiments*, Nature Reviews Physics **4**, 263–282 (2022), [arXiv:2202.09004](https://arxiv.org/abs/2202.09004), [doi:10.1038/s42254-021-00419-x](https://doi.org/10.1038/s42254-021-00419-x).
2. *The FLARE Facility*, arXiv preprint (2026), [arXiv:2608.17332](https://arxiv.org/abs/2608.17332).
3. J. Pawlak, J. Juno, and J. M. TenBarge, *Line-Tied Flux Rope Relaxation and Reconnection: A 3D Kinetic Case Study*, arXiv preprint (2026), [arXiv:2603.05855](https://arxiv.org/abs/2603.05855).
4. A. Dedner, F. Kemm, D. Kröner, C.-D. Munz, T. Schnitzer, and M. Wesenberg, *Hyperbolic Divergence Cleaning for the MHD Equations*, J. Comput. Phys. **175**(2), 645–673 (2002), [doi:10.1006/jcph.2001.6961](https://doi.org/10.1006/jcph.2001.6961).
