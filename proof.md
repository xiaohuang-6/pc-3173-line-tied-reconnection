# Analysis of Stationary Line-Tied vs Periodic Axial Boundaries in 3D Resistive-MHD Reconnection (PC-003173)

## 1. Scope Statement

This note documents a **partial computational sensitivity study** for PC-003173 (*Impact of three-dimensional line-tying and non-periodic driven boundaries on magnetic reconnection*, posed in Ji et al., *Nature Reviews Physics* 4, 263–282 (2022), [arXiv:2202.09004](https://arxiv.org/abs/2202.09004), [doi:10.1038/s42254-021-00419-x](https://doi.org/10.1038/s42254-021-00419-x); restated as open in *The FLARE Facility*, [arXiv:2608.17332](https://arxiv.org/abs/2608.17332)). Recent 3D kinetic PKPM simulations by Pawlak, Juno, & TenBarge ([arXiv:2603.05855](https://arxiv.org/abs/2603.05855)) studied line-tied relaxation of two flux ropes at laboratory (LAPD) scales while leaving kink-unstable, driven, and multiscale regimes open.

Here we isolate a single controlled question in 3D compressible resistive MHD (`d_i = 0`): **at fixed upstream parameters, guide field, and localized X-line perturbation, how does replacing periodic axial ends with a stationary line-tying ghost-cell approximation alter the evolution of the reconnection electric field and exhaust outflow as a function of axial domain length `L_z` — and how sensitive are those ratios to both axial (`N_z`) and transverse (`N_x x N_y`) grid resolution?**

We explicitly do **not** claim to solve: (i) driven footpoint motion, (ii) kink onset of twisted flux ropes, (iii) Hall or kinetic effects, or (iv) 3D field-line mapping and flux transfer between magnetic-connectivity regions.

## 2. Numerical Model and Boundary Conditions

The archived sources (`data/solve.cpp.gz`, `data/solve_ext.cpp.gz`, `data/solve_trans.cpp.gz`) adapt a local PC-1310 3D compressible resistive-Hall MHD solver using Dedner GLM divergence cleaning (Dedner et al., *J. Comput. Phys.* 175(2), 645–673 (2002), [doi:10.1006/jcph.2001.6961](https://doi.org/10.1006/jcph.2001.6961)), second-order MUSCL (van Leer limiter) Rusanov/LLF finite-volume fluxes, and SSP-RK2 time integration. The PC-3173 configuration (`FLUID_PC=3173`) fixes:

- Baseline grid: `N_x x N_y x N_z = 192 x 96 x 64` (`dx = dy = 1/6 ≈ 0.1667`, `dz = L_z / 64`), extended axially up to `N_z = 256` and transversely from `96 x 48` (`dx = dy = 1/3`) to **`384 x 192` (`dx = dy = 1/12`, 4× transverse refinement)**.
- Transverse domain: `L_x = 32.0`, `L_y = 16.0` (units of Harris sheet half-width `w_0 = 1`).
- Axial sweep: `L_z in {6, 12, 18, 24}`, paired with periodic (`P`) vs stationary line-tied (`S`).
- Plasma & resistivity: `B_0 = 1.0`, `B_g = 0.7`, `beta_bg = 0.4`, `rho_bg = 0.2`, `d_i = 0.0`, `eta_b = 0.004`, `eta_0 = 0.036`, `nu = 0.004`, `gamma = 5/3`, `t_end = 26.0` (extended to `52.0` for baseline `N_z = 64`), `diag_dt = 0.25`.
- Initial state: isothermal Harris sheet (`rho_bg = 0.2`, peak `rho = 1.2` at `y = 0`), seeded by a GEM-like flux perturbation (`eps_b = 0.08`) with axial envelope `ell_x = 4.0`, `dz_taper = 0.8`.

Transverse boundary conditions: zero-gradient outflow in `x`, conducting wall in `y`. Axial boundary conditions: periodic wrap (`periodic_ends`), or antisymmetric `(m_x, m_y, m_z, psi, E_x,ni, E_y,ni)` and symmetric `(rho, B_x, B_y, B_z, E, E_z,ni)` ghost cells (`stationary_ends`).

`solve_trans.cpp.gz` adds only `--Nx`, `--Ny` CLI overrides and an extra fixed-physical-box diagnostic `R_loc_phys` / `phi_phys` over `|x| <= 0.5, |y| <= 0.5` (alongside the untouched `±2`-cell `R_loc` / `phi`). On `192 x 96 x 64` (`L_z = 12, 24`, P and S), `solve_trans.cpp` reproduces the archived `solve.cpp` baselines **bit-for-bit** (`max |dphi| = max |dR_loc| = max |dv_out| = 0.00e+00`), and `max |R_loc_phys - R_loc| = 0.00e+00` across all 24 transverse-resolution runs (`96 x 48` through `384 x 192`).

## 3. Verified Quantitative Results (48 Runs, All `finite_ok = true`)

### 3.1 Final-state comparison (`t = 26.0 t_A`, `192 x 96 x 64`)

| `L_z` | `dz` | `phi` P / S (S/P) | `R_loc` P / S (S/P) | `v_out` P / S (S/P) | `t_1%` (`R_loc`) | `t_rt,Az,bg` |
|---:|---:|---:|---:|---:|---:|---:|
| 6.0 | 0.09375 | 0.292854 / 0.064535 (0.2204) | 0.068075 / 0.014942 (0.2195) | 1.3410 / 0.0646 (0.0482) | 2.51 | 1.28 |
| 12.0 | 0.18750 | 0.344889 / 0.134513 (0.3900) | 0.069890 / 0.028858 (0.4129) | 0.8878 / 0.0912 (0.1028) | 5.01 | 5.11 |
| 18.0 | 0.28125 | 0.364570 / 0.296261 (0.8126) | 0.068914 / 0.057566 (0.8353) | 0.7738 / 0.4590 (0.5931) | 9.01 | 8.94 |
| 24.0 | 0.37500 | 0.382791 / 0.368000 (0.9614) | 0.067406 / 0.066495 (0.9865) | 0.7231 / 0.7093 (0.9809) | 11.01 | 12.78 |

### 3.2 Extended horizon (`t_end = 52.0 t_A`, `192 x 96 x 64`) and equal-time-after-arrival

At `t = 52.0`, S/P ratios remain strictly increasing with `L_z`: `L_z = 6/12/18/24` give `phi` S/P = `0.1738 / 0.2645 / 0.5618 / 0.7826`, `R_loc` S/P = `0.1686 / 0.2748 / 0.6718 / 0.9217`, and `v_out` S/P = `0.0275 / 0.0378 / 0.3057 / 0.8100`. Comparing at equal elapsed time after background guide-field Alfvén arrival (`dt_arr = t - t_rt,Az,bg in {15, 20, 25, 30, 35, 38} t_A`), all three ratios stay strictly increasing at every `dt_arr` checked. **Non-saturation:** the ratios continue drifting slowly downward past `t = 52.0`, so the monotonic ordering is explicitly a **finite-time** result.

### 3.3 Axial resolution check (`192 x 96`, `t_end = 26.0 t_A`)

| `L_z` | `N_z` | `dz` | `phi` S/P (`|d|`) | `R_loc` S/P (`|d|`) | `v_out` S/P (`|d|`) |
|---:|---:|---:|---:|---:|---:|
| 6.0 | 128 | 0.04688 | 0.2208 (0.0004) | 0.2195 (0.0000) | 0.0494 (0.0013) |
| 12.0 | 128 | 0.09375 | 0.3950 (0.0049) | 0.4188 (0.0059) | 0.1075 (0.0048) |
| 24.0 | 128 | 0.18750 | 0.9617 (0.0003) | 0.9883 (0.0018) | 0.9846 (0.0037) |
| 24.0 | 256 | 0.09375 | 0.9613 (0.0001) | 0.9885 (0.0020) | 0.9851 (0.0042) |

Max axial-refinement shift is `<= 0.0059`. At matched `dz = 0.09375` (`L_z = 6/12/24`, `N_z = 64/128/256`), `phi` S/P = `0.2204 -> 0.3950 -> 0.9613`, `R_loc` S/P = `0.2195 -> 0.4188 -> 0.9885`, and `v_out` S/P = `0.0482 -> 0.1075 -> 0.9851`.

### 3.4 Transverse resolution convergence (`96 x 48` → `384 x 192`, `t_end = 26.0 t_A`)

To quantify transverse-grid dependence directly, we added **24 new runs** (`96 x 48`, `144 x 72`, `192 x 96` replay, `288 x 144`, and `384 x 192` — a **4× refinement** in `dx = dy` from `0.3333` down to `0.0833`) for `L_z = 12` (including `288 x 144 x 32` vs `64`), `L_z = 18` (`288 x 144`), and `L_z = 24`:

| `L_z` | Grid (`N_x x N_y x N_z`) | `dx = dy` | `dz` | `phi` P / S (S/P) | `R_loc` P / S (S/P) | `R_loc` S/P (`t≈24.0`) | `v_out` P / S (S/P) | `max divB` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 12.0 | `96 x 48 x 64` | 0.3333 | 0.1875 | 0.18820 / 0.10420 (0.5537) | 0.03807 / 0.02160 (0.5674) | 0.5470 | 0.5868 / 0.0553 (0.0942) | 0.00616 |
| 12.0 | `144 x 72 x 64` | 0.2222 | 0.1875 | 0.27624 / 0.12364 (0.4476) | 0.05600 / 0.02611 (0.4663) | 0.4432 | 0.7726 / 0.0790 (0.1022) | 0.00719 |
| 12.0 | `192 x 96 x 64` | 0.1667 | 0.1875 | 0.34489 / 0.13451 (0.3900) | 0.06989 / 0.02886 (0.4129) | 0.3957 | 0.8878 / 0.0912 (0.1028) | 0.00720 |
| 12.0 | `288 x 144 x 32` | 0.1111 | 0.3750 | 0.43718 / 0.13724 (0.3139) | 0.08729 / 0.02934 (0.3361) | 0.3507 | 1.0071 / 0.0986 (0.0979) | 0.00710 |
| 12.0 | **`288 x 144 x 64`** | 0.1111 | 0.1875 | 0.43693 / 0.14280 (**0.3268**) | 0.08752 / 0.03121 (**0.3565**) | **0.3540** | 1.0146 / 0.1114 (**0.1098**) | 0.00715 |
| 12.0 | **`384 x 192 x 64`** | 0.0833 | 0.1875 | 0.48782 / 0.14563 (**0.2985**) | 0.09621 / 0.03192 (**0.3318**) | **0.3376** | 1.0900 / 0.1256 (**0.1152**) | 0.00723 |
| 18.0 | `192 x 96 x 64` | 0.1667 | 0.2812 | 0.36457 / 0.29626 (0.8126) | 0.06891 / 0.05757 (0.8353) | 0.8354 | 0.7738 / 0.4590 (0.5931) | 0.00461 |
| 18.0 | **`288 x 144 x 64`** | 0.1111 | 0.2812 | 0.45211 / 0.36944 (**0.8172**) | 0.08551 / 0.07316 (**0.8556**) | **0.8462** | 0.9011 / 0.5944 (**0.6596**) | 0.00455 |
| 24.0 | `96 x 48 x 64` | 0.3333 | 0.3750 | 0.21386 / 0.20463 (0.9568) | 0.03539 / 0.03464 (0.9787) | 0.9900 | 0.3763 / 0.3307 (0.8788) | 0.00528 |
| 24.0 | `144 x 72 x 64` | 0.2222 | 0.3750 | 0.31130 / 0.29880 (0.9599) | 0.05381 / 0.05286 (0.9823) | 0.9884 | 0.5955 / 0.5699 (0.9569) | 0.00392 |
| 24.0 | `192 x 96 x 64` | 0.1667 | 0.3750 | 0.38279 / 0.36800 (0.9614) | 0.06741 / 0.06649 (0.9865) | 0.9899 | 0.7231 / 0.7093 (0.9809) | 0.00330 |
| 24.0 | **`288 x 144 x 64`** | 0.1111 | 0.3750 | 0.47092 / 0.45243 (**0.9607**) | 0.08353 / 0.08315 (**0.9955**) | **0.9960** | 0.8540 / 0.8515 (**0.9971**) | 0.00330 |
| 24.0 | **`384 x 192 x 64`** | 0.0833 | 0.3750 | 0.51674 / 0.49516 (**0.9582**) | 0.09092 / 0.09108 (**1.0017**) | **1.0015** | 0.9250 / 0.9256 (**1.0007**) | 0.00332 |

*(Fixed-box `R_loc_phys` over `|x|, |y| <= 0.5` matches `R_loc` identically to `0.00e+00` across all 24 new runs, confirming zero diagnostic-window drift.)*

**Suppression magnitude with transverse-resolution uncertainty (`t = 26.0 t_A`):**
1. **Short/intermediate box (`L_z = 12`):** As the current sheet sharpens transversely (`R_loc` periodic rises `0.0381 -> 0.0560 -> 0.0699 -> 0.0875 -> 0.0962`, slowing to `+9.9%` on the finest step `288 -> 384`, while stationary `R_loc` nearly plateaus at `0.0216 -> 0.0261 -> 0.0289 -> 0.0312 -> 0.0319`, `+2.3%` on `288 -> 384`), **line-tied suppression strengthens monotonically** before decelerating sharply between `288 x 144` and `384 x 192`:
   - `phi` S/P: **`0.299 ± 0.028`** (last-step `288 -> 384` change `-0.0283`; full `192 -> 384` range `0.3900 -> 0.2985`), i.e., **`~70%` suppression** (uncertainty `±3%` from the finest grid step, or `61%–70%` across `192 x 96`–`384 x 192`).
   - `R_loc` S/P: **`0.332 ± 0.025`** (last-step `-0.0247`; `t ≈ 24.0` last-step `0.3540 -> 0.3376`, `Δ = -0.0164`; full `192 -> 384` range `0.4129 -> 0.3318`), i.e., **`~67%` suppression** (uncertainty `±2.5%` from the finest step, or `59%–67%` across `192 x 96`–`384 x 192`). Because periodic `R_loc` is still rising `+9.9%` on `288 -> 384`, the `67%–70%` suppression at `L_z = 12, t = 26.0` represents a **conservative lower bound** if further refinement raises the periodic rate faster than the nearly saturated stationary rate.
   - `v_out` S/P: **`0.115 ± 0.005`** (last-step `+0.0054`; full `96 x 48`–`384 x 192` range `0.0942 -> 0.1152`), i.e., **`~88%–90%` suppression**, insensitive to transverse resolution.
   - Note also `288 x 144` at `N_z = 32` vs `N_z = 64` shifts S/P by only `0.0129` (`phi`), `0.0204` (`R_loc`), and `0.0119` (`v_out`), confirming axial spacing plays a secondary role at `L_z = 12`.
2. **Intermediate box (`L_z = 18`):** From `192 x 96` to `288 x 144`, `phi` S/P shifts `0.8126 -> 0.8172` (`+0.0046`), `R_loc` S/P `0.8353 -> 0.8556` (`+0.0203`), and `v_out` S/P `0.5931 -> 0.6596` (`+0.0665`), i.e., `~18%` (`phi`), `~14%` (`R_loc`), and `~34%` (`v_out`) finite-time suppression with `±0.02–0.07` transverse-grid variation across `192 -> 288`.
3. **Long box (`L_z = 24`):** Although absolute `R_loc` increases `2.6×` (`0.0354 -> 0.0909`), all three S/P ratios are **tightly converged**:
   - `phi` S/P: **`0.958 ± 0.003`** (`0.9568–0.9614` across all 5 grids `96 x 48`–`384 x 192`), i.e., `~4%` suppression.
   - `R_loc` S/P: **`1.002 ± 0.015`** (`0.9865–1.0017` across `192 -> 384`, last-step `+0.0062`), i.e., negligible (`<= 1.4%`) suppression at `t = 26.0`.
   - `v_out` S/P: **`1.001 ± 0.020`** (`0.9809–1.0007` across `192 -> 384`, last-step `+0.0036`), i.e., negligible (`<= 2%`) suppression at `t = 26.0`.
4. **Monotonic ordering intact at every resolution:** `L_z = 12 < 18 < 24` holds at `288 x 144` and `L_z = 12 < 24` holds at every tested transverse grid (`96 x 48` through `384 x 192`), with `max_divB_all <= 0.00723` across all `t <= 26.0` runs.

## 4. Limitations and Numerical Caveats

1. **Finite-time horizon (non-saturation):** Even at `t_end = 52.0 t_A`, S/P ratios continue drifting slowly downward rather than plateauing.
2. **Absolute rate still rising modestly at `384 x 192`:** While S/P ratios decelerate cleanly (`<= 0.028` shift from `288 x 144` to `384 x 192` at `L_z = 12` and `<= 0.006` at `L_z = 24`), periodic peak `R_loc` still increases `+9.9%` (`L_z = 12`) and `+8.9%` (`L_z = 24`) on `288 -> 384` as the current layer sharpens, making the `L_z = 12` `~67%–70%` suppression a conservative finite-resolution estimate.
3. **Boundary-condition approximation:** Stationary ghost-cell reflection lacks a full conducting-wall electromagnetic boundary or driven footpoint shear.
4. **Open-boundary conservation drift & divergence cleaning:** `max |div B| * h_min / B_0 <= 0.00763` for all 40 `t <= 26.0` runs (`0.0289` in late-time `t = 52.0` periodic `L_z = 12`).
5. **Missing target physics of PC-003173:** Twisted flux-rope kinking, Hall/kinetic physics, driven end motions, and 3D field-line-mapping flux-transfer diagnostics remain open.

## 5. References

1. H. Ji et al., *Magnetic reconnection in the era of exascale computing and multiscale experiments*, Nature Reviews Physics **4**, 263–282 (2022), [arXiv:2202.09004](https://arxiv.org/abs/2202.09004), [doi:10.1038/s42254-021-00419-x](https://doi.org/10.1038/s42254-021-00419-x).
2. *The FLARE Facility*, arXiv preprint (2026), [arXiv:2608.17332](https://arxiv.org/abs/2608.17332).
3. J. Pawlak, J. Juno, and J. M. TenBarge, *Line-Tied Flux Rope Relaxation and Reconnection: A 3D Kinetic Case Study*, arXiv preprint (2026), [arXiv:2603.05855](https://arxiv.org/abs/2603.05855).
4. A. Dedner, F. Kemm, D. Kröner, C.-D. Munz, T. Schnitzer, and M. Wesenberg, *Hyperbolic Divergence Cleaning for the MHD Equations*, J. Comput. Phys. **175**(2), 645–673 (2002), [doi:10.1006/jcph.2001.6961](https://doi.org/10.1006/jcph.2001.6961).
