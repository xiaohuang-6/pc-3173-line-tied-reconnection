# PC-3173: Stationary Line-Tying vs Periodic Ends in 3D Resistive-MHD Reconnection

**Status:** Partial computational sensitivity study (does **not** fully resolve PC-003173).

This repository packages a reproducible **48-run** sensitivity study comparing stationary line-tied vs periodic axial boundaries in 3D compressible resistive MHD (`d_i = 0`, `B_g = 0.7`, `ell_x = 4.0`, `L_z in {6, 12, 18, 24}`): 8 baseline runs (`192 x 96 x 64`, `t_end = 26.0`), 8 extended-horizon runs (`192 x 96 x 64`, `t_end = 52.0`), 8 axial-resolution runs (`N_z = 128, 256`, matched `dz = 0.09375`), and **24 transverse-resolution runs (`96 x 48` through `384 x 192`, 4× transverse refinement)**.

## Key Findings (finite-time result with grid uncertainty)

### Transverse resolution convergence at `t = 26.0` (`N_z = 64`, `384 x 192` finest grid)

| `L_z` | Grid | `dx = dy` | `phi` P / S (S/P) | `R_loc` P / S (S/P) | `R_loc` S/P (`t≈24`) | `v_out` P / S (S/P) |
|---:|---|---:|---:|---:|---:|---:|
| 12.0 | `96 x 48 x 64` | 0.3333 | 0.18820 / 0.10420 (0.5537) | 0.03807 / 0.02160 (0.5674) | 0.5470 | 0.5868 / 0.0553 (0.0942) |
| 12.0 | `144 x 72 x 64` | 0.2222 | 0.27624 / 0.12364 (0.4476) | 0.05600 / 0.02611 (0.4663) | 0.4432 | 0.7726 / 0.0790 (0.1022) |
| 12.0 | `192 x 96 x 64` | 0.1667 | 0.34489 / 0.13451 (0.3900) | 0.06989 / 0.02886 (0.4129) | 0.3957 | 0.8878 / 0.0912 (0.1028) |
| 12.0 | `288 x 144 x 64` | 0.1111 | 0.43693 / 0.14280 (0.3268) | 0.08752 / 0.03121 (0.3565) | 0.3540 | 1.0146 / 0.1114 (0.1098) |
| 12.0 | `384 x 192 x 64` | 0.0833 | 0.48782 / 0.14563 (0.2985) | 0.09621 / 0.03192 (0.3318) | 0.3376 | 1.0900 / 0.1256 (0.1152) |
| 18.0 | `192 x 96 x 64` | 0.1667 | 0.36457 / 0.29626 (0.8126) | 0.06891 / 0.05757 (0.8353) | 0.8354 | 0.7738 / 0.4590 (0.5931) |
| 18.0 | `288 x 144 x 64` | 0.1111 | 0.45211 / 0.36944 (0.8172) | 0.08551 / 0.07316 (0.8556) | 0.8462 | 0.9011 / 0.5944 (0.6596) |
| 24.0 | `96 x 48 x 64` | 0.3333 | 0.21386 / 0.20463 (0.9568) | 0.03539 / 0.03464 (0.9787) | 0.9900 | 0.3763 / 0.3307 (0.8788) |
| 24.0 | `144 x 72 x 64` | 0.2222 | 0.31130 / 0.29880 (0.9599) | 0.05381 / 0.05286 (0.9823) | 0.9884 | 0.5955 / 0.5699 (0.9569) |
| 24.0 | `192 x 96 x 64` | 0.1667 | 0.38279 / 0.36800 (0.9614) | 0.06741 / 0.06649 (0.9865) | 0.9899 | 0.7231 / 0.7093 (0.9809) |
| 24.0 | `288 x 144 x 64` | 0.1111 | 0.47092 / 0.45243 (0.9607) | 0.08353 / 0.08315 (0.9955) | 0.9960 | 0.8540 / 0.8515 (0.9971) |
| 24.0 | `384 x 192 x 64` | 0.0833 | 0.51674 / 0.49516 (0.9582) | 0.09092 / 0.09108 (1.0017) | 1.0015 | 0.9250 / 0.9256 (1.0007) |

- **Suppression magnitude with transverse uncertainty (`t = 26.0`):**
  - `L_z = 12`: **`phi` S/P = `0.299 ± 0.028`** (~70% suppression; `192→384` range `0.3900→0.2985`), **`R_loc` S/P = `0.332 ± 0.025`** (~67% suppression; `192→384` range `0.4129→0.3318`), **`v_out` S/P = `0.115 ± 0.005`** (~88% suppression). Because periodic `R_loc` is still climbing `+9.9%` on `288→384`, the `L_z = 12` suppression is a conservative lower bound.
  - `L_z = 18`: `phi` S/P `0.817 ± 0.005`, `R_loc` S/P `0.856 ± 0.020`, `v_out` S/P `0.660 ± 0.067` (`192→288`).
  - `L_z = 24`: `phi` S/P **`0.958 ± 0.003`**, `R_loc` S/P **`1.002 ± 0.015`**, `v_out` S/P **`1.001 ± 0.020`** (`192→384`), negligible suppression at `t = 26.0`.
- **Axial resolution (`dz`):** Max shift `<= 0.0059` up to `N_z = 256` (matched `dz = 0.09375`); `288 x 144` `N_z = 32` vs `64` shifts `L_z = 12` ratios by `0.012–0.020`.
- **Extended horizon (`t = 52.0`):** Strictly monotonic in `L_z` at `t = 52.0` and at equal time after Alfvén arrival `dt_arr in {15..38} t_A`; ratios have **not** saturated by `t = 52.0` (finite-time result).
- **Diagnostics verified:** `solve_trans.cpp` replays `solve.cpp` bit-for-bit on `192 x 96 x 64` (`max_err = 0.00e+00`), and fixed-box `R_loc_phys` (`|x|,|y| <= 0.5`) matches `R_loc` identically (`0.00e+00`) across all 24 new runs.

## Reproducible Verification

```sh
sh verify.sh
```

Pure Python 3 standard library only: verifies 52/52 manifest SHA-256 digests and byte counts, 48/48 runs, bit-exact replay, `R_loc_phys` agreement, and strict monotonicity across all horizons and resolutions (`check_output.txt` SHA-256: `65d86028307fba88b3583b3f13960022e29ca174254c8d4e1745de3247a64557`).

## Contents

- `proof.md`, `log.md`, `candidate.json`, `verify.py`, `verify.sh`, `check_output.txt`
- `data/` — 52 lossless `gzip -n -9` archives (~365 KiB total) indexed in `data/manifest.json`
