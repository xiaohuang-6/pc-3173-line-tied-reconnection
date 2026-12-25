# Run and Verification Log (PC-003173)

## Revision 2 (transverse resolution convergence `96 x 48` through `384 x 192`, `24` new runs)

- Added `data/solve_trans.cpp.gz` extending `solve_ext.cpp.gz` with only `--Nx`, `--Ny` CLI overrides and fixed-physical-box (`|x|, |y| <= 0.5`) diagnostics `R_loc_phys` and `phi_phys`.
- Verified bit-exact replay against archived `192 x 96 x 64` baselines (`L_z = 12, 24`, P and S): `max |dphi| = max |dR_loc| = max |dv_out| = 0.00e+00`, identical step counts.
- Verified `max |R_loc_phys - R_loc| = 0.00e+00` across all 24 new runs.
- Executed 24 transverse-resolution runs (`t_end = 26.0`, `diag_dt = 0.25`, all `finite_ok = true`, `max_divB_all <= 0.00723`):
  - `L_z = 12`, `N_z = 64`: `96x48`, `144x72`, `192x96`, `288x144`, `384x192` (+ `288x144x32`).
  - `L_z = 18`, `N_z = 64`: `288x144`.
  - `L_z = 24`, `N_z = 64`: `96x48`, `144x72`, `192x96`, `288x144`, `384x192`.
- Rebuilt `data/manifest.json` (52 artifacts, ~365 KiB compressed) and expanded `verify.py` to check all 48 runs, bit-exact replay, fixed-box agreement, and monotonicity across all transverse grids.
- Verified `sh verify.sh` byte-identical across 2 consecutive runs (`check_output.txt` SHA-256 `65d86028307fba88b3583b3f13960022e29ca174254c8d4e1745de3247a64557`).

## Revision 1 (extended horizon `t_end = 52.0` & axial resolution up to `N_z = 256`)

- Ran 8 extended-horizon `t_end = 52.0` runs and 8 axial-resolution runs (`L_z = 6/12/24` matched `dz = 0.09375`, max shift `<= 0.0059`).

## Baseline

- 8 baseline `192 x 96 x 64` runs (`t_end = 26.0`, `L_z in {6, 12, 18, 24}`, P and S).
