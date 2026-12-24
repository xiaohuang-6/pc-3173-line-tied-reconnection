# Verification and Packaging Log — PC-003173

## Archived Dataset

All 27 artifacts were losslessly gzipped (`mtime=0`, level 9) into `data/` and indexed with SHA-256 digests and exact byte counts in `data/manifest.json`:

- Baseline (10 files): `problem.json.gz`, `solve.cpp.gz`, `results_0.json.gz`–`results_7.json.gz` (`N_z = 64`, `t_end = 26.0`, `105` snapshots).
- Extended horizon (9 files): `solve_ext.cpp.gz` (CLI overrides only; identical to `solve.cpp.gz` before `main()`), `ext_t52_0.json.gz`–`ext_t52_7.json.gz` (`N_z = 64`, `t_end = 52.0`, `209` snapshots).
- Axial resolution checks (8 files): `res_Lz6_Nz128_{P,S}.json.gz`, `res_Lz12_Nz128_{P,S}.json.gz`, `res_Lz24_Nz128_{P,S}.json.gz`, `res_Lz24_Nz256_{P,S}.json.gz` (`t_end = 26.0`, `105` snapshots).

No scheduler scripts, compiled binaries, or job log files are included.

## Extended & Resolution Run Summary

- Extended `t_end = 52.0` runs reproduce archived `t = 26.0` values to `max |dphi| = 3.60e-05`, `max |dR_loc| = 1.40e-05`, `max |dv_out| = 2.84e-04`.
- At `t = 52.0`, S/P ratios remain strictly increasing with `L_z` (`phi`: `0.1738 -> 0.2645 -> 0.5618 -> 0.7826`; `R_loc`: `0.1686 -> 0.2748 -> 0.6718 -> 0.9217`; `v_out`: `0.0275 -> 0.0378 -> 0.3057 -> 0.8100`), though they have not saturated to a steady state.
- At equal time after background Alfvén arrival `dt_arr in {15, 20, 25, 30, 35, 38} t_A`, all three S/P ratios increase strictly monotonically with `L_z`.
- Axial resolution checks at `t = 26.0` show max S/P shifts vs `N_z = 64` of `0.0049` (`phi`), `0.0059` (`R_loc`), and `0.0048` (`v_out`); at matched `dz = 0.09375` (`Lz = 6/12/24`, `Nz = 64/128/256`), `phi` S/P = `0.2204 -> 0.3950 -> 0.9613`, `R_loc` S/P = `0.2195 -> 0.4188 -> 0.9885`, and `v_out` S/P = `0.0482 -> 0.1075 -> 0.9851`.

## Verification Checks

1. Two consecutive runs of `sh verify.sh` confirmed byte-identical stdout; output saved to `check_output.txt` (SHA-256 `2aa258b417f6d3a6ef2f688c8e81ddd9541545e22665da3c277337a5b5c441dd`).
2. Verified all 27/27 manifest digests, `solve_ext.cpp` equivalence before `main()`, all 24 runs (`phi = R_glob * L_z`, `sum(Epar)*dz = phi`, `finite_ok = true`), and strict monotonicity across `t=26`, `t=52`, `dt_arr={15,20,25,30,35,38}`, and matched `dz=0.09375`.
3. Citations verified against arXiv/publisher metadata: `arXiv:2202.09004`, `arXiv:2608.17332`, `arXiv:2603.05855`, `doi:10.1006/jcph.2001.6961`.
