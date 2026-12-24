# Verification and Packaging Log — PC-003173

## Archived Dataset

All 10 raw inputs were losslessly gzipped (`mtime=0`, level 9) into `data/` and indexed with SHA-256 digests and exact byte counts in `data/manifest.json`:

- `problem.json.gz` (problem statement and metadata for `PC-003173`)
- `solve.cpp.gz` (3D compressible resistive-Hall MHD solver adapted from PC-1310 with `FLUID_PC=3173` selector)
- `results_0.json.gz`–`results_7.json.gz` (8 paired runs: even = `periodic_ends`, odd = `stationary_ends`, `L_z in {6, 12, 18, 24}`)

No scheduler scripts, compiled binaries, or job log files are included.

## Run Inventory

| Task ID | Shard | `L_z` | Grid | Steps | `t_final` | `finite_ok` | `max_divB_all` | Wall (s) |
|---:|---|---:|---|---:|---:|:---:|---:|---:|
| 0 | `periodic_ends` | 6.0 | `[192, 96, 64]` | 3746 | 26.0 | true | 0.007633 | 197.44 |
| 1 | `stationary_ends` | 6.0 | `[192, 96, 64]` | 3509 | 26.0 | true | 0.005542 | 651.99 |
| 2 | `periodic_ends` | 12.0 | `[192, 96, 64]` | 1955 | 26.0 | true | 0.007204 | 95.53 |
| 3 | `stationary_ends` | 12.0 | `[192, 96, 64]` | 1965 | 26.0 | true | 0.006816 | 92.27 |
| 4 | `periodic_ends` | 18.0 | `[192, 96, 64]` | 1935 | 26.0 | true | 0.004610 | 170.80 |
| 5 | `stationary_ends` | 18.0 | `[192, 96, 64]` | 1950 | 26.0 | true | 0.003849 | 226.98 |
| 6 | `periodic_ends` | 24.0 | `[192, 96, 64]` | 1934 | 26.0 | true | 0.003300 | 209.22 |
| 7 | `stationary_ends` | 24.0 | `[192, 96, 64]` | 1935 | 26.0 | true | 0.003230 | 100.31 |

## Verification Checks

1. `chmod +x verify.sh` and two consecutive runs of `sh verify.sh` compared byte-for-byte; output saved to `check_output.txt`.
2. Fail-closed tamper tests temporarily executed and reverted (manifest hash mismatch, missing artifact, extra file in `data/`, corrupt gzip, non-finite summary value, broken `phi = R_glob * L_z` identity).
3. Citation check against arXiv/publisher metadata for `arXiv:2202.09004` (`doi:10.1038/s42254-021-00419-x`), `arXiv:2608.17332`, `arXiv:2603.05855`, and `doi:10.1006/jcph.2001.6961`.
4. Privacy/leak scan across all repository files (including decompressed text of `data/*.gz`) and the drafted issue body.
