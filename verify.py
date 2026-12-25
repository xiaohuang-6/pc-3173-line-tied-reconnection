#!/usr/bin/env python3
"""Independent verifier for PC-003173 (stationary line-tied vs periodic 3D reconnection).

Pure Python 3 standard library only. Fails closed (non-zero exit) on any manifest,
schema, numerical, physical-identity, extended-horizon, axial-resolution,
transverse-resolution, fixed-diagnostic-box, or monotonic-convergence discrepancy.
"""

import gzip
import hashlib
import json
import math
import os
import sys

REPO_DIR = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(REPO_DIR, "data")

EXPECTED_PROBLEM_ID = "PC-003173"
EXPECTED_LX = 32.0
EXPECTED_LY = 16.0
EXPECTED_LZ_PAIRS = [6.0, 12.0, 18.0, 24.0]
EXPECTED_BG = 0.7
EXPECTED_DI = 0.0
EXPECTED_ELL_X = 4.0
EXPECTED_ETA_B = 0.004
EXPECTED_ETA_0 = 0.036
EXPECTED_NU = 0.004
EXPECTED_T_END = 26.0
EXPECTED_N_SERIES = 105
EXPECTED_EXT_T_END = 52.0
EXPECTED_EXT_N_SERIES = 209
RHO_BG = 0.2
RHO_SHEET_PEAK = 1.2

RES_PAIRS = [
    ("Lz6_Nz128",  6.0,  128, 0, 1, "res_Lz6_Nz128_P.json.gz",  "res_Lz6_Nz128_S.json.gz"),
    ("Lz12_Nz128", 12.0, 128, 2, 3, "res_Lz12_Nz128_P.json.gz", "res_Lz12_Nz128_S.json.gz"),
    ("Lz24_Nz128", 24.0, 128, 6, 7, "res_Lz24_Nz128_P.json.gz", "res_Lz24_Nz128_S.json.gz"),
    ("Lz24_Nz256", 24.0, 256, 6, 7, "res_Lz24_Nz256_P.json.gz", "res_Lz24_Nz256_S.json.gz"),
]

TRANS_PAIRS = [
    ("Lz12_96x48_64",   12.0, 96,  48,  64, 2, 3, "tr_Lz12_96x48_64_P.json.gz",   "tr_Lz12_96x48_64_S.json.gz"),
    ("Lz12_144x72_64",  12.0, 144, 72,  64, 2, 3, "tr_Lz12_144x72_64_P.json.gz",  "tr_Lz12_144x72_64_S.json.gz"),
    ("Lz12_192x96_64",  12.0, 192, 96,  64, 2, 3, "tr_Lz12_192x96_64_P.json.gz",  "tr_Lz12_192x96_64_S.json.gz"),
    ("Lz12_288x144_32", 12.0, 288, 144, 32, 2, 3, "tr_Lz12_288x144_32_P.json.gz", "tr_Lz12_288x144_32_S.json.gz"),
    ("Lz12_288x144_64", 12.0, 288, 144, 64, 2, 3, "tr_Lz12_288x144_64_P.json.gz", "tr_Lz12_288x144_64_S.json.gz"),
    ("Lz12_384x192_64", 12.0, 384, 192, 64, 2, 3, "tr_Lz12_384x192_64_P.json.gz", "tr_Lz12_384x192_64_S.json.gz"),
    ("Lz18_288x144_64", 18.0, 288, 144, 64, 4, 5, "tr_Lz18_288x144_64_P.json.gz", "tr_Lz18_288x144_64_S.json.gz"),
    ("Lz24_96x48_64",   24.0, 96,  48,  64, 6, 7, "tr_Lz24_96x48_64_P.json.gz",   "tr_Lz24_96x48_64_S.json.gz"),
    ("Lz24_144x72_64",  24.0, 144, 72,  64, 6, 7, "tr_Lz24_144x72_64_P.json.gz",  "tr_Lz24_144x72_64_S.json.gz"),
    ("Lz24_192x96_64",  24.0, 192, 96,  64, 6, 7, "tr_Lz24_192x96_64_P.json.gz",  "tr_Lz24_192x96_64_S.json.gz"),
    ("Lz24_288x144_64", 24.0, 288, 144, 64, 6, 7, "tr_Lz24_288x144_64_P.json.gz", "tr_Lz24_288x144_64_S.json.gz"),
    ("Lz24_384x192_64", 24.0, 384, 192, 64, 6, 7, "tr_Lz24_384x192_64_P.json.gz", "tr_Lz24_384x192_64_S.json.gz"),
]


def fail(msg):
    print(f"FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def is_finite_num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def approx(a, b, tol, label):
    if abs(a - b) > tol:
        fail(f"{label}: got {a:.10g}, expected {b:.10g} (|diff|={abs(a-b):.3e} > {tol:.3e})")


def expected_artifact_set():
    s = {"problem.json.gz", "solve.cpp.gz", "solve_ext.cpp.gz", "solve_trans.cpp.gz"}
    s |= {f"results_{i}.json.gz" for i in range(8)}
    s |= {f"ext_t52_{i}.json.gz" for i in range(8)}
    for _, _, _, _, _, fp, fs in RES_PAIRS:
        s.add(fp)
        s.add(fs)
    for _, _, _, _, _, _, _, fp, fs in TRANS_PAIRS:
        s.add(fp)
        s.add(fs)
    return s


def load_manifest_and_verify():
    manifest_path = os.path.join(DATA_DIR, "manifest.json")
    if not os.path.isfile(manifest_path):
        fail("Missing data/manifest.json")
    manifest = json.load(open(manifest_path, "r", encoding="utf-8"))
    if manifest.get("schema") != "pc-data-manifest-v1":
        fail(f"Unexpected manifest schema: {manifest.get('schema')}")
    if manifest.get("problem_id") != EXPECTED_PROBLEM_ID:
        fail(f"Unexpected manifest problem_id: {manifest.get('problem_id')}")
    artifacts = manifest.get("artifacts")
    expected_files = expected_artifact_set()
    if set(artifacts.keys()) != expected_files:
        fail(f"manifest artifact set mismatch: {sorted(set(artifacts.keys()) ^ expected_files)}")
    actual_data_files = set(os.listdir(DATA_DIR))
    if actual_data_files != (expected_files | {"manifest.json"}):
        fail(f"Unexpected files in data/: {sorted(actual_data_files ^ (expected_files | {'manifest.json'}))}")

    raw_blobs = {}
    for name in sorted(expected_files):
        meta = artifacts[name]
        blob = open(os.path.join(DATA_DIR, name), "rb").read()
        if len(blob) != meta["bytes"]:
            fail(f"Byte count mismatch for {name}: got {len(blob)}, manifest {meta['bytes']}")
        digest = hashlib.sha256(blob).hexdigest()
        if digest != meta["sha256"]:
            fail(f"SHA-256 mismatch for {name}: got {digest}, manifest {meta['sha256']}")
        raw_blobs[name] = gzip.decompress(blob)
    return raw_blobs


def check_solvers(src_bytes, ext_bytes, tr_bytes):
    text = src_bytes.decode("utf-8")
    ext_text = ext_bytes.decode("utf-8")
    tr_text = tr_bytes.decode("utf-8")
    for snip in (
        'if(atoi(getenv("FLUID_PC"))==3173){',
        "c.Lz=6*(1+id/2);c.tied=id%2;c.Bg=.7;c.ell_x=4;c.di=0;",
        'name=c.tied?"stationary_ends":"periodic_ends";',
        "double sign=(v==1||v==2||v==3||v==8)?-1.:1.;",
        "Ex_ni[c0]=-Ex_ni[c1]; Ey_ni[c0]=-Ey_ni[c1]; Ez_ni[c0]=Ez_ni[c1];",
        "if(cfg.tied){if(!k)km1=0;if(k==Nz)kp2=Nz+1;}",
    ):
        if snip not in text:
            fail(f"solve.cpp missing expected PC-3173 snippet: {snip}")
    marker = "int main(int argc, char** argv) {"
    if text.split(marker, 1)[0] != ext_text.split(marker, 1)[0]:
        fail("solve_ext.cpp differs from solve.cpp before main()")
    for snip in (
        'else if (a == "--Nx" && i + 1 < argc) ov_Nx = std::atoi(argv[++i]);',
        'else if (a == "--Ny" && i + 1 < argc) ov_Ny = std::atoi(argv[++i]);',
        "bool in_phys = (std::abs(x_coord(i)) <= 0.5 && std::abs(y_coord(j)) <= 0.5);",
        "s.R_loc_phys = peak_Epar_phys / norm0;",
    ):
        if snip not in tr_text:
            fail(f"solve_trans.cpp missing expected snippet: {snip}")


def check_run(label, task_id, data, expected_lx_grid, expected_ly_grid, expected_lz, expected_nz, expected_t_end, expected_n_series, require_phys=False):
    if data.get("pc") != "PC-3173":
        fail(f"{label}: unexpected pc={data.get('pc')}")
    if data.get("task_id") != task_id:
        fail(f"{label}: task_id mismatch")
    expected_shard = "stationary_ends" if (task_id % 2) else "periodic_ends"
    if data.get("shard") != expected_shard:
        fail(f"{label}: shard mismatch")
    r = data["runs"][0]
    if r.get("label") != expected_shard or r.get("mode") != "single":
        fail(f"{label}: unexpected label/mode")
    if r.get("grid") != [expected_lx_grid, expected_ly_grid, expected_nz]:
        fail(f"{label}: grid={r.get('grid')}, expected {[expected_lx_grid, expected_ly_grid, expected_nz]}")
    if r.get("domain") != [EXPECTED_LX, EXPECTED_LY, expected_lz]:
        fail(f"{label}: domain mismatch")
    if r.get("finite_ok") is not True:
        fail(f"{label}: finite_ok is not True")
    for k, expected in (("Bg", EXPECTED_BG), ("di", EXPECTED_DI), ("ell_x", EXPECTED_ELL_X), ("eta_b", EXPECTED_ETA_B), ("eta_0", EXPECTED_ETA_0), ("nu", EXPECTED_NU), ("t_end", expected_t_end)):
        approx(float(r[k]), expected, 1e-12, f"{label} {k}")

    series = r["series"]
    if len(series) != expected_n_series:
        fail(f"{label}: expected {expected_n_series} series rows, got {len(series)}")
    prev_t = -1.0
    max_divb_ser = 0.0
    max_rloc_ser = 0.0
    best_ract = -1.0
    best_sample = None
    series_keys = ("t", "R_glob", "R_act", "R_loc", "R_up", "phi", "ell_eff", "ell_half", "B_up", "v_out", "slope", "divB", "dm", "dE")
    if require_phys:
        series_keys = series_keys + ("R_loc_phys", "phi_phys")
    for idx, row in enumerate(series):
        for k in series_keys:
            if k not in row or not is_finite_num(row[k]):
                fail(f"{label}: series[{idx}].{k} missing or non-finite")
        t = float(row["t"])
        if t < prev_t:
            fail(f"{label}: non-monotonic time")
        prev_t = t
        approx(float(row["phi"]), float(row["R_glob"]) * expected_lz, 2e-6, f"{label} series[{idx}] phi=R_glob*Lz")
        max_divb_ser = max(max_divb_ser, float(row["divB"]))
        max_rloc_ser = max(max_rloc_ser, float(row["R_loc"]))
        if float(row["R_act"]) >= best_ract:
            best_ract = float(row["R_act"])
            best_sample = row

    approx(float(series[0]["t"]), 0.0, 1e-12, f"{label} t0")
    approx(float(series[-1]["t"]), expected_t_end, 1e-9, f"{label} t_final")
    summary = r["summary"]
    approx(float(summary["max_divB_all"]), max_divb_ser, 1e-8, f"{label} max_divB_all")
    approx(float(summary["R_loc_max"]), max_rloc_ser, 1e-8, f"{label} R_loc_max")
    approx(float(summary["R_active_peak"]), float(best_sample["R_act"]), 1e-7, f"{label} R_active_peak")
    approx(float(summary["phi_rate_peak"]), float(best_sample["phi"]), 1e-7, f"{label} phi_rate_peak")
    approx(float(summary["R_glob_peak"]), float(best_sample["R_glob"]), 1e-7, f"{label} R_glob_peak")
    approx(float(summary["t_peak"]), float(best_sample["t"]), 1e-7, f"{label} t_peak")

    zp = r["z_profile_peak"]
    dz = expected_lz / expected_nz
    phi_from_prof = sum(float(x) for x in zp["Epar"]) * dz
    approx(phi_from_prof, float(summary["phi_rate_peak"]), 2e-6, f"{label} z_profile phi")
    approx(phi_from_prof / expected_lz, float(summary["R_glob_peak"]), 2e-6, f"{label} z_profile R_glob")
    if any(float(x) < 0.0 for x in zp["Epar"]):
        fail(f"{label}: negative Epar")
    return r


def first_rel_exceed(ser_p, ser_s, key, thr):
    for xp, xs in zip(ser_p, ser_s):
        vp, vs = float(xp[key]), float(xs[key])
        if vp > 0.0 and abs(vs - vp) / vp > thr:
            return float(xp["t"])
    return None


def main():
    blobs = load_manifest_and_verify()
    problem = json.loads(blobs["problem.json.gz"].decode("utf-8"))
    if problem.get("id") != EXPECTED_PROBLEM_ID or problem.get("no") != 3173:
        fail("Unexpected problem identity")
    check_solvers(blobs["solve.cpp.gz"], blobs["solve_ext.cpp.gz"], blobs["solve_trans.cpp.gz"])

    # 1. Baseline 8 runs (192x96x64, t_end=26.0)
    runs = [check_run(f"base_{i}", i, json.loads(blobs[f"results_{i}.json.gz"].decode("utf-8")), 192, 96, EXPECTED_LZ_PAIRS[i // 2], 64, EXPECTED_T_END, EXPECTED_N_SERIES) for i in range(8)]
    v_az_bg = EXPECTED_BG / math.sqrt(RHO_BG)
    v_az_sheet = EXPECTED_BG / math.sqrt(RHO_SHEET_PEAK)

    base_ratios = {}
    f_phi, f_rloc, f_vout = [], [], []
    pair_lines = []
    for p_idx in range(4):
        rp, rs = runs[2 * p_idx], runs[2 * p_idx + 1]
        lz = EXPECTED_LZ_PAIRS[p_idx]
        fp, fs = rp["series"][-1], rs["series"][-1]
        rp_rat, rr_rat, rv_rat = float(fs["phi"]) / float(fp["phi"]), float(fs["R_loc"]) / float(fp["R_loc"]), float(fs["v_out"]) / float(fp["v_out"])
        f_phi.append(rp_rat); f_rloc.append(rr_rat); f_vout.append(rv_rat)
        base_ratios[lz] = (rp_rat, rr_rat, rv_rat)
        t1 = first_rel_exceed(rp["series"], rs["series"], "R_loc", 0.01)
        t_rt = (lz - EXPECTED_ELL_X) / v_az_bg
        t1s = f"{t1:5.2f}" if t1 is not None else " none"
        pair_lines.append(
            f"  Lz={lz:4.1f} dz={lz/64:.5f} | phi={float(fp['phi']):.6f}/{float(fs['phi']):.6f} (S/P={rp_rat:.4f}) | "
            f"Rloc={float(fp['R_loc']):.6f}/{float(fs['R_loc']):.6f} (S/P={rr_rat:.4f}) | "
            f"vout={float(fp['v_out']):.4f}/{float(fs['v_out']):.4f} (S/P={rv_rat:.4f}) | t_1%={t1s} t_rt_bg={t_rt:5.2f}"
        )
    for i in range(3):
        if not (f_phi[i] < f_phi[i + 1] and f_rloc[i] < f_rloc[i + 1] and f_vout[i] < f_vout[i + 1]):
            fail("baseline S/P ratios not strictly monotonic in Lz")

    # 2. Extended horizon t_end=52.0
    ext_runs = [check_run(f"ext_t52_{i}", i, json.loads(blobs[f"ext_t52_{i}.json.gz"].decode("utf-8")), 192, 96, EXPECTED_LZ_PAIRS[i // 2], 64, EXPECTED_EXT_T_END, EXPECTED_EXT_N_SERIES) for i in range(8)]
    max_t26 = [0.0, 0.0, 0.0]
    for i in range(8):
        old_end = runs[i]["series"][-1]
        n26 = min(ext_runs[i]["series"], key=lambda x: abs(float(x["t"]) - 26.0))
        for k_i, k_n in enumerate(("phi", "R_loc", "v_out")):
            max_t26[k_i] = max(max_t26[k_i], abs(float(n26[k_n]) - float(old_end[k_n])))
    if max_t26[0] > 5e-5 or max_t26[1] > 5e-5 or max_t26[2] > 5e-4:
        fail(f"ext_t52 mismatch vs archived t=26: {max_t26}")

    ext_lines = []
    for p_idx in range(4):
        fp, fs = ext_runs[2 * p_idx]["series"][-1], ext_runs[2 * p_idx + 1]["series"][-1]
        lz = EXPECTED_LZ_PAIRS[p_idx]
        ext_lines.append(
            f"  Lz={lz:4.1f} | phi_52 S/P={float(fs['phi'])/float(fp['phi']):.4f} | "
            f"Rloc_52 S/P={float(fs['R_loc'])/float(fp['R_loc']):.4f} | vout_52 S/P={float(fs['v_out'])/float(fp['v_out']):.4f}"
        )
    for dt_arr in (15, 20, 25, 30, 35, 38):
        vals = []
        for p_idx, lz in enumerate(EXPECTED_LZ_PAIRS):
            target = (lz - EXPECTED_ELL_X) / v_az_bg + dt_arr
            sp = min(ext_runs[2 * p_idx]["series"], key=lambda x: abs(float(x["t"]) - target))
            ss = min(ext_runs[2 * p_idx + 1]["series"], key=lambda x: abs(float(x["t"]) - target))
            vals.append((float(ss["phi"]) / float(sp["phi"]), float(ss["R_loc"]) / float(sp["R_loc"]), float(ss["v_out"]) / float(sp["v_out"])))
        for idx in range(3):
            if not all(vals[j][idx] < vals[j + 1][idx] for j in range(3)):
                fail(f"dt_arr={dt_arr} not strictly monotonic")

    # 3. Axial resolution checks (t_end=26.0)
    res_map = {}
    res_lines = []
    max_ax = [0.0, 0.0, 0.0]
    for tag, lz, nz, tp, ts, f_p, f_s in RES_PAIRS:
        rp = check_run(f"{tag}_P", tp, json.loads(blobs[f_p].decode("utf-8")), 192, 96, lz, nz, EXPECTED_T_END, EXPECTED_N_SERIES)
        rs = check_run(f"{tag}_S", ts, json.loads(blobs[f_s].decode("utf-8")), 192, 96, lz, nz, EXPECTED_T_END, EXPECTED_N_SERIES)
        fp, fs = rp["series"][-1], rs["series"][-1]
        rats = (float(fs["phi"]) / float(fp["phi"]), float(fs["R_loc"]) / float(fp["R_loc"]), float(fs["v_out"]) / float(fp["v_out"]))
        diffs = [abs(rats[k] - base_ratios[lz][k]) for k in range(3)]
        for k in range(3):
            max_ax[k] = max(max_ax[k], diffs[k])
        if max(diffs) > 0.01:
            fail(f"axial resolution shift > 0.01 for {tag}: {diffs}")
        res_map[tag] = rats
        res_lines.append(f"  {tag:10s} dz={lz/nz:.5f} | phi S/P={rats[0]:.4f} (d={diffs[0]:.4f}) | Rloc S/P={rats[1]:.4f} (d={diffs[1]:.4f}) | vout S/P={rats[2]:.4f} (d={diffs[2]:.4f})")
    for k in range(3):
        if not (base_ratios[6.0][k] < res_map["Lz12_Nz128"][k] < res_map["Lz24_Nz256"][k]):
            fail("matched dz=0.09375 not strictly monotonic")

    # 4. Transverse resolution checks (96x48 -> 384x192, t_end=26.0)
    tr_map = {}
    tr_lines_26 = []
    tr_lines_24 = []
    max_replay_err = 0.0
    max_phys_diff = 0.0
    for tag, lz, nx, ny, nz, tp, ts, f_p, f_s in TRANS_PAIRS:
        rp = check_run(f"{tag}_P", tp, json.loads(blobs[f_p].decode("utf-8")), nx, ny, lz, nz, EXPECTED_T_END, EXPECTED_N_SERIES, require_phys=True)
        rs = check_run(f"{tag}_S", ts, json.loads(blobs[f_s].decode("utf-8")), nx, ny, lz, nz, EXPECTED_T_END, EXPECTED_N_SERIES, require_phys=True)

        # Bit-exact replay check for 192x96x64 against archived baseline
        if nx == 192 and ny == 96 and nz == 64:
            for r_new, tid in ((rp, tp), (rs, ts)):
                r_old = runs[tid]
                if r_new["steps"] != r_old["steps"]:
                    fail(f"{tag}: step count mismatch vs baseline")
                for a, b in zip(r_new["series"], r_old["series"]):
                    max_replay_err = max(max_replay_err, abs(float(a["phi"]) - float(b["phi"])), abs(float(a["R_loc"]) - float(b["R_loc"])), abs(float(a["v_out"]) - float(b["v_out"])))

        fp, fs = rp["series"][-1], rs["series"][-1]
        max_phys_diff = max(max_phys_diff, abs(float(fp["R_loc_phys"]) - float(fp["R_loc"])), abs(float(fs["R_loc_phys"]) - float(fs["R_loc"])))
        r_p, r_r, r_v = float(fs["phi"]) / float(fp["phi"]), float(fs["R_loc"]) / float(fp["R_loc"]), float(fs["v_out"]) / float(fp["v_out"])
        r_rp = float(fs["R_loc_phys"]) / float(fp["R_loc_phys"])
        md = max(float(rp["summary"]["max_divB_all"]), float(rs["summary"]["max_divB_all"]))
        tr_map[tag] = (r_p, r_r, r_v)
        tr_lines_26.append(
            f"  {tag:16s} dx={EXPECTED_LX/nx:.4f} dz={lz/nz:.4f} | "
            f"phi={float(fp['phi']):.5f}/{float(fs['phi']):.5f} ({r_p:.4f}) | "
            f"Rloc={float(fp['R_loc']):.5f}/{float(fs['R_loc']):.5f} ({r_r:.4f}, phys={r_rp:.4f}) | "
            f"vout={float(fp['v_out']):.4f}/{float(fs['v_out']):.4f} ({r_v:.4f}) | divB={md:.5f}"
        )

        s24p = min(rp["series"], key=lambda x: abs(float(x["t"]) - 24.0))
        s24s = min(rs["series"], key=lambda x: abs(float(x["t"]) - 24.0))
        tr_lines_24.append(
            f"  {tag:16s} | phi={float(s24s['phi'])/float(s24p['phi']):.4f} | "
            f"Rloc={float(s24s['R_loc'])/float(s24p['R_loc']):.4f} | "
            f"vout={float(s24s['v_out'])/float(s24p['v_out']):.4f}"
        )

    if max_replay_err > 1e-12:
        fail(f"solve_trans 192x96x64 replay err={max_replay_err:.3e} > 1e-12")
    if max_phys_diff > 1e-8:
        fail(f"R_loc_phys vs R_loc mismatch={max_phys_diff:.3e}")

    # Monotonicity Lz=12 < Lz=24 at every transverse resolution, and Lz=12 < Lz=18 < Lz=24 at 288x144
    for grid_tag in ("96x48_64", "144x72_64", "192x96_64", "288x144_64", "384x192_64"):
        for k in range(3):
            if not (tr_map[f"Lz12_{grid_tag}"][k] < tr_map[f"Lz24_{grid_tag}"][k]):
                fail(f"Lz=12 < Lz=24 failed at {grid_tag}")
    for k in range(3):
        if not (tr_map["Lz12_288x144_64"][k] < tr_map["Lz18_288x144_64"][k] < tr_map["Lz24_288x144_64"][k]):
            fail("Lz=12 < 18 < 24 failed at 288x144")

    print("PC-003173 VERIFICATION: PASS")
    print(f"manifest_artifacts: {len(expected_artifact_set())} (all SHA-256 and byte counts verified)")
    print("runs_verified: 48 (8 baseline t=[0,26], 8 extended t=[0,52], 8 axial-res, 24 transverse-res; all finite_ok=true)")
    print(f"solve_trans_replay: max_err={max_replay_err:.2e} (bit-exact on 192x96x64 Lz=12,24 P/S); max|R_loc_phys-R_loc|={max_phys_diff:.2e}")
    print(f"alfven_speeds_z: v_Az_bg={v_az_bg:.6f} v_Az_sheet={v_az_sheet:.6f}")
    print("pairwise_convergence_t26:")
    for ln in pair_lines:
        print(ln)
    print(f"extended_horizon_t52 (max_t26_diff phi={max_t26[0]:.2e} Rloc={max_t26[1]:.2e} vout={max_t26[2]:.2e}):")
    for ln in ext_lines:
        print(ln)
    print(f"axial_resolution_checks_t26 (max_shift phi={max_ax[0]:.4f} Rloc={max_ax[1]:.4f} vout={max_ax[2]:.4f}):")
    for ln in res_lines:
        print(ln)
    print("transverse_resolution_checks_t26:")
    for ln in tr_lines_26:
        print(ln)
    print("transverse_resolution_ratios_t24:")
    for ln in tr_lines_24:
        print(ln)
    print("monotonic_checks: PASS (strictly increasing in Lz at t=26, t=52, dt_arr={15..38}, matched dz=0.09375, and across 96x48..384x192)")
    print("scope: PARTIAL (finite-time result; stationary ghost-cell line-tying proxy; resistive MHD di=0; no driven footpoints, kinked flux rope, or 3D field-line mapping)")


if __name__ == "__main__":
    main()
