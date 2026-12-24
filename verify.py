#!/usr/bin/env python3
"""Independent verifier for PC-003173 (stationary line-tied vs periodic 3D reconnection).

Pure Python 3 standard library only. Fails closed (non-zero exit) on any manifest,
schema, numerical, physical-identity, or monotonic-convergence discrepancy.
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
EXPECTED_GRID = [192, 96, 64]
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
RHO_BG = 0.2
RHO_SHEET_PEAK = 1.2


def fail(msg):
    print(f"FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def is_finite_num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def approx(a, b, tol, label):
    if abs(a - b) > tol:
        fail(f"{label}: got {a:.10g}, expected {b:.10g} (|diff|={abs(a-b):.3e} > {tol:.3e})")


def load_manifest_and_verify():
    manifest_path = os.path.join(DATA_DIR, "manifest.json")
    if not os.path.isfile(manifest_path):
        fail("Missing data/manifest.json")
    try:
        with open(manifest_path, "r", encoding="utf-8") as fh:
            manifest = json.load(fh)
    except Exception as exc:
        fail(f"Could not parse data/manifest.json: {exc}")

    if manifest.get("schema") != "pc-data-manifest-v1":
        fail(f"Unexpected manifest schema: {manifest.get('schema')}")
    if manifest.get("problem_id") != EXPECTED_PROBLEM_ID:
        fail(f"Unexpected manifest problem_id: {manifest.get('problem_id')}")

    artifacts = manifest.get("artifacts")
    if not isinstance(artifacts, dict):
        fail("manifest.artifacts is not a dict")

    expected_files = {"problem.json.gz", "solve.cpp.gz"} | {
        f"results_{i}.json.gz" for i in range(8)
    }
    if set(artifacts.keys()) != expected_files:
        fail(f"manifest artifact set mismatch: {sorted(artifacts.keys())}")

    # Ensure no unexpected extra files live in data/
    actual_data_files = set(os.listdir(DATA_DIR))
    allowed_data_files = expected_files | {"manifest.json"}
    if actual_data_files != allowed_data_files:
        fail(f"Unexpected files in data/: {sorted(actual_data_files ^ allowed_data_files)}")

    raw_blobs = {}
    for name in sorted(expected_files):
        meta = artifacts[name]
        if not isinstance(meta, dict) or "sha256" not in meta or "bytes" not in meta:
            fail(f"Malformed manifest entry for {name}")
        path = os.path.join(DATA_DIR, name)
        if not os.path.isfile(path):
            fail(f"Missing artifact {path}")
        blob = open(path, "rb").read()
        if len(blob) != meta["bytes"]:
            fail(f"Byte count mismatch for {name}: got {len(blob)}, manifest {meta['bytes']}")
        digest = hashlib.sha256(blob).hexdigest()
        if digest != meta["sha256"]:
            fail(f"SHA-256 mismatch for {name}: got {digest}, manifest {meta['sha256']}")
        try:
            raw_blobs[name] = gzip.decompress(blob)
        except Exception as exc:
            fail(f"Could not decompress {name}: {exc}")

    return raw_blobs


def check_solve_cpp(src_bytes):
    text = src_bytes.decode("utf-8")
    required_snippets = [
        "if(atoi(getenv(\"FLUID_PC\"))==3173){",
        "c.Lz=6*(1+id/2);c.tied=id%2;c.Bg=.7;c.ell_x=4;c.di=0;",
        "name=c.tied?\"stationary_ends\":\"periodic_ends\";",
        "double sign=(v==1||v==2||v==3||v==8)?-1.:1.;",
        "Ex_ni[c0]=-Ex_ni[c1]; Ey_ni[c0]=-Ey_ni[c1]; Ez_ni[c0]=Ez_ni[c1];",
        "if(cfg.tied){if(!k)km1=0;if(k==Nz)kp2=Nz+1;}",
    ]
    for snip in required_snippets:
        if snip not in text:
            fail(f"solve.cpp missing expected PC-3173 implementation snippet: {snip}")


def check_run(task_id, data):
    if data.get("pc") != "PC-3173":
        fail(f"task {task_id}: unexpected pc={data.get('pc')}")
    if data.get("task_id") != task_id:
        fail(f"task {task_id}: task_id field is {data.get('task_id')}")
    expected_tied = bool(task_id % 2)
    expected_shard = "stationary_ends" if expected_tied else "periodic_ends"
    if data.get("shard") != expected_shard:
        fail(f"task {task_id}: shard={data.get('shard')}, expected {expected_shard}")
    if data.get("n_runs") != 1 or not isinstance(data.get("runs"), list) or len(data["runs"]) != 1:
        fail(f"task {task_id}: expected exactly 1 run")

    r = data["runs"][0]
    expected_lz = 6.0 * (1 + task_id // 2)
    if r.get("label") != expected_shard:
        fail(f"task {task_id}: label={r.get('label')}, expected {expected_shard}")
    if r.get("mode") != "single":
        fail(f"task {task_id}: mode={r.get('mode')}, expected 'single'")
    if r.get("grid") != EXPECTED_GRID:
        fail(f"task {task_id}: grid={r.get('grid')}, expected {EXPECTED_GRID}")
    if r.get("domain") != [EXPECTED_LX, EXPECTED_LY, expected_lz]:
        fail(f"task {task_id}: domain={r.get('domain')}, expected {[EXPECTED_LX, EXPECTED_LY, expected_lz]}")
    if r.get("finite_ok") is not True:
        fail(f"task {task_id}: finite_ok is not True")

    for k, expected in [
        ("Bg", EXPECTED_BG),
        ("di", EXPECTED_DI),
        ("ell_x", EXPECTED_ELL_X),
        ("eta_b", EXPECTED_ETA_B),
        ("eta_0", EXPECTED_ETA_0),
        ("nu", EXPECTED_NU),
        ("t_end", EXPECTED_T_END),
    ]:
        val = r.get(k)
        if not is_finite_num(val):
            fail(f"task {task_id}: non-finite {k}={val}")
        approx(float(val), expected, 1e-12, f"task {task_id} {k}")

    steps = r.get("steps")
    if not isinstance(steps, int) or isinstance(steps, bool) or steps <= 0:
        fail(f"task {task_id}: invalid steps={steps}")

    series = r.get("series")
    if not isinstance(series, list) or len(series) != EXPECTED_N_SERIES:
        fail(f"task {task_id}: expected {EXPECTED_N_SERIES} series rows, got {len(series) if isinstance(series, list) else 'non-list'}")

    prev_t = -1.0
    max_divb_ser = 0.0
    max_rloc_ser = 0.0
    best_ract = -1.0
    best_sample = None
    series_keys = ("t", "R_glob", "R_act", "R_loc", "R_up", "phi", "ell_eff", "ell_half", "B_up", "v_out", "slope", "divB", "dm", "dE")
    for idx, row in enumerate(series):
        if not isinstance(row, dict):
            fail(f"task {task_id}: series[{idx}] is not a dict")
        for k in series_keys:
            if k not in row or not is_finite_num(row[k]):
                fail(f"task {task_id}: series[{idx}].{k} missing or non-finite")
        t = float(row["t"])
        if t < prev_t:
            fail(f"task {task_id}: non-monotonic time at series[{idx}]: {t} < {prev_t}")
        prev_t = t
        # Physical identity: phi == R_glob * Lz
        approx(float(row["phi"]), float(row["R_glob"]) * expected_lz, 2e-6, f"task {task_id} series[{idx}] phi=R_glob*Lz")
        if float(row["divB"]) > max_divb_ser:
            max_divb_ser = float(row["divB"])
        if float(row["R_loc"]) > max_rloc_ser:
            max_rloc_ser = float(row["R_loc"])
        if float(row["R_act"]) >= best_ract:
            best_ract = float(row["R_act"])
            best_sample = row

    approx(float(series[0]["t"]), 0.0, 1e-12, f"task {task_id} t0")
    approx(float(series[-1]["t"]), EXPECTED_T_END, 1e-9, f"task {task_id} t_final")

    summary = r.get("summary")
    if not isinstance(summary, dict):
        fail(f"task {task_id}: missing summary dict")
    for k, v in summary.items():
        if not is_finite_num(v):
            fail(f"task {task_id}: non-finite summary.{k}={v}")

    # Cross-check summary against time series
    approx(float(summary["max_divB_all"]), max_divb_ser, 1e-8, f"task {task_id} max_divB_all")
    approx(float(summary["R_loc_max"]), max_rloc_ser, 1e-8, f"task {task_id} R_loc_max")
    assert best_sample is not None
    approx(float(summary["R_active_peak"]), float(best_sample["R_act"]), 1e-7, f"task {task_id} R_active_peak")
    approx(float(summary["phi_rate_peak"]), float(best_sample["phi"]), 1e-7, f"task {task_id} phi_rate_peak")
    approx(float(summary["R_glob_peak"]), float(best_sample["R_glob"]), 1e-7, f"task {task_id} R_glob_peak")
    approx(float(summary["t_peak"]), float(best_sample["t"]), 1e-7, f"task {task_id} t_peak")

    # Check z_profile_peak
    zp = r.get("z_profile_peak")
    if not isinstance(zp, dict):
        fail(f"task {task_id}: missing z_profile_peak")
    nz = EXPECTED_GRID[2]
    for arr_name in ("z", "Epar", "By"):
        arr = zp.get(arr_name)
        if not isinstance(arr, list) or len(arr) != nz:
            fail(f"task {task_id}: z_profile_peak.{arr_name} expected length {nz}")
        if not all(is_finite_num(x) for x in arr):
            fail(f"task {task_id}: non-finite value in z_profile_peak.{arr_name}")

    dz = expected_lz / nz
    phi_from_prof = sum(float(x) for x in zp["Epar"]) * dz
    approx(phi_from_prof, float(summary["phi_rate_peak"]), 2e-6, f"task {task_id} z_profile phi integral")
    rglob_from_prof = phi_from_prof / expected_lz
    approx(rglob_from_prof, float(summary["R_glob_peak"]), 2e-6, f"task {task_id} z_profile R_glob")
    if any(float(x) < 0.0 for x in zp["Epar"]):
        fail(f"task {task_id}: negative Epar in z_profile_peak")

    return r


def first_rel_exceed(ser_p, ser_s, key, thr, min_p=0.0):
    for xp, xs in zip(ser_p, ser_s):
        vp = float(xp[key])
        vs = float(xs[key])
        if vp > min_p and abs(vs - vp) / vp > thr:
            return float(xp["t"])
    return None


def main():
    blobs = load_manifest_and_verify()

    try:
        problem = json.loads(blobs["problem.json.gz"].decode("utf-8"))
    except Exception as exc:
        fail(f"Invalid problem.json: {exc}")
    if problem.get("id") != EXPECTED_PROBLEM_ID or problem.get("no") != 3173:
        fail(f"Unexpected problem identity: id={problem.get('id')} no={problem.get('no')}")

    check_solve_cpp(blobs["solve.cpp.gz"])

    runs = []
    for task_id in range(8):
        try:
            payload = json.loads(blobs[f"results_{task_id}.json.gz"].decode("utf-8"))
        except Exception as exc:
            fail(f"Invalid results_{task_id}.json: {exc}")
        runs.append(check_run(task_id, payload))

    # Pairwise verification & monotonic convergence checks
    v_az_bg = EXPECTED_BG / math.sqrt(RHO_BG)
    v_az_sheet = EXPECTED_BG / math.sqrt(RHO_SHEET_PEAK)

    final_phi_ratios = []
    final_rloc_ratios = []
    final_vout_ratios = []
    max_phi_reldiffs = []
    max_rloc_reldiffs = []
    pair_lines = []

    for p_idx in range(4):
        rp = runs[2 * p_idx]
        rs = runs[2 * p_idx + 1]
        lz = EXPECTED_LZ_PAIRS[p_idx]
        dz = lz / EXPECTED_GRID[2]
        sp, ss = rp["summary"], rs["summary"]
        fp, fs = rp["series"][-1], rs["series"][-1]

        # At t=0 both periodic and stationary share identical initial condition
        approx(float(rs["series"][0]["R_loc"]), float(rp["series"][0]["R_loc"]), 1e-12, f"Lz={lz} t=0 R_loc match")
        approx(float(rs["series"][0]["phi"]), float(rp["series"][0]["phi"]), 1e-12, f"Lz={lz} t=0 phi match")

        r_phi_fin = float(fs["phi"]) / float(fp["phi"])
        r_rloc_fin = float(fs["R_loc"]) / float(fp["R_loc"])
        r_vout_fin = float(fs["v_out"]) / float(fp["v_out"])
        max_rd_phi = max(abs(float(xs["phi"]) - float(xp["phi"])) / float(xp["phi"]) for xp, xs in zip(rp["series"], rs["series"]))
        max_rd_rloc = max(abs(float(xs["R_loc"]) - float(xp["R_loc"])) / float(xp["R_loc"]) for xp, xs in zip(rp["series"], rs["series"]))
        t_div1_rloc = first_rel_exceed(rp["series"], rs["series"], "R_loc", 0.01)
        t_div5_rloc = first_rel_exceed(rp["series"], rs["series"], "R_loc", 0.05)

        t_rt_bg = (lz - EXPECTED_ELL_X) / v_az_bg
        t_rt_sh = (lz - EXPECTED_ELL_X) / v_az_sheet

        final_phi_ratios.append(r_phi_fin)
        final_rloc_ratios.append(r_rloc_fin)
        final_vout_ratios.append(r_vout_fin)
        max_phi_reldiffs.append(max_rd_phi)
        max_rloc_reldiffs.append(max_rd_rloc)

        t1_str = f"{t_div1_rloc:5.2f}" if t_div1_rloc is not None else " none"
        t5_str = f"{t_div5_rloc:5.2f}" if t_div5_rloc is not None else " none"
        pair_lines.append(
            f"  Lz={lz:4.1f} dz={dz:.5f} | "
            f"P_steps={rp['steps']:4d} S_steps={rs['steps']:4d} | "
            f"phi_f(P/S)={float(fp['phi']):.6f}/{float(fs['phi']):.6f} (S/P={r_phi_fin:.4f}) | "
            f"Rloc_f(P/S)={float(fp['R_loc']):.6f}/{float(fs['R_loc']):.6f} (S/P={r_rloc_fin:.4f}) | "
            f"vout_f(P/S)={float(fp['v_out']):.4f}/{float(fs['v_out']):.4f} (S/P={r_vout_fin:.4f}) | "
            f"t_1%/t_5%={t1_str}/{t5_str} | t_rt_bg/sh={t_rt_bg:5.2f}/{t_rt_sh:5.2f}"
        )

    # Verify strict monotonic approach of stationary ends toward periodic ends as Lz increases
    for i in range(3):
        if not (final_phi_ratios[i] < final_phi_ratios[i + 1]):
            fail(f"final phi S/P ratio not strictly increasing: {final_phi_ratios}")
        if not (final_rloc_ratios[i] < final_rloc_ratios[i + 1]):
            fail(f"final R_loc S/P ratio not strictly increasing: {final_rloc_ratios}")
        if not (final_vout_ratios[i] < final_vout_ratios[i + 1]):
            fail(f"final v_out S/P ratio not strictly increasing: {final_vout_ratios}")
        if not (max_phi_reldiffs[i] > max_phi_reldiffs[i + 1]):
            fail(f"max series phi |S-P|/P not strictly decreasing: {max_phi_reldiffs}")
        if not (max_rloc_reldiffs[i] > max_rloc_reldiffs[i + 1]):
            fail(f"max series R_loc |S-P|/P not strictly decreasing: {max_rloc_reldiffs}")

    # Emit deterministic verification report
    print("PC-003173 VERIFICATION: PASS")
    print(f"manifest_artifacts: 10 (all SHA-256 and byte counts verified)")
    print(f"runs_verified: 8 (4 periodic/stationary pairs, finite_ok=true, t=[0.0, 26.0], n_series=105)")
    print(f"fixed_params: grid={EXPECTED_GRID} Lx={EXPECTED_LX} Ly={EXPECTED_LY} Bg={EXPECTED_BG} di={EXPECTED_DI} ell_x={EXPECTED_ELL_X} eta_b={EXPECTED_ETA_B} eta_0={EXPECTED_ETA_0} nu={EXPECTED_NU}")
    print(f"alfven_speeds_z: v_Az_bg={v_az_bg:.6f} v_Az_sheet={v_az_sheet:.6f}")
    print("pairwise_convergence:")
    for line in pair_lines:
        print(line)
    print("monotonic_checks: PASS (final S/P ratios increase & max |S-P|/P decrease strictly with Lz)")
    max_divb_global = max(float(r["summary"]["max_divB_all"]) for r in runs)
    min_dm = min(min(float(x["dm"]) for x in r["series"]) for r in runs)
    max_dm = max(max(float(x["dm"]) for x in r["series"]) for r in runs)
    min_dE = min(min(float(x["dE"]) for x in r["series"]) for r in runs)
    max_dE = max(max(float(x["dE"]) for x in r["series"]) for r in runs)
    print(f"diagnostics_envelope: max_divB_all={max_divb_global:.6f} dm=[{min_dm:.6f}, {max_dm:.6f}] dE=[{min_dE:.6f}, {max_dE:.6f}]")
    print("scope: PARTIAL (stationary ghost-cell line-tying proxy; resistive MHD di=0; no driven footpoints, kinked flux rope, or 3D field-line mapping)")


if __name__ == "__main__":
    main()
