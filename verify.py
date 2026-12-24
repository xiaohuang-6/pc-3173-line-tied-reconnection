#!/usr/bin/env python3
"""Independent verifier for PC-003173 (stationary line-tied vs periodic 3D reconnection).

Pure Python 3 standard library only. Fails closed (non-zero exit) on any manifest,
schema, numerical, physical-identity, extended-horizon, resolution-check, or
monotonic-convergence discrepancy.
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


def fail(msg):
    print(f"FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def is_finite_num(x):
    return isinstance(x, (int, float)) and not isinstance(x, bool) and math.isfinite(float(x))


def approx(a, b, tol, label):
    if abs(a - b) > tol:
        fail(f"{label}: got {a:.10g}, expected {b:.10g} (|diff|={abs(a-b):.3e} > {tol:.3e})")


def expected_artifact_set():
    s = {"problem.json.gz", "solve.cpp.gz", "solve_ext.cpp.gz"}
    s |= {f"results_{i}.json.gz" for i in range(8)}
    s |= {f"ext_t52_{i}.json.gz" for i in range(8)}
    for _, _, _, _, _, fp, fs in RES_PAIRS:
        s.add(fp)
        s.add(fs)
    return s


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

    expected_files = expected_artifact_set()
    if set(artifacts.keys()) != expected_files:
        fail(f"manifest artifact set mismatch: {sorted(artifacts.keys())}")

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


def check_solve_cpp(src_bytes, ext_bytes):
    text = src_bytes.decode("utf-8")
    ext_text = ext_bytes.decode("utf-8")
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
    marker = "int main(int argc, char** argv) {"
    if marker not in text or marker not in ext_text:
        fail("Missing main() marker in solve.cpp or solve_ext.cpp")
    if text.split(marker, 1)[0] != ext_text.split(marker, 1)[0]:
        fail("solve_ext.cpp differs from solve.cpp before main() (physics/numerics changed)")


def check_run(label, task_id, data, expected_lz, expected_nz, expected_t_end, expected_n_series):
    if data.get("pc") != "PC-3173":
        fail(f"{label}: unexpected pc={data.get('pc')}")
    if data.get("task_id") != task_id:
        fail(f"{label}: task_id field is {data.get('task_id')}, expected {task_id}")
    expected_tied = bool(task_id % 2)
    expected_shard = "stationary_ends" if expected_tied else "periodic_ends"
    if data.get("shard") != expected_shard:
        fail(f"{label}: shard={data.get('shard')}, expected {expected_shard}")
    if data.get("n_runs") != 1 or not isinstance(data.get("runs"), list) or len(data["runs"]) != 1:
        fail(f"{label}: expected exactly 1 run")

    r = data["runs"][0]
    if r.get("label") != expected_shard:
        fail(f"{label}: label={r.get('label')}, expected {expected_shard}")
    if r.get("mode") != "single":
        fail(f"{label}: mode={r.get('mode')}, expected 'single'")
    if r.get("grid") != [192, 96, expected_nz]:
        fail(f"{label}: grid={r.get('grid')}, expected {[192, 96, expected_nz]}")
    if r.get("domain") != [EXPECTED_LX, EXPECTED_LY, expected_lz]:
        fail(f"{label}: domain={r.get('domain')}, expected {[EXPECTED_LX, EXPECTED_LY, expected_lz]}")
    if r.get("finite_ok") is not True:
        fail(f"{label}: finite_ok is not True")

    for k, expected in [
        ("Bg", EXPECTED_BG),
        ("di", EXPECTED_DI),
        ("ell_x", EXPECTED_ELL_X),
        ("eta_b", EXPECTED_ETA_B),
        ("eta_0", EXPECTED_ETA_0),
        ("nu", EXPECTED_NU),
        ("t_end", expected_t_end),
    ]:
        val = r.get(k)
        if not is_finite_num(val):
            fail(f"{label}: non-finite {k}={val}")
        approx(float(val), expected, 1e-12, f"{label} {k}")

    steps = r.get("steps")
    if not isinstance(steps, int) or isinstance(steps, bool) or steps <= 0:
        fail(f"{label}: invalid steps={steps}")

    series = r.get("series")
    if not isinstance(series, list) or len(series) != expected_n_series:
        fail(f"{label}: expected {expected_n_series} series rows, got {len(series) if isinstance(series, list) else 'non-list'}")

    prev_t = -1.0
    max_divb_ser = 0.0
    max_rloc_ser = 0.0
    best_ract = -1.0
    best_sample = None
    series_keys = ("t", "R_glob", "R_act", "R_loc", "R_up", "phi", "ell_eff", "ell_half", "B_up", "v_out", "slope", "divB", "dm", "dE")
    for idx, row in enumerate(series):
        if not isinstance(row, dict):
            fail(f"{label}: series[{idx}] is not a dict")
        for k in series_keys:
            if k not in row or not is_finite_num(row[k]):
                fail(f"{label}: series[{idx}].{k} missing or non-finite")
        t = float(row["t"])
        if t < prev_t:
            fail(f"{label}: non-monotonic time at series[{idx}]: {t} < {prev_t}")
        prev_t = t
        approx(float(row["phi"]), float(row["R_glob"]) * expected_lz, 2e-6, f"{label} series[{idx}] phi=R_glob*Lz")
        if float(row["divB"]) > max_divb_ser:
            max_divb_ser = float(row["divB"])
        if float(row["R_loc"]) > max_rloc_ser:
            max_rloc_ser = float(row["R_loc"])
        if float(row["R_act"]) >= best_ract:
            best_ract = float(row["R_act"])
            best_sample = row

    approx(float(series[0]["t"]), 0.0, 1e-12, f"{label} t0")
    approx(float(series[-1]["t"]), expected_t_end, 1e-9, f"{label} t_final")

    summary = r.get("summary")
    if not isinstance(summary, dict):
        fail(f"{label}: missing summary dict")
    for k, v in summary.items():
        if not is_finite_num(v):
            fail(f"{label}: non-finite summary.{k}={v}")

    approx(float(summary["max_divB_all"]), max_divb_ser, 1e-8, f"{label} max_divB_all")
    approx(float(summary["R_loc_max"]), max_rloc_ser, 1e-8, f"{label} R_loc_max")
    assert best_sample is not None
    approx(float(summary["R_active_peak"]), float(best_sample["R_act"]), 1e-7, f"{label} R_active_peak")
    approx(float(summary["phi_rate_peak"]), float(best_sample["phi"]), 1e-7, f"{label} phi_rate_peak")
    approx(float(summary["R_glob_peak"]), float(best_sample["R_glob"]), 1e-7, f"{label} R_glob_peak")
    approx(float(summary["t_peak"]), float(best_sample["t"]), 1e-7, f"{label} t_peak")

    zp = r.get("z_profile_peak")
    if not isinstance(zp, dict):
        fail(f"{label}: missing z_profile_peak")
    for arr_name in ("z", "Epar", "By"):
        arr = zp.get(arr_name)
        if not isinstance(arr, list) or len(arr) != expected_nz:
            fail(f"{label}: z_profile_peak.{arr_name} expected length {expected_nz}")
        if not all(is_finite_num(x) for x in arr):
            fail(f"{label}: non-finite value in z_profile_peak.{arr_name}")

    dz = expected_lz / expected_nz
    phi_from_prof = sum(float(x) for x in zp["Epar"]) * dz
    approx(phi_from_prof, float(summary["phi_rate_peak"]), 2e-6, f"{label} z_profile phi integral")
    rglob_from_prof = phi_from_prof / expected_lz
    approx(rglob_from_prof, float(summary["R_glob_peak"]), 2e-6, f"{label} z_profile R_glob")
    if any(float(x) < 0.0 for x in zp["Epar"]):
        fail(f"{label}: negative Epar in z_profile_peak")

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

    problem = json.loads(blobs["problem.json.gz"].decode("utf-8"))
    if problem.get("id") != EXPECTED_PROBLEM_ID or problem.get("no") != 3173:
        fail(f"Unexpected problem identity: id={problem.get('id')} no={problem.get('no')}")

    check_solve_cpp(blobs["solve.cpp.gz"], blobs["solve_ext.cpp.gz"])

    # 1. Baseline 8 runs (t_end = 26.0, Nz = 64)
    runs = []
    for task_id in range(8):
        payload = json.loads(blobs[f"results_{task_id}.json.gz"].decode("utf-8"))
        runs.append(
            check_run(f"base_{task_id}", task_id, payload, EXPECTED_LZ_PAIRS[task_id // 2], 64, EXPECTED_T_END, EXPECTED_N_SERIES)
        )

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
        dz = lz / 64.0
        fp, fs = rp["series"][-1], rs["series"][-1]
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

    # 2. Extended-horizon 8 runs (t_end = 52.0, Nz = 64)
    ext_runs = []
    max_t26_phi_diff = 0.0
    max_t26_rloc_diff = 0.0
    max_t26_vout_diff = 0.0
    for task_id in range(8):
        payload = json.loads(blobs[f"ext_t52_{task_id}.json.gz"].decode("utf-8"))
        er = check_run(f"ext_t52_{task_id}", task_id, payload, EXPECTED_LZ_PAIRS[task_id // 2], 64, EXPECTED_EXT_T_END, EXPECTED_EXT_N_SERIES)
        ext_runs.append(er)
        old_end = runs[task_id]["series"][-1]
        new_26 = min(er["series"], key=lambda x: abs(float(x["t"]) - 26.0))
        max_t26_phi_diff = max(max_t26_phi_diff, abs(float(new_26["phi"]) - float(old_end["phi"])))
        max_t26_rloc_diff = max(max_t26_rloc_diff, abs(float(new_26["R_loc"]) - float(old_end["R_loc"])))
        max_t26_vout_diff = max(max_t26_vout_diff, abs(float(new_26["v_out"]) - float(old_end["v_out"])))

    if max_t26_phi_diff > 5e-5 or max_t26_rloc_diff > 5e-5 or max_t26_vout_diff > 5e-4:
        fail(f"ext_t52 mismatch vs archived t=26: phi={max_t26_phi_diff} rloc={max_t26_rloc_diff} vout={max_t26_vout_diff}")

    ext_lines = []
    ext_phi_r, ext_rloc_r, ext_vout_r = [], [], []
    for p_idx in range(4):
        rp, rs = ext_runs[2 * p_idx], ext_runs[2 * p_idx + 1]
        lz = EXPECTED_LZ_PAIRS[p_idx]
        fp, fs = rp["series"][-1], rs["series"][-1]
        r_p = float(fs["phi"]) / float(fp["phi"])
        r_r = float(fs["R_loc"]) / float(fp["R_loc"])
        r_v = float(fs["v_out"]) / float(fp["v_out"])
        ext_phi_r.append(r_p)
        ext_rloc_r.append(r_r)
        ext_vout_r.append(r_v)
        ext_lines.append(
            f"  Lz={lz:4.1f} | P_steps={rp['steps']:4d} S_steps={rs['steps']:4d} | "
            f"phi_52(P/S)={float(fp['phi']):.6f}/{float(fs['phi']):.6f} (S/P={r_p:.4f}) | "
            f"Rloc_52(P/S)={float(fp['R_loc']):.6f}/{float(fs['R_loc']):.6f} (S/P={r_r:.4f}) | "
            f"vout_52(P/S)={float(fp['v_out']):.4f}/{float(fs['v_out']):.4f} (S/P={r_v:.4f})"
        )
    for i in range(3):
        if not (ext_phi_r[i] < ext_phi_r[i + 1] and ext_rloc_r[i] < ext_rloc_r[i + 1] and ext_vout_r[i] < ext_vout_r[i + 1]):
            fail(f"t=52 S/P ratios not strictly monotonic: phi={ext_phi_r} rloc={ext_rloc_r} vout={ext_vout_r}")

    # Equal time after background guide-field Alfven arrival (t - t_rt_bg)
    arr_lines = []
    for dt_arr in (15, 20, 25, 30, 35, 38):
        pr, rr, vr = [], [], []
        parts = []
        for p_idx, lz in enumerate(EXPECTED_LZ_PAIRS):
            t_rt_bg = (lz - EXPECTED_ELL_X) / v_az_bg
            target = t_rt_bg + dt_arr
            rp, rs = ext_runs[2 * p_idx]["series"], ext_runs[2 * p_idx + 1]["series"]
            sp = min(rp, key=lambda x: abs(float(x["t"]) - target))
            ss = min(rs, key=lambda x: abs(float(x["t"]) - target))
            p_rat = float(ss["phi"]) / float(sp["phi"])
            r_rat = float(ss["R_loc"]) / float(sp["R_loc"])
            v_rat = float(ss["v_out"]) / float(sp["v_out"])
            pr.append(p_rat)
            rr.append(r_rat)
            vr.append(v_rat)
            parts.append(f"Lz{int(lz)}[{p_rat:.4f}/{r_rat:.4f}/{v_rat:.4f}]")
        for i in range(3):
            if not (pr[i] < pr[i + 1] and rr[i] < rr[i + 1] and vr[i] < vr[i + 1]):
                fail(f"dt_arr={dt_arr} ratios not strictly monotonic: phi={pr} rloc={rr} vout={vr}")
        arr_lines.append(f"  dt_arr={dt_arr:2d} (phi/Rloc/vout S/P): " + " ".join(parts))

    # 3. Axial resolution checks (t_end = 26.0)
    res_lines = []
    res_map = {}
    base_by_lz = {6.0: (final_phi_ratios[0], final_rloc_ratios[0], final_vout_ratios[0]),
                  12.0: (final_phi_ratios[1], final_rloc_ratios[1], final_vout_ratios[1]),
                  24.0: (final_phi_ratios[3], final_rloc_ratios[3], final_vout_ratios[3])}
    max_res_shift_phi = max_res_shift_rloc = max_res_shift_vout = 0.0
    for tag, lz, nz, tp, ts, f_p, f_s in RES_PAIRS:
        rp = check_run(f"{tag}_P", tp, json.loads(blobs[f_p].decode("utf-8")), lz, nz, EXPECTED_T_END, EXPECTED_N_SERIES)
        rs = check_run(f"{tag}_S", ts, json.loads(blobs[f_s].decode("utf-8")), lz, nz, EXPECTED_T_END, EXPECTED_N_SERIES)
        fp, fs = rp["series"][-1], rs["series"][-1]
        r_p = float(fs["phi"]) / float(fp["phi"])
        r_r = float(fs["R_loc"]) / float(fp["R_loc"])
        r_v = float(fs["v_out"]) / float(fp["v_out"])
        bp, br, bv = base_by_lz[lz]
        dp, dr, dv = abs(r_p - bp), abs(r_r - br), abs(r_v - bv)
        max_res_shift_phi = max(max_res_shift_phi, dp)
        max_res_shift_rloc = max(max_res_shift_rloc, dr)
        max_res_shift_vout = max(max_res_shift_vout, dv)
        if max(dp, dr, dv) > 0.01:
            fail(f"resolution shift > 0.01 for {tag}: dphi={dp} drloc={dr} dvout={dv}")
        res_map[tag] = (r_p, r_r, r_v)
        res_lines.append(
            f"  {tag:10s} dz={lz/nz:.5f} | P_steps={rp['steps']:4d} S_steps={rs['steps']:4d} | "
            f"phi S/P={r_p:.4f} (d={dp:.4f}) | Rloc S/P={r_r:.4f} (d={dr:.4f}) | "
            f"vout S/P={r_v:.4f} (d={dv:.4f}) | max_divB={max(rp['summary']['max_divB_all'], rs['summary']['max_divB_all']):.5f}"
        )

    # Matched dz = 0.09375 across Lz = {6 (Nz=64), 12 (Nz=128), 24 (Nz=256)}
    m6 = base_by_lz[6.0]
    m12 = res_map["Lz12_Nz128"]
    m24 = res_map["Lz24_Nz256"]
    for idx, nm in enumerate(("phi", "R_loc", "v_out")):
        if not (m6[idx] < m12[idx] < m24[idx]):
            fail(f"matched dz=0.09375 {nm} S/P not strictly increasing: {m6[idx]}, {m12[idx]}, {m24[idx]}")

    max_divb_26 = max(float(r["summary"]["max_divB_all"]) for r in runs)
    min_dm_26 = min(min(float(x["dm"]) for x in r["series"]) for r in runs)
    max_dm_26 = max(max(float(x["dm"]) for x in r["series"]) for r in runs)
    min_dE_26 = min(min(float(x["dE"]) for x in r["series"]) for r in runs)
    max_dE_26 = max(max(float(x["dE"]) for x in r["series"]) for r in runs)

    max_divb_52 = max(float(r["summary"]["max_divB_all"]) for r in ext_runs)
    min_dm_52 = min(min(float(x["dm"]) for x in r["series"]) for r in ext_runs)
    max_dm_52 = max(max(float(x["dm"]) for x in r["series"]) for r in ext_runs)
    min_dE_52 = min(min(float(x["dE"]) for x in r["series"]) for r in ext_runs)
    max_dE_52 = max(max(float(x["dE"]) for x in r["series"]) for r in ext_runs)

    print("PC-003173 VERIFICATION: PASS")
    print(f"manifest_artifacts: {len(expected_artifact_set())} (all SHA-256 and byte counts verified; solve_ext.cpp physics identical to solve.cpp)")
    print(f"runs_verified: 24 (8 baseline t=[0,26], 8 extended t=[0,52], 8 axial-resolution t=[0,26]; all finite_ok=true)")
    print(f"fixed_params: Lx={EXPECTED_LX} Ly={EXPECTED_LY} Bg={EXPECTED_BG} di={EXPECTED_DI} ell_x={EXPECTED_ELL_X} eta_b={EXPECTED_ETA_B} eta_0={EXPECTED_ETA_0} nu={EXPECTED_NU}")
    print(f"alfven_speeds_z: v_Az_bg={v_az_bg:.6f} v_Az_sheet={v_az_sheet:.6f}")
    print("pairwise_convergence_t26:")
    for line in pair_lines:
        print(line)
    print(f"extended_horizon_t52 (match vs archived t=26: max_dphi={max_t26_phi_diff:.2e} max_dRloc={max_t26_rloc_diff:.2e} max_dvout={max_t26_vout_diff:.2e}):")
    for line in ext_lines:
        print(line)
    print("equal_time_after_arrival_t_minus_t_rt_bg:")
    for line in arr_lines:
        print(line)
    print(f"axial_resolution_checks_t26 (max shifts vs Nz=64: dphi={max_res_shift_phi:.4f} dRloc={max_res_shift_rloc:.4f} dvout={max_res_shift_vout:.4f}):")
    for line in res_lines:
        print(line)
    print(f"matched_dz_0p09375 (Lz=6/12/24): phi=[{m6[0]:.4f}, {m12[0]:.4f}, {m24[0]:.4f}] Rloc=[{m6[1]:.4f}, {m12[1]:.4f}, {m24[1]:.4f}] vout=[{m6[2]:.4f}, {m12[2]:.4f}, {m24[2]:.4f}]")
    print("monotonic_checks: PASS (strictly increasing in Lz at t=26, t=52, dt_arr={15,20,25,30,35,38}, and matched dz=0.09375)")
    print(f"diagnostics_envelope_t26: max_divB_all={max_divb_26:.6f} dm=[{min_dm_26:.6f}, {max_dm_26:.6f}] dE=[{min_dE_26:.6f}, {max_dE_26:.6f}]")
    print(f"diagnostics_envelope_t52: max_divB_all={max_divb_52:.6f} dm=[{min_dm_52:.6f}, {max_dm_52:.6f}] dE=[{min_dE_52:.6f}, {max_dE_52:.6f}]")
    print("scope: PARTIAL (finite-time result; ratios still drifting down at t=52; stationary ghost-cell line-tying proxy; resistive MHD di=0; no driven footpoints, kinked flux rope, or 3D field-line mapping)")


if __name__ == "__main__":
    main()
