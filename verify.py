#!/usr/bin/env python3
"""Pure-stdlib verifier and fail-closed tamper suite for PC-008963.

Verifies:
  1. SHA-256 and byte sizes (compressed & decompressed) in data/manifest.json.
  2. Schema, completeness, parameter invariance, and finiteness across all 4
     shards (512 realizations x 33 snapshots = 16,896 snapshots).
  3. Physical invariants: Gauss's law, div B = 0, exact energy accounting,
     bulk/random decomposition, particle-number (density) conservation,
     initial Harris magnetic energy and filtered flux_range, momentum
     conservation, and O(1/ppc) secular energy-drift scaling.
  4. Exact reproduction of all 16-stratum observables, Welch tests (Lz=4 vs
     Lz=1), and ppc=16 vs 32 noise/convergence ratios in summary.json.
  5. 12 fail-closed tamper tests perturbing real physical observables.
"""
import copy
import gzip
import hashlib
import json
import math
import os
import statistics
import sys

ROOT = os.path.dirname(os.path.abspath(__file__))
DATA_DIR = os.path.join(ROOT, "data")


def load_archive():
    with open(os.path.join(DATA_DIR, "manifest.json"), "r", encoding="utf-8") as fh:
        dman = json.load(fh)
    assert dman["schema"] == "pc-data-manifest-v1", "unexpected data manifest schema"
    assert dman["problem_id"] == "PC-008963", "unexpected problem_id in data manifest"
    expected_files = [
        "problem.json.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
        "solve.cpp.gz",
    ]
    assert sorted(dman["files"].keys()) == expected_files, "data manifest file list mismatch"
    tot_gz = 0
    tot_raw = 0
    shards = []
    for fn in expected_files:
        meta = dman["files"][fn]
        gz_bytes = open(os.path.join(DATA_DIR, fn), "rb").read()
        assert len(gz_bytes) == meta["gz_bytes"], f"{fn}: gz_bytes mismatch"
        assert hashlib.sha256(gz_bytes).hexdigest() == meta["gz_sha256"], f"{fn}: gz_sha256 mismatch"
        raw_bytes = gzip.decompress(gz_bytes)
        assert len(raw_bytes) == meta["raw_bytes"], f"{fn}: raw_bytes mismatch"
        assert hashlib.sha256(raw_bytes).hexdigest() == meta["raw_sha256"], f"{fn}: raw_sha256 mismatch"
        tot_gz += len(gz_bytes)
        tot_raw += len(raw_bytes)
        if fn.startswith("results_"):
            shards.append(json.loads(raw_bytes))
    assert tot_gz == dman["total_gz_bytes"], "total_gz_bytes mismatch"
    assert tot_raw == dman["total_raw_bytes"], "total_raw_bytes mismatch"
    return dman, shards


def welch(a, b):
    ma, mb = statistics.mean(a), statistics.mean(b)
    se = math.sqrt(statistics.variance(a) / len(a) + statistics.variance(b) / len(b))
    return ma - mb, se, (ma - mb) / se


def check_physics_and_summary(shards, summary):
    assert len(shards) == 4, "expected 4 shards"
    all_cases = []
    for idx, sh in enumerate(shards):
        assert sh.get("problem") == "PC-8963", f"shard {idx}: wrong problem"
        assert sh.get("task") == idx, f"shard {idx}: wrong task id"
        assert sh.get("failed") == 0, f"shard {idx}: nonzero failed count"
        cases = sh.get("cases")
        assert isinstance(cases, list) and len(cases) == 128, f"shard {idx}: expected 128 cases"
        all_cases.extend(cases)

    assert len(all_cases) == 512, "expected 512 total cases"

    B0 = 0.12
    B02 = B0 * B0
    dx = 0.125
    nx, ny = 96, 48
    delta = 0.65
    ns = 2.0
    kx = 2.0 * math.pi / (nx * dx)
    ky = 2.0 * math.pi / (ny * dx)
    bx_asym = B0 * math.tanh(1.0 / (ky * delta))
    bxa2 = bx_asym * bx_asym
    psi_avail_mid = sum(B0 * math.tanh(math.cos(ky * (j + 0.5) * dx) / (ky * delta)) * dx for j in range(ny // 4))
    n_mean_analytic = sum(
        1.0 + ns * (1.0 - math.tanh(math.cos(ky * j * dx) / (ky * delta)) ** 2) for j in range(ny)
    ) / ny
    # Analytic unperturbed Harris + guide magnetic energy on grid (before Gaussian filter)
    eb_harris = sum(
        0.5 * ((B0 * math.tanh(math.cos(ky * j * dx) / (ky * delta))) ** 2 + (0.5 * B0) ** 2) for j in range(ny)
    ) / ny
    # Analytic filtered initial flux_range: 2 * B0 * pert / kx * exp(-0.5 * dx^2 * (kx^2 + ky^2))
    f_filter = math.exp(-0.5 * dx * dx * (kx * kx + ky * ky))

    max_gauss = 0.0
    max_divb = 0.0
    max_et_resid = 0.0
    max_rand_resid = 0.0
    max_dp = 0.0
    spec_min = 1e9
    spec_max = -1e9
    seen_combos = {}

    for ci, c in enumerate(all_cases):
        assert c.get("complete") is True, f"case idx {ci}: incomplete"
        cid = c["case"]
        a = cid % 4
        b = cid // 4
        expected_nz = 8 * (a + 1)
        expected_pert = 0.12 if b else 0.024
        assert c["grid"] == [96, 48, expected_nz], f"case idx {ci}: wrong grid"
        assert c["dx"] == 0.125 and c["dt"] == 0.04, f"case idx {ci}: wrong dx/dt"
        assert c["mi_me"] == 25 and c["B0"] == 0.12 and c["beta"] == 0.1, f"case idx {ci}: wrong plasma params"
        assert c["Ti_Te"] == 1 and c["guide"] == 0.5 and c["imbalance"] == 0, f"case idx {ci}: wrong ratios"
        assert c["perturbation"] == expected_pert, f"case idx {ci}: wrong perturbation"
        ppc = c["ppc"]
        assert ppc in (16, 32), f"case idx {ci}: unexpected ppc"
        seen_combos[(cid, ppc)] = seen_combos.get((cid, ppc), 0) + 1

        series = c["series"]
        assert isinstance(series, list) and len(series) == 33, f"case idx {ci}: expected 33 snapshots"
        assert series[0]["t"] == 0.0 and abs(series[-1]["t"] - 100.0) < 1e-6, f"case idx {ci}: wrong time span"
        for j in range(32):
            assert series[j + 1]["t"] > series[j]["t"], f"case idx {ci}: non-increasing t"

        p0 = series[0]["P"]
        # Initial flux_range matches analytic filtered value within 0.5%
        f0_analytic = (2.0 * B0 * expected_pert / kx) * f_filter
        assert abs(series[0]["flux_range"] - f0_analytic) / f0_analytic < 5e-3, (
            f"case idx {ci}: F0={series[0]['flux_range']} vs analytic={f0_analytic}"
        )
        # Initial Eb matches Harris + guide + small pert energy within 0.0003
        assert abs(series[0]["Eb"] - eb_harris) < 3e-4, f"case idx {ci}: Eb0 mismatch"

        for r in series:
            for k in ("t", "Eb", "Ee", "gauss", "divB", "flux_range", "Ez_sheet_mean", "Etot"):
                v = r[k]
                assert isinstance(v, (int, float)) and math.isfinite(v), f"case idx {ci}: non-finite {k}"
            assert r["Elsasser_plus"] == 0 and r["Elsasser_minus"] == 0, f"case idx {ci}: nonzero Elsasser"
            assert r["Eb"] > 0 and r["Ee"] >= 0 and r["flux_range"] >= 0, f"case idx {ci}: negative field metric"
            assert r["gauss"] <= 1e-17, f"case idx {ci}: gauss law violated ({r['gauss']})"
            assert r["divB"] <= 1e-17, f"case idx {ci}: divB violated ({r['divB']})"
            max_gauss = max(max_gauss, r["gauss"])
            max_divb = max(max_divb, r["divB"])

            assert len(r["P"]) == 3 and all(math.isfinite(x) for x in r["P"]), f"case idx {ci}: bad P"
            dp = math.sqrt(sum((r["P"][d] - p0[d]) ** 2 for d in range(3)))
            assert dp <= 5e-6, f"case idx {ci}: momentum drift exceeded ({dp})"
            max_dp = max(max_dp, dp)

            sp_list = r["species"]
            assert len(sp_list) == 2, f"case idx {ci}: expected 2 species"
            for sp in sp_list:
                for k in ("kinetic", "bulk", "random", "tail_frame", "jet_max", "JdotE"):
                    v = sp[k]
                    assert isinstance(v, (int, float)) and math.isfinite(v), f"case idx {ci}: non-finite species.{k}"
                rand_res = abs(sp["random"] - (sp["kinetic"] - sp["bulk"]))
                assert rand_res <= 1e-9, f"case idx {ci}: random decomposition residual ({rand_res})"
                max_rand_resid = max(max_rand_resid, rand_res)
                spec = sp["spectrum"]
                assert len(spec) == 80 and all(math.isfinite(v) and v >= 0.0 for v in spec), (
                    f"case idx {ci}: bad spectrum"
                )
                ss = sum(spec)
                assert abs(ss - n_mean_analytic) < 5e-4, f"case idx {ci}: mean density drift ({ss})"
                spec_min = min(spec_min, ss)
                spec_max = max(spec_max, ss)

            et_calc = r["Eb"] + r["Ee"] + sp_list[0]["kinetic"] + sp_list[1]["kinetic"]
            et_res = abs(r["Etot"] - et_calc)
            assert et_res <= 1e-9, f"case idx {ci}: Etot accounting residual ({et_res})"
            max_et_resid = max(max_et_resid, et_res)

        # Secular drift bounds per realization
        det_rel = (series[-1]["Etot"] - series[0]["Etot"]) / series[0]["Etot"]
        if ppc == 16:
            assert 0.0 < det_rel < 2.5e-3, f"case idx {ci}: ppc=16 Etot drift out of bounds ({det_rel})"
        else:
            assert 0.0 < det_rel < 1.2e-3, f"case idx {ci}: ppc=32 Etot drift out of bounds ({det_rel})"

    assert len(seen_combos) == 16 and all(v == 32 for v in seen_combos.values()), "stratum counts mismatch"

    # Cross-check summary.json integrity block
    integ = summary["integrity"]
    assert abs(max_gauss - integ["max_gauss_err"]) <= 1e-21
    assert abs(max_divb - integ["max_divB_err"]) <= 1e-20
    assert abs(max_et_resid - integ["max_Etot_accounting_resid"]) <= 1e-13
    assert abs(max_rand_resid - integ["max_random_decomp_resid"]) <= 1e-13
    assert abs(max_dp - integ["max_momentum_drift"]) <= 1e-8
    assert abs(spec_min - integ["spec_sum_range"][0]) <= 2e-6
    assert abs(spec_max - integ["spec_sum_range"][1]) <= 2e-6

    # Recompute and verify all 16 strata against summary.json
    strata_map = {(s["case"], s["ppc"]): s for s in summary["strata"]}
    assert len(strata_map) == 16
    for cid in range(8):
        for ppc in (16, 32):
            grp = [c for c in all_cases if c["case"] == cid and c["ppc"] == ppc]
            ref = strata_map[(cid, ppc)]
            ts = [grp[0]["series"][j]["t"] for j in range(33)]
            fs = [statistics.mean(c["series"][j]["flux_range"] for c in grp) for j in range(33)]
            f_end_sem = statistics.stdev(c["series"][-1]["flux_range"] for c in grp) / math.sqrt(len(grp))
            rates = [(fs[j + 1] - fs[j]) / ((ts[j + 1] - ts[j]) * B02) for j in range(32)]
            r_pk = max(rates)
            i_pk = rates.index(r_pk)
            r_pk_vals = [
                (c["series"][i_pk + 1]["flux_range"] - c["series"][i_pk]["flux_range"])
                / ((ts[i_pk + 1] - ts[i_pk]) * B02)
                for c in grp
            ]
            r_pk_sem = statistics.stdev(r_pk_vals) / math.sqrt(len(grp))
            r_avg = (fs[-1] - fs[0]) / (ts[-1] * B02)
            f_min = min(fs)
            t_min = ts[fs.index(f_min)]
            r_post = (fs[-1] - f_min) / ((ts[-1] - t_min) * B02)
            eb0 = statistics.mean(c["series"][0]["Eb"] for c in grp)
            ebf = statistics.mean(c["series"][-1]["Eb"] for c in grp)
            e0 = statistics.mean(c["series"][0]["Etot"] for c in grp)
            ef = statistics.mean(c["series"][-1]["Etot"] for c in grp)
            dei = statistics.mean(
                c["series"][-1]["species"][0]["kinetic"] - c["series"][0]["species"][0]["kinetic"] for c in grp
            )
            dee = statistics.mean(
                c["series"][-1]["species"][1]["kinetic"] - c["series"][0]["species"][1]["kinetic"] for c in grp
            )
            je_pk = statistics.mean(max(r["species"][1]["jet_max"] for r in c["series"][1:]) for c in grp)
            be_jump = statistics.mean(
                c["series"][1]["species"][1]["bulk"] - c["series"][0]["species"][1]["bulk"] for c in grp
            )

            assert abs(fs[0] - ref["F0"]) <= 2e-6, f"({cid},{ppc}) F0 mismatch"
            assert abs(fs[-1] - ref["Fend"]) <= 2e-6, f"({cid},{ppc}) Fend mismatch"
            assert abs(f_end_sem - ref["Fend_sem"]) <= 2e-6, f"({cid},{ppc}) Fend_sem mismatch"
            assert abs(f_min - ref["Fmin"]) <= 2e-6, f"({cid},{ppc}) Fmin mismatch"
            assert abs((fs[-1] - fs[0]) / psi_avail_mid - ref["dF_over_psi_avail"]) <= 2e-5
            assert abs(r_pk - ref["R_pk_mean_B02"]) <= 2e-5, f"({cid},{ppc}) R_pk mismatch"
            assert abs(r_pk * B02 / bxa2 - ref["R_pk_mean_Bxa2"]) <= 2e-5
            assert abs(r_pk_sem - ref["R_pk_mean_sem_B02"]) <= 2e-5
            assert abs(r_avg - ref["R_avg_B02"]) <= 2e-5
            assert abs(r_post - ref["R_post_B02"]) <= 2e-5
            assert abs((ebf - eb0) - ref["dEb"]) <= 2e-6, f"({cid},{ppc}) dEb mismatch"
            assert abs(dei - ref["dEk_i"]) <= 2e-6
            assert abs(dee - ref["dEk_e"]) <= 2e-6
            assert abs((ef - e0) / e0 * 100.0 - ref["dEtot_rel_pct"]) <= 2e-5
            assert abs((ef - e0) / abs(ebf - eb0) - ref["dEtot_over_abs_dEb"]) <= 2e-4
            assert abs(je_pk - ref["jet_max_e_mean"]) <= 2e-5, f"({cid},{ppc}) jet_e mismatch"
            assert abs(be_jump - ref["bulk_e_step1_jump"]) <= 2e-6

    # Welch Lz=4 vs Lz=1 tests (ppc=32)
    ts = [all_cases[0]["series"][j]["t"] for j in range(33)]
    for label, c_hi, c_lo, i_pk in (("pert_0.024", 3, 0, 16), ("pert_0.120", 7, 4, 6)):
        ref_t = summary["Lz_welch_tests_ppc32"][label]
        f_hi = [c["series"][-1]["flux_range"] for c in all_cases if c["case"] == c_hi and c["ppc"] == 32]
        f_lo = [c["series"][-1]["flux_range"] for c in all_cases if c["case"] == c_lo and c["ppc"] == 32]
        df, fse, ft = welch(f_hi, f_lo)
        assert abs(df - ref_t["Fend_Lz4_minus_Lz1"]["diff"]) <= 2e-6
        assert abs(fse - ref_t["Fend_Lz4_minus_Lz1"]["se"]) <= 2e-6
        assert abs(ft - ref_t["Fend_Lz4_minus_Lz1"]["welch_t"]) <= 2e-3
        b_hi = [c["series"][-1]["Eb"] - c["series"][0]["Eb"] for c in all_cases if c["case"] == c_hi and c["ppc"] == 32]
        b_lo = [c["series"][-1]["Eb"] - c["series"][0]["Eb"] for c in all_cases if c["case"] == c_lo and c["ppc"] == 32]
        db, bse, bt = welch(b_hi, b_lo)
        assert abs(db - ref_t["dEb_Lz4_minus_Lz1"]["diff"]) <= 2e-6
        assert abs(bt - ref_t["dEb_Lz4_minus_Lz1"]["welch_t"]) <= 2e-3
        r_hi = [
            (c["series"][i_pk + 1]["flux_range"] - c["series"][i_pk]["flux_range"]) / ((ts[i_pk + 1] - ts[i_pk]) * B02)
            for c in all_cases if c["case"] == c_hi and c["ppc"] == 32
        ]
        r_lo = [
            (c["series"][i_pk + 1]["flux_range"] - c["series"][i_pk]["flux_range"]) / ((ts[i_pk + 1] - ts[i_pk]) * B02)
            for c in all_cases if c["case"] == c_lo and c["ppc"] == 32
        ]
        dr, rse, rt = welch(r_hi, r_lo)
        assert abs(dr - ref_t["Rpk_Lz4_minus_Lz1"]["diff"]) <= 2e-5
        assert abs(rt - ref_t["Rpk_Lz4_minus_Lz1"]["welch_t"]) <= 2e-3

    # ppc=16 vs ppc=32 scaling ratios (1/ppc drift & 1/sqrt(ppc) jet_e noise)
    ratios = {}
    for label, cids in (("pert_0.024", (0, 1, 2, 3)), ("pert_0.120", (4, 5, 6, 7))):
        ref_p = summary["ppc_convergence_and_noise"][label]
        g16 = [c for c in all_cases if c["case"] in cids and c["ppc"] == 16]
        g32 = [c for c in all_cases if c["case"] in cids and c["ppc"] == 32]
        de16 = statistics.mean((c["series"][-1]["Etot"] - c["series"][0]["Etot"]) / c["series"][0]["Etot"] for c in g16)
        de32 = statistics.mean((c["series"][-1]["Etot"] - c["series"][0]["Etot"]) / c["series"][0]["Etot"] for c in g32)
        d_ratio = de16 / de32
        assert 1.90 <= d_ratio <= 2.10, f"{label}: unexpected 1/ppc drift ratio {d_ratio}"
        assert abs(d_ratio - ref_p["dEtot_ratio_16_over_32"]) <= 2e-4
        je16 = statistics.mean(max(r["species"][1]["jet_max"] for r in c["series"][1:]) for c in g16)
        je32 = statistics.mean(max(r["species"][1]["jet_max"] for r in c["series"][1:]) for c in g32)
        j_ratio = je16 / je32
        assert 1.30 <= j_ratio <= 1.50, f"{label}: unexpected 1/sqrt(ppc) jet_e ratio {j_ratio}"
        assert abs(j_ratio - ref_p["jet_e_ratio_16_over_32"]) <= 2e-4
        bj16 = statistics.mean(c["series"][1]["species"][1]["bulk"] - c["series"][0]["species"][1]["bulk"] for c in g16)
        bj32 = statistics.mean(c["series"][1]["species"][1]["bulk"] - c["series"][0]["species"][1]["bulk"] for c in g32)
        b_ratio = bj16 / bj32
        assert 1.80 <= b_ratio <= 2.10, f"{label}: unexpected 1/ppc bulk_e jump ratio {b_ratio}"
        assert abs(b_ratio - ref_p["bulk_e_jump_ratio_16_over_32"]) <= 2e-4
        ratios[label] = (d_ratio, j_ratio, b_ratio)

    return {
        "max_gauss": max_gauss,
        "max_divb": max_divb,
        "max_et_resid": max_et_resid,
        "max_rand_resid": max_rand_resid,
        "max_dp": max_dp,
        "spec_min": spec_min,
        "spec_max": spec_max,
        "ratios": ratios,
    }


def run_tamper_tests(shards, summary):
    def clone_case_snapshot(data, shard_idx, case_idx, snap_idx):
        out = list(data)
        sh = dict(out[shard_idx])
        cases = list(sh["cases"])
        c = dict(cases[case_idx])
        series = list(c["series"])
        r = copy.deepcopy(series[snap_idx])
        series[snap_idx] = r
        c["series"] = series
        cases[case_idx] = c
        sh["cases"] = cases
        out[shard_idx] = sh
        return out, c, r

    def find_indices(data, cid, ppc):
        for si, sh in enumerate(data):
            for ci, c in enumerate(sh["cases"]):
                if c["case"] == cid and c["ppc"] == ppc:
                    return si, ci
        raise RuntimeError("target case not found")

    def t1_gauss(d):
        out, _, r = clone_case_snapshot(d, 0, 0, 10)
        r["gauss"] = 1e-6
        return out

    def t2_divb(d):
        out, _, r = clone_case_snapshot(d, 0, 0, 10)
        r["divB"] = 1e-6
        return out

    def t3_etot(d):
        out, _, r = clone_case_snapshot(d, 0, 0, 15)
        r["Etot"] += 1e-7
        return out

    def t4_random(d):
        out, _, r = clone_case_snapshot(d, 1, 0, 15)
        r["species"][0]["random"] += 1e-7
        return out

    def t5_spectrum(d):
        out, _, r = clone_case_snapshot(d, 2, 0, 15)
        r["species"][1]["spectrum"][20] += 0.01
        return out

    def t6_momentum(d):
        out, _, r = clone_case_snapshot(d, 3, 0, 20)
        r["P"][0] += 1e-4
        return out

    def t7_flux_range(d):
        si, ci = find_indices(d, 4, 32)
        out, _, r = clone_case_snapshot(d, si, ci, -1)
        r["flux_range"] += 0.005
        return out

    def t8_eb_compensated(d):
        si, ci = find_indices(d, 7, 32)
        out, _, r = clone_case_snapshot(d, si, ci, -1)
        r["Eb"] -= 0.0002
        r["species"][0]["kinetic"] += 0.0002
        r["species"][0]["random"] += 0.0002
        return out

    def t9_nan_ez(d):
        out, _, r = clone_case_snapshot(d, 1, 5, 3)
        r["Ez_sheet_mean"] = float("nan")
        return out

    def t10_incomplete(d):
        out = list(d)
        sh = dict(out[2])
        cases = list(sh["cases"])
        c = dict(cases[7])
        c["complete"] = False
        cases[7] = c
        sh["cases"] = cases
        out[2] = sh
        return out

    def t11_drift_scaling(d):
        si, ci = find_indices(d, 4, 16)
        out, _, r = clone_case_snapshot(d, si, ci, -1)
        r["Etot"] += 0.0005
        r["species"][1]["kinetic"] += 0.0005
        r["species"][1]["random"] += 0.0005
        return out

    def t12_jet_noise_scaling(d):
        si, ci = find_indices(d, 6, 32)
        out, _, r = clone_case_snapshot(d, si, ci, 12)
        r["species"][1]["jet_max"] += 0.05
        return out

    tests = [
        ("T1_gauss_law_violation", t1_gauss),
        ("T2_divB_violation", t2_divb),
        ("T3_etot_accounting_mismatch", t3_etot),
        ("T4_random_decomp_mismatch", t4_random),
        ("T5_density_spectrum_violation", t5_spectrum),
        ("T6_momentum_drift_violation", t6_momentum),
        ("T7_flux_range_observable_shift", t7_flux_range),
        ("T8_compensated_Eb_shift", t8_eb_compensated),
        ("T9_nan_Ez_sheet_mean", t9_nan_ez),
        ("T10_incomplete_realization", t10_incomplete),
        ("T11_ppc16_energy_drift_shift", t11_drift_scaling),
        ("T12_ppc32_electron_jet_noise_shift", t12_jet_noise_scaling),
    ]

    results = []
    for name, mutator in tests:
        mutated = mutator(shards)
        caught = False
        try:
            check_physics_and_summary(mutated, summary)
        except AssertionError:
            caught = True
        if not caught:
            raise RuntimeError(f"Tamper test FAILED to reject mutation: {name}")
        results.append(name)
    return results


def main():
    dman, shards = load_archive()
    with open(os.path.join(ROOT, "summary.json"), "r", encoding="utf-8") as fh:
        summary = json.load(fh)
    metrics = check_physics_and_summary(shards, summary)
    rejected = run_tamper_tests(shards, summary)

    print("PC-008963 VERIFICATION PASSED")
    print(f"data_files: {len(dman['files'])} gz_bytes={dman['total_gz_bytes']} raw_bytes={dman['total_raw_bytes']}")
    print("completeness: 4 shards, 512/512 complete, 16896 snapshots, 16 strata x 32 realizations")
    print(f"max_gauss_err: {metrics['max_gauss']:.4e} (bound <= 1.0000e-17)")
    print(f"max_divB_err: {metrics['max_divb']:.4e} (bound <= 1.0000e-17)")
    print(f"max_Etot_accounting_resid: {metrics['max_et_resid']:.4e} (bound <= 1.0000e-09)")
    print(f"max_random_decomp_resid: {metrics['max_rand_resid']:.4e} (bound <= 1.0000e-09)")
    print(f"max_momentum_drift: {metrics['max_dp']:.4e} (bound <= 5.0000e-06)")
    print(f"spec_sum_range: [{metrics['spec_min']:.6f}, {metrics['spec_max']:.6f}] (analytic 1.982227)")
    for label in ("pert_0.024", "pert_0.120"):
        dr, jr, br = metrics["ratios"][label]
        p = summary["ppc_convergence_and_noise"][label]
        lz = summary["Lz_welch_tests_ppc32"][label]
        print(
            f"{label}: dEtot(ppc16/32)={p['dEtot_rel_pct_ppc16']:.4f}%/{p['dEtot_rel_pct_ppc32']:.4f}% "
            f"(ratio={dr:.4f}) jet_e(16/32)={jr:.4f} bulk_e_jump(16/32)={br:.4f}"
        )
        print(
            f"{label}_Lz4_minus_Lz1_ppc32: dFend={lz['Fend_Lz4_minus_Lz1']['diff']:+.6f}"
            f"+/-{lz['Fend_Lz4_minus_Lz1']['se']:.6f} (t={lz['Fend_Lz4_minus_Lz1']['welch_t']:+.3f}) "
            f"dRpk={lz['Rpk_Lz4_minus_Lz1']['diff']:+.5f} (t={lz['Rpk_Lz4_minus_Lz1']['welch_t']:+.3f})"
        )
    print("strata_summary_ppc32:")
    for s in summary["strata"]:
        if s["ppc"] == 32:
            print(
                f"  case={s['case']} Lz={s['Lz']:.1f} pert={s['pert']:.3f} "
                f"F0={s['F0']:.5f} Fend={s['Fend']:.5f}+/-{s['Fend_sem']:.5f} "
                f"dF/psi={s['dF_over_psi_avail']:.4f} Rpk/B02={s['R_pk_mean_B02']:.4f} "
                f"Rpk/Bxa2={s['R_pk_mean_Bxa2']:.4f} dEb={s['dEb']:+.5f} "
                f"dEt/|dEb|={s['dEtot_over_abs_dEb']:.3f}"
            )
    print(f"tamper_tests_rejected: {len(rejected)}/12")
    for name in rejected:
        print(f"  REJECTED {name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
