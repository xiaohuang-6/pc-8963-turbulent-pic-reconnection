#!/usr/bin/env python3
"""Pure-stdlib verifier and fail-closed tamper suite for PC-008963 (revision-1).

Verifies:
  1. SHA-256 and byte sizes (compressed & decompressed) in data/manifest.json
     across all 9 archived files (4 simulation shards, problem metadata,
     unmodified solve.cpp, unit tests, 2D controls, and fine dt_out=0.12 runs).
  2. Schema, completeness, parameter invariance, and finiteness across all 4
     shards (512 realizations x 33 snapshots = 16,896 snapshots).
  3. Physical invariants: Gauss's law, div B = 0, exact energy accounting,
     bulk/random decomposition, particle-number (density) conservation,
     initial Harris magnetic energy and filtered flux_range, momentum
     conservation, and O(1/ppc) secular energy-drift scaling.
  4. Exact reproduction of all 16-stratum observables (including linear-fit
     rates over t=[12.52, 100] with OLS and realization SEs, time-averaged
     rates, and post-minimum rates), pooled rates, Welch tests (Lz=4 vs Lz=1)
     at both ppc=16 and ppc=32, pert=0.024 ppc32-minus-ppc16 checks by Lz,
     aliasing neighbor slopes, and ppc=16 vs 32 noise/convergence ratios.
  5. Raw unit-test outputs (data/unit_tests.json.gz), all six 2D nz=1 controls
     (data/controls_2d.json.gz), and all three finely sampled dt_out=0.12 3D
     histories (data/fine_history.json.gz) including exact timestamp overlap
     with the 3D archive shards and high-frequency DFT oscillation periods.
  6. 16 fail-closed tamper tests perturbing real physical observables.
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
        "controls_2d.json.gz",
        "fine_history.json.gz",
        "problem.json.gz",
        "results_0.json.gz",
        "results_1.json.gz",
        "results_2.json.gz",
        "results_3.json.gz",
        "solve.cpp.gz",
        "unit_tests.json.gz",
    ]
    assert sorted(dman["files"].keys()) == expected_files, "data manifest file list mismatch"
    tot_gz = 0
    tot_raw = 0
    shards = []
    extras = {}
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
        elif fn in ("unit_tests.json.gz", "controls_2d.json.gz", "fine_history.json.gz"):
            extras[fn] = json.loads(raw_bytes)
    assert tot_gz == dman["total_gz_bytes"], "total_gz_bytes mismatch"
    assert tot_raw == dman["total_raw_bytes"], "total_raw_bytes mismatch"
    return dman, shards, extras


def welch(a, b):
    ma, mb = statistics.mean(a), statistics.mean(b)
    se = math.sqrt(statistics.variance(a) / len(a) + statistics.variance(b) / len(b))
    return ma - mb, se, (ma - mb) / se


def ols(xs, ys):
    n = len(xs)
    mx = sum(xs) / n
    my = sum(ys) / n
    sxx = sum((x - mx) ** 2 for x in xs)
    sxy = sum((x - mx) * (y - my) for x, y in zip(xs, ys))
    slope = sxy / sxx
    intercept = my - slope * mx
    sse = sum((y - (intercept + slope * x)) ** 2 for x, y in zip(xs, ys))
    se = math.sqrt(sse / ((n - 2) * sxx))
    sst = sum((y - my) ** 2 for y in ys)
    r2 = 1.0 - sse / sst
    return slope, se, intercept, r2


def hf_peak(ts, ys, p_min=0.35, p_max=2.0):
    n = len(ts)
    mx, my = sum(ts) / n, sum(ys) / n
    b = sum((x - mx) * (y - my) for x, y in zip(ts, ys)) / sum((x - mx) ** 2 for x in ts)
    a = my - b * mx
    xs = [y - (a + b * x) for x, y in zip(ts, ys)]
    best = (0.0, 0.0)
    f_lo, f_hi = 1.0 / p_max, 1.0 / p_min
    M = 1200
    for m in range(M + 1):
        f = f_lo + (f_hi - f_lo) * m / M
        re = sum(xs[j] * math.cos(2.0 * math.pi * f * ts[j]) for j in range(n))
        im = sum(xs[j] * math.sin(2.0 * math.pi * f * ts[j]) for j in range(n))
        amp = 2.0 * math.sqrt(re * re + im * im) / n
        if amp > best[0]:
            best = (amp, 1.0 / f)
    return best[1], best[0]


def check_physics_and_summary(shards, extras, summary):
    assert len(shards) == 4, "expected 4 shards"
    all_cases = []
    archive_map = {}
    for idx, sh in enumerate(shards):
        assert sh.get("problem") == "PC-8963", f"shard {idx}: wrong problem"
        assert sh.get("task") == idx, f"shard {idx}: wrong task id"
        assert sh.get("failed") == 0, f"shard {idx}: nonzero failed count"
        cases = sh.get("cases")
        assert isinstance(cases, list) and len(cases) == 128, f"shard {idx}: expected 128 cases"
        all_cases.extend(cases)
        for c in cases:
            archive_map[(c["case"], c["ppc"], c["seed_pair"])] = c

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
    eb_harris = sum(
        0.5 * ((B0 * math.tanh(math.cos(ky * j * dx) / (ky * delta))) ** 2 + (0.5 * B0) ** 2) for j in range(ny)
    ) / ny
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
        f0_analytic = (2.0 * B0 * expected_pert / kx) * f_filter
        assert abs(series[0]["flux_range"] - f0_analytic) / f0_analytic < 5e-3, (
            f"case idx {ci}: F0={series[0]['flux_range']} vs analytic={f0_analytic}"
        )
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
    ts = [all_cases[0]["series"][j]["t"] for j in range(33)]
    j_fit0 = 4  # t = 12.52
    assert abs(ts[j_fit0] - 12.52) < 1e-6
    strata_map = {(s["case"], s["ppc"]): s for s in summary["strata"]}
    assert len(strata_map) == 16
    for cid in range(8):
        for ppc in (16, 32):
            grp = [c for c in all_cases if c["case"] == cid and c["ppc"] == ppc]
            ref = strata_map[(cid, ppc)]
            fs = [statistics.mean(c["series"][j]["flux_range"] for c in grp) for j in range(33)]
            f_end_sem = statistics.stdev(c["series"][-1]["flux_range"] for c in grp) / math.sqrt(len(grp))
            f_min = min(fs)
            jmin = fs.index(f_min)
            t_min = ts[jmin]

            sl, sl_ols_se, _, sl_r2 = ols(ts[j_fit0:], fs[j_fit0:])
            re_slopes = [ols(ts[j_fit0:], [c["series"][j]["flux_range"] for j in range(j_fit0, 33)])[0] / B02 for c in grp]
            re_se = statistics.stdev(re_slopes) / math.sqrt(len(grp))

            r_avg_vals = [(c["series"][-1]["flux_range"] - c["series"][0]["flux_range"]) / (ts[-1] * B02) for c in grp]
            r_avg = statistics.mean(r_avg_vals)
            r_avg_se = statistics.stdev(r_avg_vals) / math.sqrt(len(grp))
            r_post_vals = [(c["series"][-1]["flux_range"] - c["series"][jmin]["flux_range"]) / ((ts[-1] - t_min) * B02) for c in grp]
            r_post = statistics.mean(r_post_vals)
            r_post_se = statistics.stdev(r_post_vals) / math.sqrt(len(grp))

            rates = [(fs[j + 1] - fs[j]) / ((ts[j + 1] - ts[j]) * B02) for j in range(32)]
            r_pk = max(rates)
            i_pk = rates.index(r_pk)
            r_pk_vals = [
                (c["series"][i_pk + 1]["flux_range"] - c["series"][i_pk]["flux_range"])
                / ((ts[i_pk + 1] - ts[i_pk]) * B02)
                for c in grp
            ]
            r_pk_sem = statistics.stdev(r_pk_vals) / math.sqrt(len(grp))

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
            assert abs(sl / B02 - ref["R_fit_12p5_100_B02"]) <= 2e-5, f"({cid},{ppc}) R_fit mismatch"
            assert abs(sl_ols_se / B02 - ref["R_fit_12p5_100_ols_se_B02"]) <= 2e-5
            assert abs(re_se - ref["R_fit_12p5_100_real_se_B02"]) <= 2e-5
            assert abs(sl / bxa2 - ref["R_fit_12p5_100_Bxa2"]) <= 2e-5
            assert abs(sl_r2 - ref["R_fit_12p5_100_R2"]) <= 2e-4
            assert abs(r_avg - ref["R_avg_B02"]) <= 2e-5
            assert abs(r_avg_se - ref["R_avg_se_B02"]) <= 2e-5
            assert abs(r_avg * B02 / bxa2 - ref["R_avg_Bxa2"]) <= 2e-5
            assert abs(r_post - ref["R_post_B02"]) <= 2e-5
            assert abs(r_post_se - ref["R_post_se_B02"]) <= 2e-5
            assert abs(r_post * B02 / bxa2 - ref["R_post_Bxa2"]) <= 2e-5
            assert abs(r_pk - ref["R_pk_aliased_1interval_B02"]) <= 2e-5
            assert abs(r_pk * B02 / bxa2 - ref["R_pk_aliased_1interval_Bxa2"]) <= 2e-5
            assert abs(r_pk_sem - ref["R_pk_aliased_1interval_sem_B02"]) <= 2e-5
            assert abs((ebf - eb0) - ref["dEb"]) <= 2e-6, f"({cid},{ppc}) dEb mismatch"
            assert abs(dei - ref["dEk_i"]) <= 2e-6
            assert abs(dee - ref["dEk_e"]) <= 2e-6
            assert abs((ef - e0) / e0 * 100.0 - ref["dEtot_rel_pct"]) <= 2e-5
            assert abs((ef - e0) / abs(ebf - eb0) - ref["dEtot_over_abs_dEb"]) <= 2e-4
            assert abs(je_pk - ref["jet_max_e_mean"]) <= 2e-5, f"({cid},{ppc}) jet_e mismatch"
            assert abs(be_jump - ref["bulk_e_step1_jump"]) <= 2e-6

    # Pooled fitted/averaged rates
    for label, cids in (("pert_0.024", (0, 1, 2, 3)), ("pert_0.120", (4, 5, 6, 7))):
        for ppc in (16, 32):
            grp = [c for c in all_cases if c["case"] in cids and c["ppc"] == ppc]
            ref_pr = summary["pooled_fitted_and_averaged_rates"][label][f"ppc_{ppc}"]
            fs = [statistics.mean(c["series"][j]["flux_range"] for c in grp) for j in range(33)]
            sl, sl_se, _, sl_r2 = ols(ts[j_fit0:], fs[j_fit0:])
            re_slopes = [ols(ts[j_fit0:], [c["series"][j]["flux_range"] for j in range(j_fit0, 33)])[0] / B02 for c in grp]
            re_se = statistics.stdev(re_slopes) / math.sqrt(len(grp))
            assert abs(sl / B02 - ref_pr["R_fit_B02"]) <= 2e-5
            assert abs(sl / bxa2 - ref_pr["R_fit_Bxa2"]) <= 2e-5
            assert abs(sl_se / B02 - ref_pr["R_fit_ols_se_B02"]) <= 2e-5
            assert abs(re_se - ref_pr["R_fit_real_se_B02"]) <= 2e-5
            assert abs(sl_r2 - ref_pr["R_fit_R2"]) <= 2e-4

    # Aliasing neighbor slopes (case=4, ppc=32)
    grp4 = [c for c in all_cases if c["case"] == 4 and c["ppc"] == 32]
    fs4 = [statistics.mean(c["series"][j]["flux_range"] for c in grp4) for j in range(33)]
    rates4 = [(fs4[j + 1] - fs4[j]) / ((ts[j + 1] - ts[j]) * B02) for j in range(32)]
    for j in range(3, 10):
        key = f"j{j}_{ts[j]:.2f}_{ts[j+1]:.2f}"
        assert abs(rates4[j] - summary["aliasing_diagnostic_case4_ppc32"]["intervals_B02"][key]) <= 2e-5
    assert rates4[5] < 0 and rates4[6] > 0 and rates4[7] < 0, "expected alternating slopes around j=6"

    # Welch Lz=4 vs Lz=1 tests at BOTH ppc=16 and ppc=32
    for ppc in (16, 32):
        blk = summary[f"Lz_welch_tests_ppc{ppc}"]
        for label, c_hi, c_lo in (("pert_0.024", 3, 0), ("pert_0.120", 7, 4)):
            ref_t = blk[label]
            f_hi = [c["series"][-1]["flux_range"] for c in all_cases if c["case"] == c_hi and c["ppc"] == ppc]
            f_lo = [c["series"][-1]["flux_range"] for c in all_cases if c["case"] == c_lo and c["ppc"] == ppc]
            df, fse, ft = welch(f_hi, f_lo)
            assert abs(df - ref_t["Fend_Lz4_minus_Lz1"]["diff"]) <= 2e-6
            assert abs(fse - ref_t["Fend_Lz4_minus_Lz1"]["se"]) <= 2e-6
            assert abs(ft - ref_t["Fend_Lz4_minus_Lz1"]["welch_t"]) <= 2e-3

            fl_hi = [statistics.mean(c["series"][j]["flux_range"] for j in range(24, 33)) for c in all_cases if c["case"] == c_hi and c["ppc"] == ppc]
            fl_lo = [statistics.mean(c["series"][j]["flux_range"] for j in range(24, 33)) for c in all_cases if c["case"] == c_lo and c["ppc"] == ppc]
            dfl, flse, flt = welch(fl_hi, fl_lo)
            assert abs(dfl - ref_t["F_75_100_Lz4_minus_Lz1"]["diff"]) <= 2e-6
            assert abs(flt - ref_t["F_75_100_Lz4_minus_Lz1"]["welch_t"]) <= 2e-3

            sl_hi = [ols(ts[j_fit0:], [c["series"][j]["flux_range"] for j in range(j_fit0, 33)])[0] / B02 for c in all_cases if c["case"] == c_hi and c["ppc"] == ppc]
            sl_lo = [ols(ts[j_fit0:], [c["series"][j]["flux_range"] for j in range(j_fit0, 33)])[0] / B02 for c in all_cases if c["case"] == c_lo and c["ppc"] == ppc]
            dsl, slse, slt = welch(sl_hi, sl_lo)
            assert abs(dsl - ref_t["R_fit_B02_Lz4_minus_Lz1"]["diff"]) <= 2e-5
            assert abs(slt - ref_t["R_fit_B02_Lz4_minus_Lz1"]["welch_t"]) <= 2e-3

            b_hi = [c["series"][-1]["Eb"] - c["series"][0]["Eb"] for c in all_cases if c["case"] == c_hi and c["ppc"] == ppc]
            b_lo = [c["series"][-1]["Eb"] - c["series"][0]["Eb"] for c in all_cases if c["case"] == c_lo and c["ppc"] == ppc]
            db, bse, bt = welch(b_hi, b_lo)
            assert abs(db - ref_t["dEb_Lz4_minus_Lz1"]["diff"]) <= 2e-6
            assert abs(bt - ref_t["dEb_Lz4_minus_Lz1"]["welch_t"]) <= 2e-3

    # Verify pert=0.024 ppc32 - ppc16 by Lz
    for cid in range(4):
        f16 = [c["series"][-1]["flux_range"] for c in all_cases if c["case"] == cid and c["ppc"] == 16]
        f32 = [c["series"][-1]["flux_range"] for c in all_cases if c["case"] == cid and c["ppc"] == 32]
        df, se, t = welch(f32, f16)
        ref_d = summary["pert_0.024_Fend_ppc32_minus_ppc16_by_Lz"][f"Lz_{cid+1}"]
        assert abs(df - ref_d["diff_32_minus_16"]) <= 2e-6
        assert abs(se - ref_d["se"]) <= 2e-6
        assert abs(t - ref_d["welch_t"]) <= 2e-3

    # ppc=16 vs ppc=32 scaling ratios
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

    # Verify raw unit tests (data/unit_tests.json.gz)
    ut = extras["unit_tests.json.gz"]
    assert ut["schema"] == "pc-8963-unit-tests-v1"
    u_ref = summary["local_solver_unit_checks"]
    b_runs = ut["boris_cyclotron"]["runs"]
    assert len(b_runs) == 4
    assert 3.99 <= b_runs[-1]["conv_ratio"] <= 4.01, "Boris convergence ratio out of bounds"
    assert abs(b_runs[-1]["rel_du_err"] - u_ref["boris_cyclotron_N320_rel_err"]) <= 1e-10
    assert abs(round(b_runs[-1]["conv_ratio"], 4) - u_ref["boris_cyclotron_conv_ratio_N160_to_N320"]) <= 1e-4
    assert max(r["rel_dgamma_err"] for r in b_runs) <= 1e-14
    assert ut["boris_cyclotron"]["rotation_sign_check"]["u_y_after_1step"] > 0.0
    assert abs(ut["exb_drift"]["vx_mean"] - 0.05) <= 1e-5
    assert abs(ut["exb_drift"]["vx_mean"] - u_ref["exb_drift_vx_mean"]) <= 1e-10
    assert abs(ut["vacuum_wave"]["amp_ratio"] - 1.0) <= 1e-14
    assert ut["vacuum_wave"]["phase_err_vs_exp_minus_ikT"] <= 1e-14
    assert ut["vacuum_wave"]["gaussErr"] == 0 and ut["vacuum_wave"]["divB"] == 0
    assert 3.5 <= ut["dt_refinement"]["conv_ratio"] <= 4.2
    assert abs(round(ut["dt_refinement"]["conv_ratio"], 4) - u_ref["dt_half_flux_conv_ratio"]) <= 1e-4
    assert ut["harris_equilibrium_t0"]["max_abs_rho"] <= 1e-14
    assert abs(ut["harris_equilibrium_t0"]["max_abs_rho"] - u_ref["harris_t0_max_abs_rho"]) <= 1e-18
    assert abs(round(ut["continuity_residual"]["rel_resid"], 4) - u_ref["continuity_rel_resid_small"]) <= 1e-4

    # Verify 2D controls (data/controls_2d.json.gz)
    c2d = extras["controls_2d.json.gz"]
    assert c2d["schema"] == "pc-8963-controls-2d-v1"
    expected_ctrls = [
        "p0024_2d_g0_t300",
        "p0024_2d_t100",
        "p0024_2d_t300",
        "p012_2d_t100",
        "p012_2d_t300",
        "p0_2d_t100",
    ]
    assert sorted(c2d["runs"].keys()) == expected_ctrls
    for k in expected_ctrls:
        run = c2d["runs"][k]
        inp = run["inputs"]
        ser = run["series"]
        ref_c = summary["controls_2d_summary"][k]
        assert inp["nz"] == 1 and inp["e_z0_factor"] == 1.15
        assert len(ser) == ref_c["n_snapshots"]
        assert abs(ser[-1]["t"] - ref_c["t_end"]) <= 1e-6
        fl = 0.0
        lo = 1e50
        hi = -1e50
        for ii in range(nx):
            fl -= B0 * inp["pert"] * 1.15 * f_filter * math.sin(kx * ii * dx) * dx
            lo = min(lo, fl)
            hi = max(hi, fl)
        f0_2d_disc = hi - lo
        assert abs(ser[0]["flux_range"] - f0_2d_disc) <= 1e-9, f"{k}: 2D F0 mismatch"
        assert max(r["gaussErr"] for r in ser) <= 1e-17
        assert max(r["divB"] for r in ser) <= 1e-17
        for r in ser:
            assert all(math.isfinite(v) for v in r.values())
        m2_max = max(r["By_m2_over_B0"] for r in ser)
        assert abs(ser[-1]["flux_range"] - ref_c["Fend"]) <= 2e-5
        assert abs(m2_max - ref_c["By_m2_over_B0_max"]) <= 2e-4, f"{k}: By_m2_max mismatch"
        assert abs(ser[-1]["dEb"] - ref_c["dEb"]) <= 2e-6
        assert abs(ser[-1]["dEtot"] - ref_c["dEtot"]) <= 2e-6

    # Verify fine dt_out=0.12 histories (data/fine_history.json.gz)
    fine = extras["fine_history.json.gz"]
    assert fine["schema"] == "pc-8963-fine-history-v1"
    expected_fine = ["case0_ppc16_rep0_t65", "case4_ppc16_rep0_t100", "case4_ppc32_rep1_t36"]
    assert sorted(fine["runs"].keys()) == expected_fine
    fine_checks = {}
    for k in expected_fine:
        run = fine["runs"][k]
        inp = run["inputs"]
        ser = run["series"]
        ref_f = summary["fine_history_summary"][k]
        assert inp["nz"] == 8 and abs(inp["dt_out"] - 0.12) <= 1e-6
        assert len(ser) == ref_f["n_snapshots"]
        assert max(r["gaussErr"] for r in ser) <= 1e-17
        assert max(r["divB"] for r in ser) <= 1e-17
        for r in ser:
            assert all(math.isfinite(v) for v in r.values())
        cid = 4 if inp["pert"] == 0.12 else 0
        arch = archive_map[(cid, inp["ppc"], inp["seed_pair"])]
        by_t = {round(r["t"], 4): r for r in ser}
        n_match = 0
        max_df = 0.0
        max_deb = 0.0
        for ar in arch["series"]:
            tk = round(ar["t"], 4)
            if tk in by_t:
                n_match += 1
                max_df = max(max_df, abs(by_t[tk]["flux_range"] - ar["flux_range"]))
                max_deb = max(max_deb, abs(by_t[tk]["Eb"] - ar["Eb"]))
        assert n_match == ref_f["archive_exact_matches"] and n_match >= 4, f"{k}: insufficient archive matches"
        assert max_df <= 1e-9, f"{k}: archive flux_range mismatch ({max_df})"
        assert max_deb <= 1e-9, f"{k}: archive Eb mismatch ({max_deb})"
        sub_36 = [r for r in ser if 12.48 <= r["t"] <= 36.0]
        p_36, _ = hf_peak([r["t"] for r in sub_36], [r["flux_range"] for r in sub_36])
        assert abs(p_36 - ref_f["hf_period_12p48_36"]) <= 2e-3, f"{k}: hf period mismatch ({p_36})"
        fine_checks[k] = (n_match, max_df, p_36)

    return {
        "max_gauss": max_gauss,
        "max_divb": max_divb,
        "max_et_resid": max_et_resid,
        "max_rand_resid": max_rand_resid,
        "max_dp": max_dp,
        "spec_min": spec_min,
        "spec_max": spec_max,
        "ratios": ratios,
        "fine_checks": fine_checks,
    }


def run_tamper_tests(shards, extras, summary):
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

    def t1_gauss(d, e, s):
        out, _, r = clone_case_snapshot(d, 0, 0, 10)
        r["gauss"] = 1e-6
        return out, e, s

    def t2_divb(d, e, s):
        out, _, r = clone_case_snapshot(d, 0, 0, 10)
        r["divB"] = 1e-6
        return out, e, s

    def t3_etot(d, e, s):
        out, _, r = clone_case_snapshot(d, 0, 0, 15)
        r["Etot"] += 1e-7
        return out, e, s

    def t4_random(d, e, s):
        out, _, r = clone_case_snapshot(d, 1, 0, 15)
        r["species"][0]["random"] += 1e-7
        return out, e, s

    def t5_spectrum(d, e, s):
        out, _, r = clone_case_snapshot(d, 2, 0, 15)
        r["species"][1]["spectrum"][20] += 0.01
        return out, e, s

    def t6_momentum(d, e, s):
        out, _, r = clone_case_snapshot(d, 3, 0, 20)
        r["P"][0] += 1e-4
        return out, e, s

    def t7_flux_range(d, e, s):
        si, ci = find_indices(d, 4, 32)
        out, _, r = clone_case_snapshot(d, si, ci, -1)
        r["flux_range"] += 0.005
        return out, e, s

    def t8_eb_compensated(d, e, s):
        si, ci = find_indices(d, 7, 32)
        out, _, r = clone_case_snapshot(d, si, ci, -1)
        r["Eb"] -= 0.0002
        r["species"][0]["kinetic"] += 0.0002
        r["species"][0]["random"] += 0.0002
        return out, e, s

    def t9_nan_ez(d, e, s):
        out, _, r = clone_case_snapshot(d, 1, 5, 3)
        r["Ez_sheet_mean"] = float("nan")
        return out, e, s

    def t10_incomplete(d, e, s):
        out = list(d)
        sh = dict(out[2])
        cases = list(sh["cases"])
        c = dict(cases[7])
        c["complete"] = False
        cases[7] = c
        sh["cases"] = cases
        out[2] = sh
        return out, e, s

    def t11_drift_scaling(d, e, s):
        si, ci = find_indices(d, 4, 16)
        out, _, r = clone_case_snapshot(d, si, ci, -1)
        r["Etot"] += 0.0005
        r["species"][1]["kinetic"] += 0.0005
        r["species"][1]["random"] += 0.0005
        return out, e, s

    def t12_jet_noise_scaling(d, e, s):
        si, ci = find_indices(d, 6, 32)
        out, _, r = clone_case_snapshot(d, si, ci, 12)
        r["species"][1]["jet_max"] += 0.05
        return out, e, s

    def t13_unit_test_boris(d, e, s):
        e2 = copy.deepcopy(e)
        e2["unit_tests.json.gz"]["boris_cyclotron"]["runs"][-1]["conv_ratio"] = 3.5
        return d, e2, s

    def t14_control_2d_m2(d, e, s):
        e2 = copy.deepcopy(e)
        for r in e2["controls_2d.json.gz"]["runs"]["p012_2d_t100"]["series"]:
            r["By_m2_over_B0"] *= 0.5
        return d, e2, s

    def t15_fine_history_overlap(d, e, s):
        e2 = copy.deepcopy(e)
        e2["fine_history.json.gz"]["runs"]["case4_ppc16_rep0_t100"]["series"][0]["flux_range"] += 1e-6
        return d, e2, s

    def t16_lz_welch_ppc16(d, e, s):
        s2 = copy.deepcopy(s)
        s2["Lz_welch_tests_ppc16"]["pert_0.024"]["Fend_Lz4_minus_Lz1"]["diff"] = -0.000345
        return d, e, s2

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
        ("T13_unit_test_boris_conv_shift", t13_unit_test_boris),
        ("T14_control_2d_By_m2_shift", t14_control_2d_m2),
        ("T15_fine_history_archive_overlap_shift", t15_fine_history_overlap),
        ("T16_lz_welch_ppc16_summary_shift", t16_lz_welch_ppc16),
    ]

    results = []
    for name, mutator in tests:
        md, me, ms = mutator(shards, extras, summary)
        caught = False
        try:
            check_physics_and_summary(md, me, ms)
        except AssertionError:
            caught = True
        if not caught:
            raise RuntimeError(f"Tamper test FAILED to reject mutation: {name}")
        results.append(name)
    return results


def main():
    dman, shards, extras = load_archive()
    with open(os.path.join(ROOT, "summary.json"), "r", encoding="utf-8") as fh:
        summary = json.load(fh)
    metrics = check_physics_and_summary(shards, extras, summary)
    rejected = run_tamper_tests(shards, extras, summary)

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
        pr = summary["pooled_fitted_and_averaged_rates"][label]["ppc_32"]
        print(
            f"{label}_pooled_ppc32: Rfit[12.52,100]/B02={pr['R_fit_B02']:.5f}+/-{pr['R_fit_ols_se_B02']:.5f} "
            f"(realSE={pr['R_fit_real_se_B02']:.5f}, R2={pr['R_fit_R2']:.4f}) "
            f"Rfit/Bxa2={pr['R_fit_Bxa2']:.5f}+/-{pr['R_fit_ols_se_Bxa2']:.5f} "
            f"Ravg/Bxa2={pr['R_avg_0_100_Bxa2']:.5f}+/-{pr['R_avg_0_100_se_Bxa2']:.5f}"
        )
        dr, jr, br = metrics["ratios"][label]
        p = summary["ppc_convergence_and_noise"][label]
        print(
            f"{label}: dEtot(ppc16/32)={p['dEtot_rel_pct_ppc16']:.4f}%/{p['dEtot_rel_pct_ppc32']:.4f}% "
            f"(ratio={dr:.4f}) jet_e(16/32)={jr:.4f} bulk_e_jump(16/32)={br:.4f}"
        )
        for ppc in (16, 32):
            lz = summary[f"Lz_welch_tests_ppc{ppc}"][label]
            print(
                f"{label}_Lz4_minus_Lz1_ppc{ppc}: dFend={lz['Fend_Lz4_minus_Lz1']['diff']:+.6f}"
                f"+/-{lz['Fend_Lz4_minus_Lz1']['se']:.6f} (t={lz['Fend_Lz4_minus_Lz1']['welch_t']:+.3f}) "
                f"dRfit={lz['R_fit_B02_Lz4_minus_Lz1']['diff']:+.5f} (t={lz['R_fit_B02_Lz4_minus_Lz1']['welch_t']:+.3f})"
            )
    print("strata_summary_ppc32:")
    for s in summary["strata"]:
        if s["ppc"] == 32:
            print(
                f"  case={s['case']} Lz={s['Lz']:.1f} pert={s['pert']:.3f} "
                f"F0={s['F0']:.5f} Fend={s['Fend']:.5f}+/-{s['Fend_sem']:.5f} "
                f"Rfit/Bxa2={s['R_fit_12p5_100_Bxa2']:.5f}+/-{s['R_fit_12p5_100_ols_se_Bxa2']:.5f} "
                f"Ravg/Bxa2={s['R_avg_Bxa2']:.5f} dEb={s['dEb']:+.5f} dEt/|dEb|={s['dEtot_over_abs_dEb']:.3f}"
            )
    ut = summary["local_solver_unit_checks"]
    print(
        f"unit_tests_verified: boris_conv={ut['boris_cyclotron_conv_ratio_N160_to_N320']:.4f} "
        f"exb_vx={ut['exb_drift_vx_mean']:.6f} vac_phase_err={ut['vacuum_wave_phase_err']:.2e} "
        f"dt_conv={ut['dt_half_flux_conv_ratio']:.4f} harris_rho={ut['harris_t0_max_abs_rho']:.2e} "
        f"cont_rel={ut['continuity_rel_resid_small']:.4f}"
    )
    print("controls_2d_verified: 6 runs (t=100: pert=0.12,0.024,0.0; t=300: pert=0.12,0.024,0.024_g0; e_z0=1.15)")
    for k, (nm, mdf, p36) in metrics["fine_checks"].items():
        print(f"fine_history_verified: {k} archive_matches={nm} max|dF|={mdf:.2e} hf_period_12p48_36={p36:.4f}")
    print(f"tamper_tests_rejected: {len(rejected)}/16")
    for name in rejected:
        print(f"  REJECTED {name}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
