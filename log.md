# Audit and Verification Log — PC-008963

1. **Source audit:** Checked all 4 shards (`results_0.json`–`results_3.json`), `problem.json`, and `solve.cpp`. Confirmed 512/512 complete realizations (`failed = 0`, 33 snapshots each, zero NaN/Inf) and zero identifying/environment strings in all source files.
2. **Line-by-line solver audit & compiled unit checks:** Audited relativistic Boris push, spectral Maxwell update, Gauss/`div B` projections, Harris initialization, particle pairing, Gaussian filter, Parseval energy/momentum diagnostics, `flux_range`, `Ez_sheet_mean`, `jet_max`, `bulk`, `tail_frame`, and `JdotE`.
   - Verified 2nd-order relativistic Boris cyclotron motion (`conv_ratio = 3.9993`, `|dgamma|/gamma <= 7.02e-16`), `E x B` drift (`0.049997` vs `0.05`), vacuum spectral EM dispersion (`1.57e-15`), `dt/2` flux convergence (`3.7935`), and Harris `t=0` neutrality (`3.66e-15`).
   - Quantified filtered continuity residual (`0.7437` relative on `small`), `1/ppc` secular energy drift, `1/sqrt(ppc)` electron `jet_max` shot noise, `1/ppc` electron `bulk_e` step-1 noise jump, and half-step-staggered `JdotE` negative electron bias.
   - No coding bug found requiring a patched `solve_fixed.cpp.gz`.
3. **Supplementary local physics checks:** Ran unmodified `solve.cpp` in 2D-equivalent (`nz=1`) mode to `t=100` (`pert=0.12, 0.024, 0.0`) and `t=300` (`Omega_ci t = 36`), demonstrating spontaneous tearing at `pert=0`, `m=2` harmonic growth to `0.062 B0` missed by `flux_range` at `pert=0.12`, and linear growth of `dEtot` drift to `70%`–`>200%` of `|dEb|` by `t=300`.
4. **Archive build & verification:** Losslessly compressed all 6 source files with `gzip -9 -n` into `data/` (`9,957,187` bytes gz / `30,647,738` bytes raw), generated `data/manifest.json` and `summary.json`, and ran pure-stdlib `verify.sh` twice consecutively.
   - Both runs exited `0` with byte-identical stdout (`check_output.txt` SHA-256: `3df1f3161d7dcdce498b24795f85b42584300596859d62f0950dc2997a50f8b9`).
   - All **12/12 fail-closed tamper tests** were rejected.
5. **Literature verification:** Cross-checked posed and benchmark references via web search (Liu et al. 2025; Daughton et al. 2011, 2014; Liu et al. 2013, 2017; Birn et al. 2001; Liu, Fujimoto & Cao 2024; Huang & Bhattacharjee 2024; Stanish & MacTaggart 2025).
