# PC-008963: Audited 3D Relativistic Spectral-Maxwell PIC Baseline and Diagnostic Analysis

Partial, machine-verified baseline-control and solver-audit contribution to Physics Commons problem **`PC-008963`** (*Global flux transfer rate in a self-generated turbulent collisionless reconnection layer*).

## Summary of Verified Results

1. **Code audit and unit verification (`data/solve.cpp.gz`):**
   - No algorithmic or sign bug found. Compiled unit checks verify exact 2nd-order relativistic Boris cyclotron motion (convergence ratio `3.9993`, `|dgamma|/gamma <= 7.02e-16`), exact `E x B` drift (`0.049997` vs `0.05`), exact vacuum spectral Maxwell wave dispersion (`1.57e-15` phase error), `dt/2` flux convergence ratio `3.7935`, and initial Harris charge neutrality (`max|rho| = 3.66e-15`).
2. **Complete 512-run 3D PIC archive (`data/results_0.json.gz`–`data/results_3.json.gz`):**
   - 4 shards, **512/512 complete**, `failed = 0`, 33 snapshots each (16,896 snapshots), 8 controls (`Lz in {1, 2, 3, 4} d_i`, `pert in {0.024, 0.12}`) x 2 particle counts (`ppc in {16, 32}`) x 32 realizations on `96 x 48 x {8,16,24,32}` (`dx = 0.125 = 0.625 d_e`, `dt = 0.04`, `m_i/m_e = 25`, `B0 = 0.12`, guide `0.5`, `beta = 0.1`, `t_end = 100 = 12 Omega_ci^-1`).
   - Machine-verified invariants: `max_gauss = 6.5949e-19`, `max_divB = 4.0667e-18`, `max_Etot_resid = 6.2800e-11`, `max_random_resid = 1.0000e-11`, `max_dP = 2.9772e-06`, and spectrum density sums in `[1.982093, 1.982388]` vs analytic `1.982227`.
3. **Key quantitative findings (pre-turbulent early-horizon regime):**
   - **Spanwise (`Lz`) invariance at `ppc=32`:** For `pert=0.12`, `Fend(Lz=4) - Fend(Lz=1) = -0.000027 +/- 0.000085` (`-0.046%`, Welch `t = -0.321`). For `pert=0.024`, `Fend` declines `-2.56%` from `Lz=1` to `Lz=4` (`t = -4.419`) but flattens for `Lz >= 2` (`0.01320, 0.01315, 0.01313`) while `dEb` is invariant (`-0.000060` across all `Lz`, `t = -0.228`), consistent with `max - min` shot-noise bias at smaller `nz`.
   - **Sub-fast projected rates:** Ensemble-mean peak `dF/dt` normalized by `Bx_asym^2 = 0.8089 B0^2` is `0.0095–0.0112` (`pert=0.024`) and `0.0332–0.0344` (`pert=0.12`), well below the canonical `~0.1` steady-state collisionless rate (Birn et al. 2001; Liu et al. 2017). Time-averaged rates over `t = [0, 100]` are `0.0016–0.0033 B0^2`.
   - **`ppc` convergence and noise-scaling diagnostics:** Secular `dEtot/Etot(0)` halves cleanly from `ppc=16` to `ppc=32` (`0.1725% -> 0.0860%`, ratio `2.0057` at `pert=0.024`; `0.1742% -> 0.0877%`, ratio `1.9859` at `pert=0.12`), amounting to `17.4–18.0%` of `|dEb|` at `pert=0.024` and `3.6–3.7%` at `pert=0.12` (`ppc=32`). Electron `jet_max` scales as `1/sqrt(ppc)` (ratios `1.4202` and `1.3527` vs `sqrt(2) = 1.4142`) and the step-1 `bulk_e` jump scales as `1/ppc` (ratios `1.9615` and `1.8648`), diagnosing thermal shot noise rather than jets.
   - **Diagnostic cautions:** `Ez_sheet_mean` is a global mean (not `Ez(X)-Ez(O)`), `JdotE` is half-step staggered with `1/ppc` negative electron bias, and `flux_range` misses `m=2` harmonic magnetic energy release (`By,m2/B0` grows to `0.062` in a 2D `pert=0.12` control run while `m=1` stays `0.137 -> 0.144`).
4. **Explicit scope limits:** No self-generated 3D turbulent layer and no 3D field-line connectivity or electron-mixing topology diagnostic (Daughton et al. 2014) are present. The full `PC-008963` question remains open.

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `3df1f3161d7dcdce498b24795f85b42584300596859d62f0950dc2997a50f8b9`

## Repository Contents

- `proof.md` — governing equations, line-by-line solver audit & unit checks, complete 16-stratum table, Welch tests, diagnostic cautions, 2D harmonic/long-horizon controls, scope limits, and verified literature references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier and 12/12 fail-closed tamper suite
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `summary.json` — machine-readable summary cross-checked by `verify.py`
- `log.md` — concise audit and verification log
- `manifest.json` — SHA-256 and byte sizes of all tracked files
- `data/` — losslessly compressed (`gzip -9 -n`) `problem.json.gz`, `results_0.json.gz`–`results_3.json.gz`, `solve.cpp.gz`, and `data/manifest.json` (`9,957,187` bytes compressed / `30,647,738` bytes raw)
