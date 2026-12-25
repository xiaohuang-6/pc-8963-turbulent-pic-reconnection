# PC-008963: Audited 3D Relativistic Spectral-Maxwell PIC Baseline and Diagnostic Analysis

Partial, machine-verified baseline-control and solver-audit contribution to Physics Commons problem **`PC-008963`** (*Global flux transfer rate in a self-generated turbulent collisionless reconnection layer*).

## Summary of Verified Results (revision-1)

1. **Code audit, unit tests, and reproducible wrapper (`data/solve.cpp.gz`, `diagnostics/`):**
   - No algorithmic or sign bug found in unmodified `solve.cpp`. Self-contained unit tests (`diagnostics/unit_tests.cpp` -> `data/unit_tests.json.gz`) verify exact 2nd-order relativistic Boris cyclotron motion (convergence ratio `3.9993`, `|dgamma|/gamma <= 7.02e-16`), exact `E x B` drift (`0.049997` vs `0.05`), exact vacuum spectral Maxwell wave dispersion (`1.57e-15` phase error), `dt/2` flux convergence ratio `3.7935`, initial Harris charge neutrality (`max|rho| = 3.66e-15`), and filtered continuity residual (`0.7437` relative on `small`).
   - Because `solve.cpp`'s `main()` CLI cannot select `nz=1`, `pert=0`, `guide=0`, `t_end=300`, or `dt_out=0.12`, the wrapper `diagnostics/run_control.cpp` exposes those parameters directly on unmodified `Sim::initialize()` / `Sim::step()`. `diagnostics/run_all.sh` regenerates `data/unit_tests.json.gz`, `data/controls_2d.json.gz`, and `data/fine_history.json.gz` from `data/solve.cpp.gz`.
2. **Complete 512-run 3D PIC archive (`data/results_0.json.gz`–`data/results_3.json.gz`):**
   - 4 shards, **512/512 complete**, `failed = 0`, 33 snapshots each (16,896 snapshots), 8 controls (`Lz in {1, 2, 3, 4} d_i`, `pert in {0.024, 0.12}`) x 2 particle counts (`ppc in {16, 32}`) x 32 realizations on `96 x 48 x {8,16,24,32}` (`dx = 0.125 = 0.625 d_e`, `dt = 0.04`, `m_i/m_e = 25`, `B0 = 0.12`, guide `0.5`, `beta = 0.1`, `t_end = 100 = 12 Omega_ci^-1`).
   - Machine-verified invariants: `max_gauss = 6.5949e-19`, `max_divB = 4.0667e-18`, `max_Etot_resid = 6.2800e-11`, `max_random_resid = 1.0000e-11`, `max_dP = 2.9772e-06`, and spectrum density sums in `[1.982093, 1.982388]` vs analytic `1.982227`.
3. **Key quantitative findings (pre-turbulent early-horizon regime):**
   - **Fitted & time-averaged projected rates (replacing aliased single-interval peaks):** Single-interval peaks from the earlier revision (`0.0095–0.0112` and `0.0332–0.0344`) are replaced because the archive's `dt_out = 3.125` spacing aliases a `~0.69` oscillation (`3.125/0.690 ~ 4.53` cycles per interval at `pert=0.12`), resolved directly in `data/fine_history.json.gz` (`dt_out = 0.12`, matching archive overlap snapshots to `<= 4e-11` in `flux_range`). Linear fits over `t = [12.52, 100.0]` normalized by `Bx_asym^2 = 0.8089 B0^2` at `ppc=32` give **`0.00262–0.00290`** (pooled `0.00271 +/- 0.00005` OLS SE, `+/- 0.00003` realization SE; `R^2 = 0.9894`) at `pert=0.024` and **`0.00592–0.00603`** (pooled `0.00596 +/- 0.00020` OLS SE, `+/- 0.00003` realization SE; `R^2 = 0.9715`) at `pert=0.120` — roughly **`16x–38x` below** the canonical `~0.1` steady-state collisionless rate (Birn et al. 2001; Liu et al. 2017). Time-averaged rates over `[0, 100]` are `0.00202 +/- 0.00002` and `0.00392 +/- 0.00002 Bx_asym^2` (`~25x–52x` below `~0.1`).
   - **Spanwise (`Lz`) comparison & withdrawal of shot-noise explanation:** For `pert=0.12`, `Fend(Lz=4) - Fend(Lz=1) = -0.000027 +/- 0.000085` (`t = -0.321` at `ppc=32`) and `-0.000075 +/- 0.000116` (`t = -0.642` at `ppc=16`). For `pert=0.024`, the prior `max - min` shot-noise bias explanation for the `ppc=32` offset (`-0.000345 +/- 0.000078`, `t = -4.419`) is **withdrawn** because at `ppc=16` (where shot noise is larger) the difference vanishes (`-0.000021 +/- 0.000092`, `t = -0.228`); because the archive omits `By` `m=1` Fourier modes, the origin of the isolated `Lz=1, ppc=32` offset remains unresolved.
   - **`ppc` convergence and noise-scaling diagnostics:** Secular `dEtot/Etot(0)` halves cleanly from `ppc=16` to `ppc=32` (`0.1725% -> 0.0860%`, ratio `2.0057` at `pert=0.024`; `0.1742% -> 0.0877%`, ratio `1.9859` at `pert=0.12`), amounting to `17.4–18.0%` of `|dEb|` at `pert=0.024` and `3.6–3.7%` at `pert=0.12` (`ppc=32`). Electron `jet_max` scales as `1/sqrt(ppc)` (ratios `1.4202` and `1.3527` vs `sqrt(2) = 1.4142`) and the step-1 `bulk_e` jump scales as `1/ppc` (ratios `1.9615` and `1.8648`).
   - **2D (`nz=1`) controls & diagnostic cautions:** All six `nz=1` controls (`t=100` for `pert=0.12, 0.024, 0.0`; `t=300` for `pert=0.12, 0.024`, and `pert=0.024, guide=0`; noting `e(0) = 1.15`) are archived in `data/controls_2d.json.gz`. They confirm spontaneous tearing at `pert=0`, `m=2` harmonic growth to `0.0626 B0` at `t=84` missed by `flux_range`, and linear growth of `dEtot` drift to `69.7%`–`217.7%` of `|dEb|` by `t=300`.
4. **Explicit scope limits:** No self-generated 3D turbulent layer and no 3D field-line connectivity or electron-mixing topology diagnostic (Daughton et al. 2014) are present. The full `PC-008963` question remains open.

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Verified byte-identical across two consecutive runs with **16/16 fail-closed tamper tests** rejected. To regenerate the unit tests, 2D controls, and finely sampled 3D histories from `data/solve.cpp.gz` (requires `g++` with OpenMP and FFTW3):

```sh
FFTW_INC=/path/to/fftw/include FFTW_LIB=/path/to/fftw/lib sh diagnostics/run_all.sh
```

## Repository Contents

- `proof.md` — governing equations, solver audit & unit checks, finely sampled oscillation/aliasing analysis, complete 16-stratum table with fitted & time-averaged rates, Welch tests (`ppc=16` & `ppc=32`), diagnostic cautions, 2D harmonic/long-horizon controls, scope limits, and verified literature references
- `diagnostics/` — self-contained `unit_tests.cpp`, `run_control.cpp`, and `run_all.sh`
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier and 16/16 fail-closed tamper suite
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `summary.json` — machine-readable summary cross-checked by `verify.py`
- `log.md` — concise audit and revision-1 verification log
- `manifest.json` — SHA-256 and byte sizes of all tracked files
- `data/` — losslessly compressed (`gzip -9 -n`) `problem.json.gz`, `results_0.json.gz`–`results_3.json.gz`, `solve.cpp.gz`, `unit_tests.json.gz`, `controls_2d.json.gz`, `fine_history.json.gz`, and `data/manifest.json` (`10,217,443` bytes compressed / `32,300,268` bytes raw)
