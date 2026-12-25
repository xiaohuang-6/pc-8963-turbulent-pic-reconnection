# Audited 3D Spectral-Maxwell PIC Baseline and Diagnostic Analysis for `PC-008963`

This document records a complete, machine-verified audit of a 512-run three-dimensional relativistic particle-in-cell (PIC) parameter sweep (`data/results_0.json.gz`–`data/results_3.json.gz`) and its unmodified C++ solver (`data/solve.cpp.gz`) for Physics Commons problem **`PC-008963`** (*Global flux transfer rate in a self-generated turbulent collisionless reconnection layer*), together with self-contained diagnostic code (`diagnostics/`) and raw outputs for solver unit tests (`data/unit_tests.json.gz`), 2D `nz=1` controls (`data/controls_2d.json.gz`), and finely sampled `dt_out = 0.12` 3D histories (`data/fine_history.json.gz`).

**Scope status:** Partial baseline-control and solver-diagnostic contribution. No coding bug was found in `solve.cpp`; however, the archive does **not** reach a self-generated 3D turbulent reconnection state and does **not** compute 3D magnetic-field-line connectivity or electron-mixing topology. The central question of `PC-008963` remains explicitly open.

---

## 1. Governing Model and Normalization

The solver (`data/solve.cpp.gz`) evolves collisionless ions ($s = 0$, $q_i = +1$, $m_i = 1$) and electrons ($s = 1$, $q_e = -1$, $m_e = m_i / 25 = 0.04$) in a triply periodic box in units with $c = \varepsilon_0 = \mu_0 = m_i = q_i = n_{\mathrm{up}} = 1$. Hence the ion inertial length is $d_i = c/\omega_{pi} = 1$, the electron inertial length is $d_e = d_i / \sqrt{m_i/m_e} = 0.2$, the ion Alfvén speed is $v_{Ai} = B_0 = 0.12$, and the ion cyclotron frequency is $\Omega_{ci} = B_0 = 0.12$ ($\Omega_{ce} = 3.0$, $\omega_{pe} = 5.0$).

### Fixed simulation parameters across all 512 runs

| Parameter | Value | Physical / numerical meaning |
|---|---:|---|
| $(n_x, n_y)$ | $(96, 48)$ | Transverse grid |
| $n_z$ | $\{8, 16, 24, 32\}$ | Spanwise grid ($a = c \bmod 4 \in \{0,1,2,3\}$) |
| $\Delta x$ | $0.125$ | $\Delta x / d_e = 0.625$, $\Delta x / \lambda_{De,\mathrm{up}} = 6.59$ |
| $\Delta t$ | $0.04$ | $c\Delta t/\Delta x = 0.32$, $\omega_{pe}\Delta t = 0.20$, $\Omega_{ce}\Delta t = 0.12$ |
| $L_x \times L_y \times L_z$ | $12 \times 6 \times \{1,2,3,4\}\,d_i$ | Box dimensions ($k_x = 2\pi/12$, $k_y = 2\pi/6$) |
| $B_0$, guide $B_g/B_0$ | $0.12$, $0.5$ | Asymptotic $B_{x,\mathrm{asym}} = B_0\tanh(1/(k_y\delta)) = 0.107929$ ($0.899\,B_0$) |
| $\delta$, $n_s$, $\beta$, $T_i/T_e$ | $0.65\,d_i$, $2.0$, $0.1$, $1.0$ | $k_x\delta = 0.3403$, $k_y\delta = 0.6807$, peak density $1+n_s=3$ |
| `pert` | $\{0.024, 0.12\}$ | Seed tearing amplitude ($b = \lfloor c/4\rfloor \in \{0,1\}$) |
| `ppc` | $\{16, 32\}$ | Particles per species per cell (32 realizations per stratum) |
| $t_{\mathrm{end}}$ | $100.0$ | $\Omega_{ci} t_{\mathrm{end}} = 12.0$ ($2500$ steps, $33$ output snapshots, $\Delta t_{\mathrm{out}} \approx 3.125$) |

Here $\lambda_{De,\mathrm{up}} = v_{th,e,\mathrm{up}}/\omega_{pe} = 0.01897$ with $T_{e,\mathrm{up}} = T_{i,\mathrm{up}} = \beta B_0^2 / 4 = 3.6 \times 10^{-4}$ and $v_{th,e,\mathrm{up}} = 0.0949$. High-$k$ finite-grid aliasing is damped by the reciprocal Gaussian filter $f(\mathbf{k}) = \exp(-\frac{1}{2}\Delta x^2 |\mathbf{k}|^2)$ (with Nyquist planes zeroed) applied symmetrically during source deposition and field gathering.

### Double current sheet initialization and topology

With $x = k_x i \Delta x$, $y = k_y j \Delta x$, $z = 2\pi k / n_z$, and $e(z) = 1 + 0.15\cos z$:

$$
B_x = B_0\left[\tanh\!\left(\frac{\cos y}{k_y \delta}\right) + \mathrm{pert}\,\frac{k_y}{k_x}\cos x \cos y\,e(z)\right], \quad
B_y = B_0\,\mathrm{pert}\,\sin x \sin y\,e(z), \quad
B_z = 0.5\,B_0.
$$

- **Exact solenoidality of perturbation:** $\partial_x B_{x,\mathrm{pert}} + \partial_y B_{y,\mathrm{pert}} = B_0\,\mathrm{pert}\,k_y e(z)(-\sin x\cos y + \sin x\cos y) = 0$, and $\partial_z B_z = 0$. Note that $(\nabla\times \mathbf{B}_{\mathrm{pert}})_{x,y} \neq 0$ because of the $z$-modulation $e(z)$, and the $B_{x,\mathrm{pert}}$ amplitude at $y = 0$ is $\mathrm{pert}\,(k_y/k_x)\,B_0 = 0.048\,B_0$ (`pert=0.024`) or $0.24\,B_0$ (`pert=0.12`) with no balancing pressure perturbation.
- **Pressure balance and Ampère current:** Setting $a(Y) = \mathrm{sech}^2(\cos Y / (k_y\delta))$ and $n(Y) = 1 + n_s a(Y)$, the unperturbed equilibrium satisfies $n(T_i + T_e) + \frac{1}{2}(B_{x0}^2 + B_z^2) = \text{const}$ and $J_z = \sum_s q_s n v_{z,s} = (B_0/\delta)\sin(Y)\,a(Y) = -\partial_y B_{x0}$. Ions and electrons are loaded in exact spatial pairs with opposite thermal velocity draws before Lorentz boosting along $z$, giving $\rho(t=0) = 0$ to machine precision.
- **Analytical mean density and available flux:** $\langle n \rangle = 1.982227$. The available reconnected flux per unit $z$ in the upper half-sheet ($0 \le y \le L_y/4$) is $\psi_{\mathrm{avail}} = \int_0^{L_y/4} B_{x0}(y)\,dy = 0.119880$ (midpoint quadrature; $0.126264$ left-endpoint).
- **Magnetic island topology at $y = L_y/4$:** Since $B_y = -\partial_x A_z$, the sheet-averaged vector potential $\langle A_z(x) \rangle_z = -\int_0^x \langle B_y(x', L_y/4, z) \rangle_z\,dx'$ has an O-point at $x = 0$ and an X-point at $x = \pi$. The reported diagnostic `flux_range` equals $\max_x \langle A_z \rangle_z - \min_x \langle A_z \rangle_z$. Its filtered initial value is
  $$
  F_0 = \frac{2 B_0\,\mathrm{pert}}{k_x}\exp\!\left[-\tfrac{1}{2}\Delta x^2(k_x^2 + k_y^2)\right]\langle e(z)\rangle_z,
  $$
  giving $F_0 = 0.010880$ ($9.1\%$ of $\psi_{\mathrm{avail}}$) at `pert=0.024` and $F_0 = 0.054399$ ($45.4\%$ of $\psi_{\mathrm{avail}}$) at `pert=0.12` in 3D ($n_z \ge 8$, where $\langle e(z)\rangle_z = 1$). In 2D controls with $n_z = 1$, $z = 0$ so $e(0) = 1.15$, scaling $F_0$ by $1.15$ (Section 5.4).

### Time integration

Each step performs: (1) relativistic Boris velocity push using gathered $(\mathbf{E}^n, \mathbf{B}^n)$, (2) half-position drift to $\mathbf{x}^{n+1/2}$ with cloud-in-cell (CIC) current deposition $\mathbf{J}^{n+1/2}$, (3) second half-drift to $\mathbf{x}^{n+1}$ with CIC charge deposition $\rho^{n+1}$, (4) exact spectral Maxwell propagation of the transverse fields $(\mathbf{E}_T, \mathbf{B})$ for piecewise-constant filtered $\mathbf{J}_T^{n+1/2}$ with longitudinal $\mathbf{E}_L^{n+1} = -i\mathbf{k}\rho_k^{n+1}/|\mathbf{k}|^2$ reconstructed from filtered charge (Gauss projection), and (5) filtered inverse FFT back to real space. Parseval energies and Poynting momentum are evaluated on the spectral modes $(\mathbf{E}_k, \mathbf{B}_k)$ prior to the gather filter.

---

## 2. Independent Line-by-Line Code Audit and Unit Verification

No algorithmic or sign bug was found in `solve.cpp`. All unit tests are packaged in `diagnostics/unit_tests.cpp` (compiled directly against unmodified `data/solve.cpp.gz` via `diagnostics/run_all.sh`), with complete inputs and raw JSON outputs stored in `data/unit_tests.json.gz` and machine-checked by `verify.py`:

| Unit / differential test | Measured result (`data/unit_tests.json.gz`) | Verdict |
|---|---|---|
| Relativistic Boris cyclotron ($\gamma = \sqrt{10}$, $m_e = 1/25$, $q = -1$, $N = 40,80,160,320$) | $|\Delta\mathbf{u}|/|\mathbf{u}_0| = 2.0185\times 10^{-4}$ at $N=320$; convergence ratio $3.9889 \to 3.9972 \to 3.9993$; $|\Delta\gamma|/\gamma \le 7.0217\times 10^{-16}$; $u_y(\Delta t = 10^{-4}) = +2.3717\times 10^{-3} > 0$ | Exact 2nd-order relativistic rotation, exact energy invariance in pure $\mathbf{B}$ |
| $\mathbf{E}\times\mathbf{B}$ drift ($E_y=0.05$, $B_z=1$, $\Delta t=0.01$, 2000 steps) | $\langle v_x \rangle = 0.04999722$, $\langle v_y \rangle = 1.7255\times 10^{-6}$ ($|v_x - 0.05| = 2.7772\times 10^{-6}$) | Exact drift velocity and sign |
| Vacuum spectral Maxwell plane wave ($32\times 16\times 4$, $k=k_x$, $A=0.1$, 100 steps) | $|e_{\mathrm{end}}/e_0| = 1$, phase error vs $e^{-ikT} = 1.5709\times 10^{-15}$, `gaussErr` $= 0$, `divB` $= 0$ | Exact dispersion to machine precision |
| $\Delta t$ refinement (`small` $32\times 16\times 4$, `ppc=4`, `pert=0.12`, $t=1.6$, $40/80/160$ steps) | $|F(\Delta t)-F(\Delta t/2)| = 6.5380\times 10^{-5}$, $|F(\Delta t/2)-F(\Delta t/4)| = 1.7235\times 10^{-5}$ (ratio $3.7935$) | Clean 2nd-order convergence |
| Harris equilibrium at $t=0$ (`small` $32\times 16\times 4$, `ppc=4`) | $\max|\rho| = 3.6637\times 10^{-15}$; $\langle J_z(L_y/4)\rangle = 0.182055$ vs $B_0/\delta = 0.184615$ ($1.39\%$ offset) | Exact neutrality; small offset from `ppc=4` noise and relativistic $\langle u_z/\gamma\rangle$ vs $v_d$ |
| Filtered continuity residual (`small` $32\times 16\times 4$, 10 steps, evaluated steps $2\text{--}10$) | $\max|\partial_t \rho_k + i\mathbf{k}\cdot\mathbf{J}_k| / \max|i\mathbf{k}\cdot\mathbf{J}_k| = 0.7437$ | Expected consequence of non-charge-conserving CIC deposition + Gauss projection |

Two minor harmless code items were noted (no output effect): a dead real-space `eb/ee` loop overwritten by Parseval energy in `report()`, and initializing `lo = 1e50` after `i=0` rather than at `flux=0` (irrelevant for a periodic zero-mean $B_y$).

---

## 3. Archive Integrity and Machine-Verified Invariants

All 4 archive shards (`results_0.json.gz`–`results_3.json.gz`) contain **512/512 complete realizations** (`failed = 0`, 33 snapshots each = 16,896 snapshots, 16 strata $\times$ 32 realizations) with zero NaN/Inf values. Together with `problem.json.gz`, `solve.cpp.gz`, `unit_tests.json.gz`, `controls_2d.json.gz`, and `fine_history.json.gz`, all 9 files in `data/` (10,217,443 bytes compressed / 32,300,268 bytes raw) are checksum-verified in `data/manifest.json`. Pure-stdlib verification (`verify.py`) confirms:

- $\max |\nabla\cdot\mathbf{E}_k - \rho_k| = 6.5949\times 10^{-19}$ (bound $\le 10^{-17}$)
- $\max |\mathbf{k}\cdot\mathbf{B}_k| = 4.0667\times 10^{-18}$ (bound $\le 10^{-17}$)
- $\max |E_{\mathrm{tot}} - (E_b + E_e + E_{k,i} + E_{k,e})| = 6.2800\times 10^{-11}$ (JSON print precision)
- $\max |E_{\mathrm{rand}} - (E_k - E_{\mathrm{bulk}})| = 1.0000\times 10^{-11}$ (JSON print precision)
- $\max |\mathbf{P}(t) - \mathbf{P}(0)| = 2.9772\times 10^{-6}$ (bound $\le 5\times 10^{-6}$)
- Spectrum sum across all 33,792 spectra: $[1.982093, 1.982388]$ vs analytic $\langle n \rangle = 1.982227$ ($<0.008\%$ deviation)
- `Elsasser_plus == Elsasser_minus == 0` in all snapshots (non-wave cases).

---

## 4. Complete 16-Stratum Results and Fitted Flux-Transfer Rates

Rates below are normalized by $B_0^2 = v_{Ai} B_0 = 0.01440$ and by $B_{x,\mathrm{asym}}^2 = 0.01165 = 0.8089\,B_0^2$.

### Why single-interval peak slopes are replaced by fitted and time-averaged rates

In an earlier revision, single-interval finite-difference peaks (`R_pk/Bxa2 = 0.0095–0.0112` at `pert=0.024` and `0.0332–0.0344` at `pert=0.12`) were quoted as headline rates. Those peaks are **not** physically representative steady rates because the archive's $\Delta t_{\mathrm{out}} \approx 3.125$ cadence aliases a fast oscillation in `flux_range`:

- For `case=4, ppc=32` (`pert=0.12`), consecutive ensemble-mean interval slopes $R/B_0^2$ around the former `j=6` peak alternate sign on **every** snapshot: `j=3 [9.36,12.52]: -0.02102`, `j=4 [12.52,15.64]: +0.02324`, `j=5 [15.64,18.76]: -0.01117`, **`j=6 [18.76,21.88]: +0.02785`**, `j=7 [21.88,25.00]: -0.01457`, `j=8 [25.00,28.12]: +0.02450`, `j=9 [28.12,31.24]: -0.01290`.
- Finely sampled 3D reruns (`dt_out = 0.12`, every 3 steps) packaged in `data/fine_history.json.gz` (generated by `diagnostics/run_control.cpp` from unmodified `data/solve.cpp.gz`) resolve this oscillation directly and match the archived realizations at every overlapping timestamp to JSON print precision:

| Fine history run (`dt_out = 0.12`) | Snapshots | Archive exact matches ($\max|\Delta F|$, $\max|\Delta E_b|$) | Linear fit $R_{\mathrm{fit}}/B_{x,\mathrm{asym}}^2$ (`t >= 12.48`) | HF DFT period $P$ (`t in [12.48, 36]`) | HF amp ($\Delta F$) | Cycles per $\Delta t_{\mathrm{out}}=3.125$ |
|---|---:|---|---:|---:|---:|---:|
| `case4_ppc16_rep0_t100` | 835 | 14 ($4\times 10^{-11}$, $5\times 10^{-12}$) | $0.00660$ ($R^2 = 0.9632$) | $0.6912$ | $0.00041$ | $4.521$ |
| `case4_ppc32_rep1_t36` | 301 | 4 ($3\times 10^{-11}$, $4\times 10^{-12}$) | $0.00769$ ($R^2 = 0.6886$) | $0.6903$ | $0.00039$ | $4.527$ |
| `case0_ppc16_rep0_t65` | 543 | 5 ($4\times 10^{-11}$, $4\times 10^{-12}$) | $0.00310$ ($R^2 = 0.9293$) | $0.7085$ | $0.00006$ | $4.411$ |

At `pert=0.12`, the ratio $3.125 / 0.690 \approx 4.53$ cycles per output interval produces a nearly exact half-integer alias ($\approx \pi$ phase shift per snapshot), turning an oscillation of amplitude $\approx 4\times 10^{-4}$ into alternating $\pm 0.02\text{--}0.03\,B_0^2$ finite-difference slopes. Over `[18.6, 22.1]` in `case4_ppc32_rep1_t36`, `flux_range` swings from $0.05227$ to $0.05414$ (peak-to-peak $0.00188$), corresponding to an apparent single-interval slope up to $0.052\,B_{x,\mathrm{asym}}^2$ from phase sampling alone. Accordingly, the headline rates below are OLS linear-fit slopes $R_{\mathrm{fit}}$ over $t \in [12.52, 100.0]$ ($j = 4\text{--}32$, $29$ snapshots, post-initial transient) alongside time-averaged $R_{\mathrm{avg}} = (F_{\mathrm{end}} - F_0)/(t_{\mathrm{end}} B^2)$ and post-minimum $R_{\mathrm{post}} = (F_{\mathrm{end}} - F_{\min})/((t_{\mathrm{end}} - t_{\min})B^2)$. For $R_{\mathrm{fit}}$ we report both the OLS residual SE on the ensemble mean (which includes coherent oscillatory residuals, especially at `pert=0.12`) and in parentheses the between-realization SE of individual-seed slopes across the $32$ realizations.

### Complete 16-stratum table

| case | $L_z/d_i$ | `pert` | `ppc` | $F_0$ | $F_{\mathrm{end}} \pm \mathrm{SE}$ | $\Delta F/\psi_{\mathrm{avail}}$ | $R_{\mathrm{fit}}/B_0^2 \pm \mathrm{SE}_{\mathrm{OLS}}$ ($\mathrm{SE}_{\mathrm{real}}$) | $R_{\mathrm{fit}}/B_{x,\mathrm{asym}}^2 \pm \mathrm{SE}_{\mathrm{OLS}}$ | $R^2$ | $R_{\mathrm{avg}}/B_{x,\mathrm{asym}}^2 \pm \mathrm{SE}$ | $R_{\mathrm{post}}/B_{x,\mathrm{asym}}^2 \pm \mathrm{SE}$ | $\Delta E_b$ | $\Delta E_{\mathrm{tot}}/E_0$ | $\Delta E_{\mathrm{tot}}/|\Delta E_b|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0.024 | 16 | 0.01088 | 0.01328 $\pm$ 0.00007 | 0.0200 | 0.00212 $\pm$ 0.00005 (0.00006) | 0.00262 $\pm$ 0.00006 | 0.9867 | 0.00206 $\pm$ 0.00006 | 0.00283 $\pm$ 0.00008 | -0.000067 | +0.177% | 0.325 |
| 0 | 1 | 0.024 | 32 | 0.01088 | 0.01347 $\pm$ 0.00007 | 0.0216 | 0.00234 $\pm$ 0.00005 (0.00006) | 0.00290 $\pm$ 0.00006 | 0.9893 | 0.00223 $\pm$ 0.00006 | 0.00298 $\pm$ 0.00007 | -0.000060 | +0.088% | 0.180 |
| 1 | 2 | 0.024 | 16 | 0.01088 | 0.01335 $\pm$ 0.00007 | 0.0206 | 0.00220 $\pm$ 0.00004 (0.00006) | 0.00273 $\pm$ 0.00005 | 0.9900 | 0.00212 $\pm$ 0.00006 | 0.00290 $\pm$ 0.00008 | -0.000067 | +0.172% | 0.311 |
| 1 | 2 | 0.024 | 32 | 0.01088 | 0.01320 $\pm$ 0.00005 | 0.0194 | 0.00217 $\pm$ 0.00004 (0.00004) | 0.00268 $\pm$ 0.00005 | 0.9895 | 0.00199 $\pm$ 0.00004 | 0.00275 $\pm$ 0.00005 | -0.000060 | +0.085% | 0.174 |
| 2 | 3 | 0.024 | 16 | 0.01088 | 0.01328 $\pm$ 0.00005 | 0.0200 | 0.00221 $\pm$ 0.00005 (0.00004) | 0.00273 $\pm$ 0.00006 | 0.9887 | 0.00206 $\pm$ 0.00004 | 0.00284 $\pm$ 0.00005 | -0.000067 | +0.170% | 0.309 |
| 2 | 3 | 0.024 | 32 | 0.01088 | 0.01315 $\pm$ 0.00004 | 0.0189 | 0.00212 $\pm$ 0.00004 (0.00004) | 0.00262 $\pm$ 0.00005 | 0.9887 | 0.00194 $\pm$ 0.00004 | 0.00270 $\pm$ 0.00005 | -0.000060 | +0.085% | 0.175 |
| 3 | 4 | 0.024 | 16 | 0.01088 | 0.01325 $\pm$ 0.00005 | 0.0198 | 0.00223 $\pm$ 0.00004 (0.00004) | 0.00276 $\pm$ 0.00005 | 0.9906 | 0.00204 $\pm$ 0.00005 | 0.00293 $\pm$ 0.00006 | -0.000067 | +0.170% | 0.310 |
| 3 | 4 | 0.024 | 32 | 0.01088 | 0.01313 $\pm$ 0.00003 | 0.0187 | 0.00212 $\pm$ 0.00004 (0.00002) | 0.00262 $\pm$ 0.00005 | 0.9891 | 0.00193 $\pm$ 0.00003 | 0.00269 $\pm$ 0.00003 | -0.000060 | +0.085% | 0.174 |
| 4 | 1 | 0.120 | 16 | 0.05440 | 0.05906 $\pm$ 0.00009 | 0.0389 | 0.00491 $\pm$ 0.00015 (0.00005) | 0.00607 $\pm$ 0.00019 | 0.9746 | 0.00400 $\pm$ 0.00008 | 0.00681 $\pm$ 0.00009 | -0.000305 | +0.178% | 0.072 |
| 4 | 1 | 0.120 | 32 | 0.05440 | 0.05898 $\pm$ 0.00008 | 0.0382 | 0.00487 $\pm$ 0.00016 (0.00007) | 0.00603 $\pm$ 0.00020 | 0.9720 | 0.00393 $\pm$ 0.00007 | 0.00677 $\pm$ 0.00007 | -0.000298 | +0.090% | 0.037 |
| 5 | 2 | 0.120 | 16 | 0.05440 | 0.05907 $\pm$ 0.00008 | 0.0390 | 0.00490 $\pm$ 0.00015 (0.00007) | 0.00606 $\pm$ 0.00019 | 0.9743 | 0.00401 $\pm$ 0.00007 | 0.00683 $\pm$ 0.00008 | -0.000306 | +0.172% | 0.070 |
| 5 | 2 | 0.120 | 32 | 0.05440 | 0.05892 $\pm$ 0.00005 | 0.0378 | 0.00480 $\pm$ 0.00016 (0.00004) | 0.00594 $\pm$ 0.00020 | 0.9708 | 0.00389 $\pm$ 0.00004 | 0.00668 $\pm$ 0.00005 | -0.000298 | +0.087% | 0.036 |
| 6 | 3 | 0.120 | 16 | 0.05440 | 0.05900 $\pm$ 0.00007 | 0.0384 | 0.00486 $\pm$ 0.00015 (0.00005) | 0.00601 $\pm$ 0.00019 | 0.9737 | 0.00395 $\pm$ 0.00006 | 0.00685 $\pm$ 0.00007 | -0.000306 | +0.173% | 0.070 |
| 6 | 3 | 0.120 | 32 | 0.05440 | 0.05900 $\pm$ 0.00005 | 0.0384 | 0.00482 $\pm$ 0.00016 (0.00004) | 0.00596 $\pm$ 0.00020 | 0.9707 | 0.00395 $\pm$ 0.00005 | 0.00678 $\pm$ 0.00005 | -0.000299 | +0.087% | 0.036 |
| 7 | 4 | 0.120 | 16 | 0.05440 | 0.05899 $\pm$ 0.00007 | 0.0383 | 0.00484 $\pm$ 0.00015 (0.00005) | 0.00598 $\pm$ 0.00019 | 0.9745 | 0.00394 $\pm$ 0.00006 | 0.00679 $\pm$ 0.00007 | -0.000306 | +0.173% | 0.070 |
| 7 | 4 | 0.120 | 32 | 0.05440 | 0.05895 $\pm$ 0.00003 | 0.0380 | 0.00479 $\pm$ 0.00016 (0.00002) | 0.00592 $\pm$ 0.00019 | 0.9720 | 0.00391 $\pm$ 0.00002 | 0.00673 $\pm$ 0.00003 | -0.000299 | +0.087% | 0.036 |

Pooled across all $L_z$ ($n = 128$ realizations per `pert` and `ppc`) for `ppc=32`:
- **`pert=0.024`:** $R_{\mathrm{fit}}/B_0^2 = 0.00219 \pm 0.00004$ ($\mathrm{SE}_{\mathrm{real}} = 0.00002$, $R^2 = 0.9894$), $R_{\mathrm{fit}}/B_{x,\mathrm{asym}}^2 = 0.00271 \pm 0.00005$ ($\mathrm{SE}_{\mathrm{real}} = 0.00003$); $R_{\mathrm{avg}}/B_{x,\mathrm{asym}}^2 = 0.00202 \pm 0.00002$; $R_{\mathrm{post}}/B_{x,\mathrm{asym}}^2 = 0.00278 \pm 0.00003$ ($t_{\min} = 15.64$).
- **`pert=0.120`:** $R_{\mathrm{fit}}/B_0^2 = 0.00482 \pm 0.00016$ ($\mathrm{SE}_{\mathrm{real}} = 0.00002$, $R^2 = 0.9715$), $R_{\mathrm{fit}}/B_{x,\mathrm{asym}}^2 = 0.00596 \pm 0.00020$ ($\mathrm{SE}_{\mathrm{real}} = 0.00003$); $R_{\mathrm{avg}}/B_{x,\mathrm{asym}}^2 = 0.00392 \pm 0.00002$; $R_{\mathrm{post}}/B_{x,\mathrm{asym}}^2 = 0.00674 \pm 0.00003$ ($t_{\min} = 12.52$).

Pooled fitted slopes are insensitive to the post-transient start time (for `ppc=32`, varying $t_0 \in [12.52, 50.0]$ keeps $R_{\mathrm{fit}}/B_{x,\mathrm{asym}}^2 \in [0.00262, 0.00273]$ at `pert=0.024` and $[0.00586, 0.00650]$ at `pert=0.120`) and closely match `ppc=16` ($+0.14\%$ and $+1.18\%$). Initial energies are $E_{b0} = 0.005469$, $E_{\mathrm{tot},0} = 0.012198$ (`pert=0.024`) and $E_{b0} = 0.005595$, $E_{\mathrm{tot},0} = 0.012323$ (`pert=0.12`). Legacy aliased single-interval peaks are retained in `summary.json` solely under `R_pk_aliased_1interval_*` for traceability.

---

## 5. Key Findings and Diagnostic Cautions

### 5.1 Spanwise ($L_z$) comparison and withdrawal of shot-noise bias explanation

Welch two-sample comparisons between $L_z = 4.0\,d_i$ ($n_z=32$) and $L_z = 1.0\,d_i$ ($n_z=8$) at **both** `ppc=16` and `ppc=32`:

| `pert` | `ppc` | $F_{\mathrm{end}}(4) - F_{\mathrm{end}}(1)$ (Welch $t$) | $\bar{F}_{[75,100]}(4) - \bar{F}_{[75,100]}(1)$ ($t$) | $R_{\mathrm{fit}}(4) - R_{\mathrm{fit}}(1)$ [$B_0^2$] ($t$) | $\Delta E_b(4) - \Delta E_b(1)$ ($t$) |
|---:|---:|---:|---:|---:|---:|
| 0.024 | 16 | $-0.000021 \pm 0.000092$ ($-0.228$) | $-0.000048 \pm 0.000077$ ($-0.628$) | $+0.00011 \pm 0.00007$ ($+1.473$) | $-5\times 10^{-7} \pm 2\times 10^{-7}$ ($-1.982$) |
| 0.024 | 32 | $-0.000345 \pm 0.000078$ ($-4.419$) | $-0.000309 \pm 0.000068$ ($-4.535$) | $-0.00022 \pm 0.00007$ ($-3.435$) | $-0.0\times 10^{-7} \pm 2\times 10^{-7}$ ($-0.228$) |
| 0.120 | 16 | $-0.000075 \pm 0.000116$ ($-0.642$) | $-0.000078 \pm 0.000077$ ($-1.012$) | $-0.00007 \pm 0.00007$ ($-1.011$) | $-7\times 10^{-7} \pm 4\times 10^{-7}$ ($-1.826$) |
| 0.120 | 32 | $-0.000027 \pm 0.000085$ ($-0.321$) | $-0.000064 \pm 0.000069$ ($-0.939$) | $-0.00009 \pm 0.00007$ ($-1.295$) | $-10\times 10^{-7} \pm 4\times 10^{-7}$ ($-2.741$) |

**Withdrawal of prior `max - min` shot-noise bias explanation:** An earlier revision suggested that the $-2.56\%$ decline in $F_{\mathrm{end}}$ from $L_z = 1$ to $L_z = 4$ at `pert=0.024, ppc=32` ($-0.000345 \pm 0.000078$, $t = -4.419$) could reflect upward `max - min` shot-noise bias at smaller $n_z$. **We withdraw that explanation.** A shot-noise bias should be *larger* at `ppc=16`, yet at `ppc=16` the $L_z = 4$ minus $L_z = 1$ difference is essentially zero ($-0.000021 \pm 0.000092$, $t = -0.228$) and $R_{\mathrm{fit}}(4) - R_{\mathrm{fit}}(1)$ reverses sign ($+0.00011 \pm 0.00007$). Comparing `ppc=32` minus `ppc=16` at each $L_z$ for `pert=0.024` confirms the asymmetry is localized at $L_z = 1$:
- $L_z = 1$: $0.013472 - 0.013276 = +0.000197 \pm 0.000104$ ($t = +1.892$)
- $L_z = 2$: $0.013203 - 0.013354 = -0.000152 \pm 0.000085$ ($t = -1.793$)
- $L_z = 3$: $0.013145 - 0.013277 = -0.000132 \pm 0.000068$ ($t = -1.949$)
- $L_z = 4$: $0.013128 - 0.013255 = -0.000127 \pm 0.000062$ ($t = -2.054$)

Because the archived snapshots do not store Fourier modes such as the $m=1$ amplitude of $B_y$, and repeating a 32-realization $n_z=32$, `ppc=32` ensemble is far outside local compute budget ($\sim 38$ single-threaded CPU-hours), the cause of the isolated late-time offset at (`pert=0.024`, $L_z=1$, `ppc=32`) remains **unresolved** from this archive. Across all cases there is still no enhancement in reconnection rate or $\Delta E_b$ from increasing $L_z$ from $1$ to $4\,d_i$.

### 5.2 Exact `ppc` convergence and shot-noise diagnostics

Comparing `ppc=16` vs `ppc=32` pooled across all $L_z$ (128 realizations per `ppc` per `pert`):

| Diagnostic | `pert=0.024` (`16` vs `32`, ratio) | `pert=0.12` (`16` vs `32`, ratio) | Scaling signature |
|---|---|---|---|
| Secular $\Delta E_{\mathrm{tot}}/E_0$ | $0.1725\%$ vs $0.0860\%$ (**2.0057**) | $0.1742\%$ vs $0.0877\%$ (**1.9859**) | Exact $1/\mathrm{ppc}$ numerical heating (Gauss-projected CIC) |
| Electron `bulk_e` step-0$\to$1 jump | $5.0\times 10^{-5}$ vs $2.6\times 10^{-5}$ (**1.9615**) | $5.3\times 10^{-5}$ vs $2.8\times 10^{-5}$ (**1.8648**) | $O(1/\mathrm{ppc})$ cell-mean velocity noise energy |
| Electron `jet_max` ($t > 0$) | $0.1109$ vs $0.0781$ (**1.4202**) | $0.1169$ vs $0.0864$ (**1.3527**) | $1/\sqrt{\mathrm{ppc}}$ ($\sqrt{2}=1.414$) thermal shot noise, not a jet |
| Terminal $F_{\mathrm{end}}$ diff | $+0.404\%$ | $+0.115\%$ | Well converged |
| Fitted rate $R_{\mathrm{fit}}$ diff | $+0.14\%$ | $+1.18\%$ | Well converged |
| Magnetic energy drop $|\Delta E_b|$ diff | $+12.32\%$ | $+2.41\%$ | Moderate sensitivity at weak `pert` ($\Delta E_{\mathrm{tot}}/|\Delta E_b| = 0.174$–$0.180$ at `ppc=32`) |

### 5.3 Non-proxy diagnostics that must not be misread

1. **`Ez_sheet_mean` is not the reconnection rate.** It averages $E_z$ over all $x$ and $z$ at $y = L_y/4$, whereas $\partial_t \langle A_z \rangle_z = -\langle E_z \rangle_z$ implies the flux-transfer rate is $\langle E_z(X) - E_z(O)\rangle_z$. In `ppc=32` ensemble means, `Ez_sheet_mean`/$B_0^2$ oscillates between $-0.0315$ and $+0.0561$ (`pert=0.024`) and between $-0.0560$ and $+0.0693$ (`pert=0.12`), peaking at $t = 3.12$ while $dF/dt < 0$.
2. **`JdotE` carries a $1/\mathrm{ppc}$ negative bias on electrons.** In `report()`, particle velocity is at $t^{n+1/2}$ while $\mathbf{E}$ is at $t^{n+1}$ (half-step staggered) and sampled only every $\Delta t_{\mathrm{out}} = 3.125$ ($78$ steps). Integrating `JdotE` by trapezoid for `case=4` yields $+0.000325$ (ions) and $-0.000141$ (electrons) at `ppc=16` vs $+0.000349$ and $+0.000008$ at `ppc=32`, whereas actual kinetic energy gains are $\Delta E_{k,i} = +0.000173$ (ions) / $+0.000144$ (electrons) at `ppc=16` and $+0.000172$ / $+0.000132$ at `ppc=32`. The electron shift matches the half-step Ampère correlation against $-dt\,|\mathbf{J}_{e,\mathrm{noise}}|^2$.
3. **Energy partition and supra-threshold tail (`pert=0.12`, `ppc=32`, pooled).** Of $|\Delta E_b| = 0.000299$ ($5.34\%$ of $E_{b0}$), ions gain $+0.000172$ ($57.7\%$) and electrons gain $+0.000131$ ($44.0\%$), with electric field energy $+0.000006$ and numerical drift $+0.000011$ ($3.6\%$ of $|\Delta E_b|$). Frame-transformed tail energy above $\max(6T, B_0^2/2) = 0.0072$ increases by $\Delta E_{\mathrm{tail},i} = +0.000023$ and $\Delta E_{\mathrm{tail},e} = +0.000034$ (from initial values $0.000091$ and $0.000055$), corroborated by the spectrum bins $k \ge 39$ ($E \ge 7.5\times 10^{-3}$): ions $0.01951 \to 0.02516$ ($+29.0\%$) and electrons $0.00542 \to 0.00907$ ($+67.2\%$).

### 5.4 Supplementary 2D (`nz=1`) harmonic and long-horizon controls

Because the archive solver binary (`solve.cpp` `main()`) only accepts `(pc, task, deadline, out[, small])` and cannot select `nz=1`, `pert=0`, `guide=0`, `t_end=300`, or `dt_out=0.12`, all supplementary runs are executed through the self-contained wrapper `diagnostics/run_control.cpp` (invoking unmodified `data/solve.cpp.gz` `Sim::initialize()` and `Sim::step()`) with full inputs and raw time series saved in `data/controls_2d.json.gz`. Note that with `nz=1`, $z = 0$ so $e(0) = 1 + 0.15\cos 0 = 1.15$, scaling initial `flux_range` by $1.15\times$ relative to the $z$-averaged 3D archive.

| Control run (`96 x 48 x 1`, `ppc=16`) | `pert` | `guide` | $t_{\mathrm{end}}$ (snaps) | $F_0$ | $F_{\mathrm{end}}$ ($F_{2,\mathrm{end}}$) | $B_y/B_0$ $(m=1,2,3)$ at $t_{\mathrm{end}}$ | $\max_t B_{y,m=2}/B_0$ ($t$) | $\Delta E_b$ | $\Delta E_{\mathrm{tot}}$ ($\Delta E_{\mathrm{tot}}/|\Delta E_b|$) |
|---|---:|---:|---:|---:|---:|---|---:|---:|---:|
| `p012_2d_t100` | 0.120 | 0.5 | 100 (51) | 0.06256 | 0.06837 (0.06963) | (0.1439, 0.0558, 0.0182) | 0.0626 (84.0) | $-0.000363$ | $+0.000086$ (0.238) |
| `p0024_2d_t100` | 0.024 | 0.5 | 100 (51) | 0.01251 | 0.01965 (0.01816) | (0.0339, 0.0139, 0.0134) | 0.0139 (100.0) | $-0.000063$ | $+0.000079$ (1.242) |
| `p0_2d_t100` | 0.000 | 0.5 | 100 (51) | 0.00000 | 0.00442 (0.00371) | (0.0021, 0.0066, 0.0131) | 0.0074 (94.0) | $-0.000033$ | $+0.000082$ (2.448) |
| `p012_2d_t300` | 0.120 | 0.5 | 300 (25) | 0.06256 | 0.07611 (0.07577) | (0.1512, 0.0305, 0.0367) | 0.0618 (75.1) | $-0.000365$ | $+0.000254$ (0.697) |
| `p0024_2d_t300` | 0.024 | 0.5 | 300 (25) | 0.01251 | 0.02740 (0.02221) | (0.0502, 0.0288, 0.0227) | 0.0288 (300.0) | $-0.000109$ | $+0.000237$ (2.177) |
| `p0024_2d_g0_t300` | 0.024 | 0.0 | 300 (25) | 0.01251 | 0.02348 (0.03651) | (0.0461, 0.0234, 0.0112) | 0.0234 (300.0) | $-0.000198$ | $+0.000274$ (1.382) |

Key observations from these verified controls (all satisfy $\max|\nabla\cdot\mathbf{E}-\rho| \le 1.74\times 10^{-18}$, $\max|\mathbf{k}\cdot\mathbf{B}| \le 3.91\times 10^{-18}$):
- **Hidden $m=2$ harmonic growth (`p012_2d_t100`):** Fourier amplitudes of $B_y(x, L_y/4)/B_0$ for $(m=1,2,3)$ evolve from $(0.1365, 0, 0)$ to $(0.1439, 0.0558, 0.0182)$, with $m=2$ peaking at $0.0626$ at $t=84.0$, while real-space $B_x^2$ energy drops $11.5\%$ relative ($0.6618 \to 0.5860$ of spectral $E_{b0}$) and guide $B_z^2$ rises ($0.3194 \to 0.3271$ of spectral $E_{b0}$). Because $\max(A\cos x + B\cos 2x) - \min(A\cos x + B\cos 2x) = 2A$ for $|B| \le A/4$, `flux_range` is blind to moderate $m=2$ growth.
- **Unperturbed control (`p0_2d_t100`):** $F_1$ grows spontaneously from $0$ to $0.00442$ with $B_y$ harmonics $(0.0021, 0.0066, 0.0131)$, confirming genuine collisionless tearing activity in the solver.
- **Extended horizon ($t = 300$, $\Omega_{ci} t = 36$):** At `pert=0.12`, $F_1$ plateaus around $0.071\text{--}0.076$ while numerical drift grows linearly to $\Delta E_{\mathrm{tot}} = +0.000254$ ($69.7\%$ of $|\Delta E_b| = 0.000365$). At `pert=0.024`, $F_1$ reaches $0.02740$ with $\Delta E_{\mathrm{tot}} = +0.000237$ ($217.7\%$ of $|\Delta E_b| = 0.000109$); removing the guide field (`p0024_2d_g0_t300`) increases $|\Delta E_b|$ to $0.000198$ and sheet-2 flux $F_2$ to $0.03651$, with $\Delta E_{\mathrm{tot}}/|\Delta E_b| = 1.382$.

---

## 6. Comparison with Verified Literature and Explicit Scope Limits

1. **Normalized reconnection rates vs. canonical collisionless fast reconnection:**
   - The Geospace Environmental Modeling (GEM) challenge (Birn et al. 2001) uses a substantially larger Harris sheet ($L_x \times L_y = 25.6 \times 12.8\,d_i$, $\lambda = 0.5\,d_i$, $n_\infty/n_0 = 0.2$, $T_e/T_i = 0.2$, $m_i/m_e = 25$) and establishes a fast collisionless normalized rate of order $\sim 0.1$, explained theoretically as a maximum steady-state local rate of order $0.1$ (bounded below $\sim 0.2$) set by upstream/downstream MHD-scale geometry (Liu et al. 2017).
   - Here `PC-008963` uses a box less than half GEM's size in both $x$ and $y$ ($12 \times 6 \times \{1\text{–}4\}\,d_i$), higher background density ($n_{\mathrm{up}}/n_{\mathrm{sheet}} = 1/3$), finite guide field $0.5\,B_0$, thicker sheet $\delta = 0.65\,d_i$, and horizon $\Omega_{ci} t = 12$. Its linear-fit projected rates over $t \in [12.52, 100.0]$ at `ppc=32` ($R_{\mathrm{fit}}/B_{x,\mathrm{asym}}^2 = 0.00262\text{--}0.00290$, pooled $0.00271 \pm 0.00005$ at `pert=0.024`; $0.00592\text{--}0.00603$, pooled $0.00596 \pm 0.00020$ at `pert=0.120`) are **`~16x–38x` below** the canonical $\sim 0.1$ fast reconnection rate (and full-horizon time-averaged rates $R_{\mathrm{avg}}/B_{x,\mathrm{asym}}^2 = 0.00193\text{--}0.00223$ and $0.00389\text{--}0.00395$ are **`~25x–52x` below** $\sim 0.1$; post-minimum rates $0.00269\text{--}0.00298$ and $0.00668\text{--}0.00678$ are **`~15x–37x` below** $\sim 0.1$), and roughly two orders of magnitude below the local turbulent 3D rate ($\sim 0.4$) noted in the problem statement (Liu, Fujimoto & Cao 2024).
2. **Missing 3D turbulence and connectivity diagnostics:**
   - Large-scale 3D kinetic simulations show secondary flux-rope instabilities in electron layers generating turbulent reconnection (Daughton et al. 2011) and bifurcated 3D electron diffusion regions (Liu et al. 2013), while computing global flux transfer in chaotic 3D layers requires topology diagnostics such as electron mixing (Daughton, Nakamura & Karimabadi 2014).
   - Similarly, 3D Hall MHD demonstrates that self-generated turbulent reconnection emerges at large scale separation (Huang & Bhattacharjee 2024), while 2D mean-field MHD closures investigate universal fast Petschek branches (Stanish & MacTaggart 2025); the comprehensive review by Liu et al. (2025) synthesizes generalized Ohm's law, reconnection rate, and energy conversion.
   - None of these 3D turbulent or topological regimes are reached in the present archive: it provides a verified **pre-turbulent, early-horizon baseline and numerical-diagnostic benchmark**, leaving the full `PC-008963` problem open.

---

## 7. Verified References

1. Yi-Hsin Liu et al., *Ohm's Law, the Reconnection Rate, and Energy Conversion in Collisionless Magnetic Reconnection*, Space Science Reviews **221**, 16 (2025), https://doi.org/10.1007/s11214-025-01142-0 (arXiv:2406.00875).
2. W. Daughton, T. K. M. Nakamura, and H. Karimabadi, *Computing the reconnection rate in turbulent kinetic layers by using electron mixing to identify topology*, Physics of Plasmas **21**, 052303 (2014), https://doi.org/10.1063/1.4875730.
3. W. Daughton, V. Roytershteyn, H. Karimabadi, L. Yin, B. J. Albright, B. Bergen, and K. J. Bowers, *Role of electron physics in the development of turbulent magnetic reconnection in collisionless plasmas*, Nature Physics **7**, 539–542 (2011), https://doi.org/10.1038/nphys1965.
4. Yi-Hsin Liu et al., *Why does steady-state magnetic reconnection have a maximum local rate of order 0.1?*, Physical Review Letters **118**, 085101 (2017), https://doi.org/10.1103/PhysRevLett.118.085101.
5. Yi-Hsin Liu, W. Daughton, H. Karimabadi, H. Li, and V. Roytershteyn, *Bifurcated Structure of the Electron Diffusion Region in Three-Dimensional Magnetic Reconnection*, Physical Review Letters **110**, 265004 (2013), https://doi.org/10.1103/PhysRevLett.110.265004.
6. J. Birn et al., *Geospace Environmental Modeling (GEM) magnetic reconnection challenge*, Journal of Geophysical Research: Space Physics **106**(A3), 3715–3719 (2001), https://doi.org/10.1029/1999JA900449.
7. Yi-Nan Liu, Keizo Fujimoto, and Jin-Bin Cao, *Intense Magnetic Reconnection Process Embedded in Three-Dimensional Turbulent Current Sheet*, Geophysical Research Letters **51**(1), e2023GL106466 (2024), https://doi.org/10.1029/2023GL106466.
8. Yi-Min Huang and Amitava Bhattacharjee, *Three-dimensional plasmoid-mediated reconnection and turbulence in Hall magnetohydrodynamics*, arXiv:2404.19285 (2024), https://arxiv.org/abs/2404.19285.
9. S. Stanish and D. MacTaggart, *On turbulent magnetic reconnection: fast and slow mean steady states*, Journal of Plasma Physics (2025), https://doi.org/10.1017/S0022377825000261.
