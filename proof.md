# Audited 3D Spectral-Maxwell PIC Baseline and Diagnostic Analysis for `PC-008963`

This document records a complete, machine-verified audit of a 512-run three-dimensional relativistic particle-in-cell (PIC) parameter sweep (`data/results_0.json.gz`–`data/results_3.json.gz`) and its C++ solver (`data/solve.cpp.gz`) for Physics Commons problem **`PC-008963`** (*Global flux transfer rate in a self-generated turbulent collisionless reconnection layer*).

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
| $t_{\mathrm{end}}$ | $100.0$ | $\Omega_{ci} t_{\mathrm{end}} = 12.0$ ($2500$ steps, $33$ output snapshots) |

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
  F_0 = \frac{2 B_0\,\mathrm{pert}}{k_x}\exp\!\left[-\tfrac{1}{2}\Delta x^2(k_x^2 + k_y^2)\right],
  $$
  giving $F_0 = 0.010880$ ($9.1\%$ of $\psi_{\mathrm{avail}}$) at `pert=0.024` and $F_0 = 0.054399$ ($45.4\%$ of $\psi_{\mathrm{avail}}$) at `pert=0.12`.

### Time integration

Each step performs: (1) relativistic Boris velocity push using gathered $(\mathbf{E}^n, \mathbf{B}^n)$, (2) half-position drift to $\mathbf{x}^{n+1/2}$ with cloud-in-cell (CIC) current deposition $\mathbf{J}^{n+1/2}$, (3) second half-drift to $\mathbf{x}^{n+1}$ with CIC charge deposition $\rho^{n+1}$, (4) exact spectral Maxwell propagation of the transverse fields $(\mathbf{E}_T, \mathbf{B})$ for piecewise-constant filtered $\mathbf{J}_T^{n+1/2}$ with longitudinal $\mathbf{E}_L^{n+1} = -i\mathbf{k}\rho_k^{n+1}/|\mathbf{k}|^2$ reconstructed from filtered charge (Gauss projection), and (5) filtered inverse FFT back to real space. Parseval energies and Poynting momentum are evaluated on the spectral modes $(\mathbf{E}_k, \mathbf{B}_k)$ prior to the gather filter.

---

## 2. Independent Line-by-Line Code Audit and Unit Verification

No algorithmic or sign bug was found in `solve.cpp`. Direct compiled unit tests against the unmodified source confirm:

| Unit / differential test | Measured result | Verdict |
|---|---|---|
| Relativistic Boris cyclotron ($\gamma = \sqrt{10}$, $m_e = 1/25$, $q = -1$, $N = 40,80,160,320$) | $|\Delta\mathbf{u}|/|\mathbf{u}_0| = 2.019\times 10^{-4}$ at $N=320$; convergence ratio $3.9889 \to 3.9972 \to 3.9993$; $|\Delta\gamma|/\gamma \le 7.02\times 10^{-16}$; $u_y(\Delta t>0) > 0$ | Exact 2nd-order relativistic rotation, exact energy invariance in pure $\mathbf{B}$ |
| $\mathbf{E}\times\mathbf{B}$ drift ($E_y=0.05$, $B_z=1$, 2000 steps) | $\langle v_x \rangle = 0.0499972$, $\langle v_y \rangle = 1.73\times 10^{-6}$ | Exact drift velocity and sign |
| Vacuum spectral Maxwell plane wave ($k=k_x$, 100 steps) | $|e_{\mathrm{end}}/e_0| = 1$, phase error vs $e^{-ikT} = 1.57\times 10^{-15}$, `gauss` $= 0$, `divB` $= 0$ | Exact dispersion to machine precision |
| $\Delta t$ refinement (`small` $32\times 16\times 4$, `ppc=4`, `pert=0.12`, $t=1.6$) | $|F(\Delta t)-F(\Delta t/2)| = 6.538\times 10^{-5}$, $|F(\Delta t/2)-F(\Delta t/4)| = 1.723\times 10^{-5}$ (ratio $3.7935$) | Clean 2nd-order convergence |
| Harris equilibrium at $t=0$ (`small`, `ppc=4`) | $\max|\rho| = 3.66\times 10^{-15}$; $\langle J_z(L_y/4)\rangle = 0.1821$ vs $B_0/\delta = 0.1846$ | Exact neutrality; $1.4\%$ offset from `ppc=4` noise and relativistic $\langle u_z/\gamma\rangle$ vs $v_d$ |
| Filtered continuity residual (`small`, 10 steps) | $\max|\partial_t \rho_k + i\mathbf{k}\cdot\mathbf{J}_k| / \max|i\mathbf{k}\cdot\mathbf{J}_k| = 0.7437$ | Expected consequence of non-charge-conserving CIC deposition + Gauss projection |

Two minor harmless code items were noted (no output effect): a dead real-space `eb/ee` loop overwritten by Parseval energy in `report()`, and initializing `lo = 1e50` after `i=0` rather than at `flux=0` (irrelevant for a periodic zero-mean $B_y$).

---

## 3. Archive Integrity and Machine-Verified Invariants

All 4 shards (`results_0.json.gz`–`results_3.json.gz`, 9.96 MB compressed, 30.65 MB raw) contain **512/512 complete realizations** (`failed = 0`, 33 snapshots each = 16,896 snapshots, 16 strata $\times$ 32 realizations) with zero NaN/Inf values. Pure-stdlib verification (`verify.py`) confirms:

- $\max |\nabla\cdot\mathbf{E}_k - \rho_k| = 6.5949\times 10^{-19}$ (bound $\le 10^{-17}$)
- $\max |\mathbf{k}\cdot\mathbf{B}_k| = 4.0667\times 10^{-18}$ (bound $\le 10^{-17}$)
- $\max |E_{\mathrm{tot}} - (E_b + E_e + E_{k,i} + E_{k,e})| = 6.2800\times 10^{-11}$ (JSON print precision)
- $\max |E_{\mathrm{rand}} - (E_k - E_{\mathrm{bulk}})| = 1.0000\times 10^{-11}$ (JSON print precision)
- $\max |\mathbf{P}(t) - \mathbf{P}(0)| = 2.9772\times 10^{-6}$ (bound $\le 5\times 10^{-6}$)
- Spectrum sum across all 33,792 spectra: $[1.982093, 1.982388]$ vs analytic $\langle n \rangle = 1.982227$ ($<0.008\%$ deviation)
- `Elsasser_plus == Elsasser_minus == 0` in all snapshots (non-wave cases).

---

## 4. Complete 16-Stratum Results

Rates below are normalized by $B_0^2 = v_{Ai} B_0 = 0.01440$ (and also shown normalized by $B_{x,\mathrm{asym}}^2 = 0.01165 = 0.8089\,B_0^2$). $R_{\mathrm{pk}}$ is the peak finite-difference slope of the 32-realization ensemble mean $F(t)$ over a $\Delta t_{\mathrm{out}} = 3.125$ interval (`t_pk = 53.12` for `pert=0.024`, `t_pk = 21.88` for `pert=0.12`). $R_{\mathrm{avg}} = (F_{\mathrm{end}}-F_0)/(t_{\mathrm{end}} B_0^2)$ and $R_{\mathrm{post}} = (F_{\mathrm{end}}-F_{\min})/((t_{\mathrm{end}}-t_{\min})B_0^2)$.

| case | $L_z/d_i$ | `pert` | `ppc` | $F_0$ | $F_{\min}$ ($t_{\min}$) | $F_{\mathrm{end}} \pm \mathrm{SE}$ | $\Delta F/\psi_{\mathrm{avail}}$ | $R_{\mathrm{pk}}/B_0^2$ | $R_{\mathrm{pk}}/B_{x,\mathrm{asym}}^2$ | $R_{\mathrm{avg}}/B_0^2$ | $\Delta E_b$ | $\Delta E_{k,i}$ | $\Delta E_{k,e}$ | $\Delta E_{\mathrm{tot}}/E_0$ | $\Delta E_{\mathrm{tot}}/|\Delta E_b|$ |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 1 | 0.024 | 16 | 0.01088 | 0.01060 (18.76) | $0.01328 \pm 0.00007$ | 0.0200 | $0.0083 \pm 0.0008$ | 0.0102 | 0.0017 | $-0.000067$ | $+0.000028$ | $+0.000052$ | $+0.177\%$ | 0.325 |
| 0 | 1 | 0.024 | 32 | 0.01088 | 0.01055 (15.64) | $0.01347 \pm 0.00007$ | 0.0216 | $0.0090 \pm 0.0007$ | 0.0112 | 0.0018 | $-0.000060$ | $+0.000027$ | $+0.000039$ | $+0.088\%$ | 0.180 |
| 1 | 2 | 0.024 | 16 | 0.01088 | 0.01061 (18.76) | $0.01335 \pm 0.00007$ | 0.0206 | $0.0070 \pm 0.0006$ | 0.0086 | 0.0017 | $-0.000067$ | $+0.000028$ | $+0.000052$ | $+0.172\%$ | 0.311 |
| 1 | 2 | 0.024 | 32 | 0.01088 | 0.01050 (15.64) | $0.01320 \pm 0.00005$ | 0.0194 | $0.0078 \pm 0.0004$ | 0.0097 | 0.0016 | $-0.000060$ | $+0.000027$ | $+0.000038$ | $+0.085\%$ | 0.174 |
| 2 | 3 | 0.024 | 16 | 0.01088 | 0.01049 (15.64) | $0.01328 \pm 0.00005$ | 0.0200 | $0.0080 \pm 0.0004$ | 0.0099 | 0.0017 | $-0.000067$ | $+0.000027$ | $+0.000051$ | $+0.170\%$ | 0.309 |
| 2 | 3 | 0.024 | 32 | 0.01088 | 0.01050 (15.64) | $0.01315 \pm 0.00004$ | 0.0189 | $0.0079 \pm 0.0004$ | 0.0098 | 0.0016 | $-0.000060$ | $+0.000027$ | $+0.000038$ | $+0.085\%$ | 0.175 |
| 3 | 4 | 0.024 | 16 | 0.01088 | 0.01048 (18.76) | $0.01325 \pm 0.00005$ | 0.0198 | $0.0069 \pm 0.0004$ | 0.0085 | 0.0017 | $-0.000067$ | $+0.000027$ | $+0.000051$ | $+0.170\%$ | 0.310 |
| 3 | 4 | 0.024 | 32 | 0.01088 | 0.01048 (15.64) | $0.01313 \pm 0.00003$ | 0.0188 | $0.0077 \pm 0.0002$ | 0.0095 | 0.0016 | $-0.000060$ | $+0.000027$ | $+0.000039$ | $+0.085\%$ | 0.174 |
| 4 | 1 | 0.120 | 16 | 0.05440 | 0.05212 (12.52) | $0.05906 \pm 0.00009$ | 0.0389 | $0.0268 \pm 0.0008$ | 0.0331 | 0.0032 | $-0.000305$ | $+0.000173$ | $+0.000144$ | $+0.179\%$ | 0.072 |
| 4 | 1 | 0.120 | 32 | 0.05440 | 0.05208 (12.52) | $0.05898 \pm 0.00008$ | 0.0382 | $0.0278 \pm 0.0005$ | 0.0344 | 0.0032 | $-0.000298$ | $+0.000172$ | $+0.000132$ | $+0.090\%$ | 0.037 |
| 5 | 2 | 0.120 | 16 | 0.05440 | 0.05211 (12.52) | $0.05907 \pm 0.00008$ | 0.0390 | $0.0263 \pm 0.0006$ | 0.0325 | 0.0033 | $-0.000306$ | $+0.000173$ | $+0.000144$ | $+0.172\%$ | 0.070 |
| 5 | 2 | 0.120 | 32 | 0.05440 | 0.05212 (12.52) | $0.05892 \pm 0.00005$ | 0.0378 | $0.0272 \pm 0.0004$ | 0.0336 | 0.0031 | $-0.000298$ | $+0.000172$ | $+0.000131$ | $+0.087\%$ | 0.036 |
| 6 | 3 | 0.120 | 16 | 0.05440 | 0.05202 (12.52) | $0.05900 \pm 0.00007$ | 0.0384 | $0.0273 \pm 0.0004$ | 0.0338 | 0.0032 | $-0.000306$ | $+0.000173$ | $+0.000143$ | $+0.173\%$ | 0.070 |
| 6 | 3 | 0.120 | 32 | 0.05440 | 0.05209 (12.52) | $0.05900 \pm 0.00005$ | 0.0384 | $0.0274 \pm 0.0004$ | 0.0338 | 0.0032 | $-0.000299$ | $+0.000173$ | $+0.000131$ | $+0.087\%$ | 0.036 |
| 7 | 4 | 0.120 | 16 | 0.05440 | 0.05207 (12.52) | $0.05899 \pm 0.00007$ | 0.0383 | $0.0261 \pm 0.0004$ | 0.0323 | 0.0032 | $-0.000306$ | $+0.000174$ | $+0.000143$ | $+0.173\%$ | 0.070 |
| 7 | 4 | 0.120 | 32 | 0.05440 | 0.05210 (12.52) | $0.05895 \pm 0.00003$ | 0.0380 | $0.0269 \pm 0.0004$ | 0.0332 | 0.0032 | $-0.000299$ | $+0.000173$ | $+0.000131$ | $+0.087\%$ | 0.036 |

Initial energies are $E_{b0} = 0.005469$, $E_{\mathrm{tot},0} = 0.012198$ (`pert=0.024`) and $E_{b0} = 0.005595$, $E_{\mathrm{tot},0} = 0.012323$ (`pert=0.12`).

---

## 5. Key Findings and Diagnostic Cautions

### 5.1 Spanwise ($L_z$) invariance in the early regime ($\Omega_{ci} t \le 12$)

At `ppc=32`, Welch two-sample comparisons between $L_z = 4.0\,d_i$ ($n_z=32$) and $L_z = 1.0\,d_i$ ($n_z=8$) show no physically meaningful enhancement from larger spanwise period:
- **`pert=0.12`:** $F_{\mathrm{end}}(4) - F_{\mathrm{end}}(1) = -0.000027 \pm 0.000085$ ($-0.046\%$, $t = -0.321$); $R_{\mathrm{pk}}(4) - R_{\mathrm{pk}}(1) = -0.00099 \pm 0.00058$ ($t = -1.691$); $\Delta E_b$ differs by $-1.0\times 10^{-6} \pm 0.4\times 10^{-6}$ ($t = -2.741$, $0.3\%$ of $|\Delta E_b|$).
- **`pert=0.024`:** $F_{\mathrm{end}}(4) - F_{\mathrm{end}}(1) = -0.000345 \pm 0.000078$ ($-2.56\%$, $t = -4.419$), flattening above $L_z = 2\,d_i$ ($0.01320, 0.01315, 0.01313$), while $\Delta E_b$ is identical ($-0.000060$ vs $-0.000060$, $\Delta = -0.0\times 10^{-6} \pm 0.2\times 10^{-6}$, $t = -0.228$) and $R_{\mathrm{pk}}$ differs by $-0.00134 \pm 0.00072$ ($t = -1.871$). Because `flux_range` applies a `max - min` range operator to a $z$-averaged curve whose shot noise drops as $1/\sqrt{n_z}$, the small upward bias at $n_z = 8$ is consistent with noise-range bias rather than enhanced 3D reconnection.

### 5.2 Exact `ppc` convergence and shot-noise diagnostics

Comparing `ppc=16` vs `ppc=32` pooled across all $L_z$ (128 realizations per `ppc` per `pert`):

| Diagnostic | `pert=0.024` (`16` vs `32`, ratio) | `pert=0.12` (`16` vs `32`, ratio) | Scaling signature |
|---|---|---|---|
| Secular $\Delta E_{\mathrm{tot}}/E_0$ | $0.1725\%$ vs $0.0860\%$ (**2.0057**) | $0.1742\%$ vs $0.0877\%$ (**1.9859**) | Exact $1/\mathrm{ppc}$ numerical heating (Gauss-projected CIC) |
| Electron `bulk_e` step-0$\to$1 jump | $5.0\times 10^{-5}$ vs $2.6\times 10^{-5}$ (**1.9615**) | $5.3\times 10^{-5}$ vs $2.8\times 10^{-5}$ (**1.8648**) | $O(1/\mathrm{ppc})$ cell-mean velocity noise energy |
| Electron `jet_max` ($t > 0$) | $0.1109$ vs $0.0781$ (**1.4202**) | $0.1169$ vs $0.0864$ (**1.3527**) | $1/\sqrt{\mathrm{ppc}}$ ($\sqrt{2}=1.414$) thermal shot noise, not a jet |
| Terminal $F_{\mathrm{end}}$ diff | $+0.404\%$ | $+0.115\%$ | Well converged |
| Magnetic energy drop $\Delta E_b$ diff | $+12.32\%$ | $+2.41\%$ | Moderate sensitivity at weak `pert` ($\Delta E_{\mathrm{tot}}/|\Delta E_b| = 0.174$–$0.180$ at `ppc=32`) |

### 5.3 Non-proxy diagnostics that must not be misread

1. **`Ez_sheet_mean` is not the reconnection rate.** It averages $E_z$ over all $x$ and $z$ at $y = L_y/4$, whereas $\partial_t \langle A_z \rangle_z = -\langle E_z \rangle_z$ implies the flux-transfer rate is $\langle E_z(X) - E_z(O)\rangle_z$. In `ppc=32` ensemble means, `Ez_sheet_mean`/$B_0^2$ oscillates between $-0.0315$ and $+0.0561$ (`pert=0.024`) and between $-0.0560$ and $+0.0693$ (`pert=0.12`), peaking at $t = 3.12$ while $dF/dt < 0$.
2. **`JdotE` carries a $1/\mathrm{ppc}$ negative bias on electrons.** In `report()`, particle velocity is at $t^{n+1/2}$ while $\mathbf{E}$ is at $t^{n+1}$ (half-step staggered) and sampled only every $\Delta t_{\mathrm{out}} = 3.125$ ($78$ steps). Integrating `JdotE` by trapezoid for `case=4` yields $+0.000325$ (ions) and $-0.000141$ (electrons) at `ppc=16` vs $+0.000349$ and $+0.000008$ at `ppc=32`, whereas actual kinetic energy gains are $\Delta E_{k,i} = +0.000172$ and $\Delta E_{k,e} = +0.000132$. The electron shift matches the half-step Ampère correlation against $-dt\,|\mathbf{J}_{e,\mathrm{noise}}|^2$.
3. **Energy partition and supra-threshold tail (`pert=0.12`, `ppc=32`).** Of $|\Delta E_b| = 0.000299$ ($5.3\%$ of $E_{b0}$), ions gain $+0.000173$ ($58\%$) and electrons gain $+0.000131$ ($44\%$), with electric field energy $+0.000006$ and numerical drift $+0.000011$ ($3.6\%$ of $|\Delta E_b|$). Frame-transformed tail energy above $\max(6T, B_0^2/2) = 0.0072$ increases by $\Delta E_{\mathrm{tail},i} = +0.000023$ and $\Delta E_{\mathrm{tail},e} = +0.000034$ (from initial values $0.000091$ and $0.000055$), corroborated by the spectrum bins $k \ge 39$ ($E \ge 7.5\times 10^{-3}$): ions $0.01951 \to 0.02516$ ($+29.0\%$) and electrons $0.00542 \to 0.00907$ ($+67.2\%$).

### 5.4 Supplementary 2D harmonic and long-horizon diagnostics

Additional local runs with the exact unmodified `solve.cpp` (2D equivalent $n_z=1$, `ppc=16`, same $n_x,n_y,\Delta x,\Delta t,B_0,\beta,\delta,n_s,m_i/m_e$) diagnose why `flux_range` stays small while $|\Delta E_b|$ is substantial:

- **Hidden $m=2$ harmonic growth (`pert=0.12`, $t=0 \to 100$):** Fourier amplitudes of $B_y(x, L_y/4)/B_0$ for $(m=1,2,3)$ evolve from $(0.1365, 0, 0)$ to $(0.1439, 0.0558, 0.0182)$ (with $m=2$ peaking at $0.0623$ at $t=80$), while $B_x^2$ energy falls $11.4\%$ ($0.6704 \to 0.5937$ of $E_{b0}$) and guide $B_z^2$ rises ($0.3236 \to 0.3313$). Because $\max(A\cos x + B\cos 2x) - \min(A\cos x + B\cos 2x) = 2A$ for $|B| \le A/4$, `flux_range` is blind to moderate $m=2$ growth.
- **Unperturbed control (`pert=0`, $t=0\to 100$):** $F_1$ grows spontaneously from $0$ to $0.00442$ with $B_y$ harmonics $(0.0021, 0.0066, 0.0131)$, confirming genuine collisionless tearing activity in the solver.
- **Extended horizon ($t = 300$, $\Omega_{ci} t = 36$, 2D $n_z=1$):** At `pert=0.12`, $F$ plateaus around $0.072$–$0.076$ while numerical energy drift grows linearly to $\Delta E_{\mathrm{tot}} = +0.00025$ ($70\%$ of $|\Delta E_b| = 0.00036$). At `pert=0.024`, $F$ continues rising slowly ($0.0125 \to 0.0274$, $R \lesssim 0.01$) with $\Delta E_{\mathrm{tot}} = +0.00024$ ($>200\%$ of $|\Delta E_b| = 0.00011$).

---

## 6. Comparison with Verified Literature and Explicit Scope Limits

1. **Normalized reconnection rates vs. canonical collisionless fast reconnection:**
   - The Geospace Environmental Modeling (GEM) challenge (Birn et al. 2001) uses a substantially larger Harris sheet ($L_x \times L_y = 25.6 \times 12.8\,d_i$, $\lambda = 0.5\,d_i$, $n_\infty/n_0 = 0.2$, $T_e/T_i = 0.2$, $m_i/m_e = 25$) and establishes a fast collisionless normalized rate of order $\sim 0.1$, explained theoretically as a maximum steady-state local rate of order $0.1$ (bounded below $\sim 0.2$) set by upstream/downstream MHD-scale geometry (Liu et al. 2017).
   - Here `PC-008963` uses a box less than half GEM's size in both $x$ and $y$ ($12 \times 6 \times \{1\text{–}4\}\,d_i$), higher background density ($n_{\mathrm{up}}/n_{\mathrm{sheet}} = 1/3$), finite guide field $0.5\,B_0$, thicker sheet $\delta = 0.65\,d_i$, and horizon $\Omega_{ci} t = 12$. Its ensemble-mean peak projected rates ($R_{\mathrm{pk}}/B_{x,\mathrm{asym}}^2 = 0.0095$–$0.0112$ at `pert=0.024`, $0.0332$–$0.0344$ at `pert=0.12`; time-averaged $0.0016$–$0.0033$) are roughly $3\times$–$10\times$ below the canonical $\sim 0.1$ fast reconnection rate and over an order of magnitude below the local turbulent 3D rate ($\sim 0.4$) noted in the problem statement (Liu, Fujimoto & Cao 2024).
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
