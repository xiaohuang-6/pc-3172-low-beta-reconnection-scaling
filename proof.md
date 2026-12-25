# PC-003172: Deep Audit, Initialization/Diagnostic Fixes, and Nonthermal-Tail Assessment of a 2D Low-Beta Spectral-Maxwell PIC Archive

**Problem:** `PC-003172` (*Scaling of nonthermal particle acceleration and energy partition to macroscopic, very-low-beta reconnection*)  
**Claim:** `partial result` (archive audit, solver bug fixes, 23 controlled verification runs, and quantitative finding that no hard nonthermal power law forms and nominal `beta_e <= 0.02` is never attained in the archive; the full macroscopic scaling problem remains open).

---

## 1. Shared Solver Lineage Disclosure

The archived solver `data/solve.cpp.gz` (`10,803` bytes raw, `md5 = 09cf10e29988011193c770e57b33f8a9`, `sha256 = f43656dbda721baee2961cadf6a0d6cb3a0f2510bede960bf29fa8dc17764c24`) is byte-identical to the multi-problem spectral-Maxwell PIC codebase used in sibling Physics Commons submissions `PC-8963` (`#7317`, `!wave` 3D reconnection branch), `PC-755` (`#7336`, balanced `wave=true` Alfvénic branch), `PC-4227` (`#7345`, imbalanced `wave=true` Alfvénic branch), and `PC-4850` (`!wave` guide-field/beta scan). Here `PC-3172` exercises line 107 of the `!wave` branch (`nx = 64*(a+1)`, `ny = 64`, `nz = 1`, `beta in {0.006, 0.03}`, `guide = 0.25`, `pert = 0.08`, `B0 = 0.12`, `ratio = m_i/m_e = 25`, `tau = T_i/T_e = 1`, `delta = 0.65`, `ns = 2`, `dx = 0.125`, `dt = 0.04`).

Because `PC-3172` is a `!wave` case, the `wave=true` initialization defects patched in `PC-755`/`PC-4227` (missing `J = curl(delta B)` on transverse Alfvén modes and `div E = 0` stripping `90.4716%` of `E_y = -v_z B0`) do not fire directly. However, **this audit uncovers seven distinct `!wave` initialization, scaling, and diagnostic defects** in `PC-3172`, implements and unit-tests a clean patched/diagnostic solver (`data/solve_fixed.cpp.gz`, `26,536` bytes raw, `sha256 = 83cb225337ccfe12035aa0b8458989632458d1adcaf02eabd361c11c30c10ef4`), and validates every fix with 23 controlled simulations (`data/controls.json.gz`).

---

## 2. Governing Equations, Units, and Archive Integrity

Units set `c = epsilon_0 = mu_0 = m_i = |q| = n_upstream = 1`, giving `d_i = 1`, `d_e = 0.2`, `m_e = 0.04`, `omega_pe = 5.0` (upstream), `omega_pe,sheet = 8.660` (sheet center, `n = 3`), `omega_ce = B0 sqrt(1 + guide^2)/m_e = 3.092`, `sigma_i,cold = B0^2 = 0.0144`, `sigma_e,cold = B0^2 * (m_i/m_e) = 0.36`, and relativistic upstream Alfvén speed `V_A = B0 / sqrt(1 + B0^2) = 0.119145`. The domain is 2D periodic (`nz = 1`) with `Ly = 64 * 0.125 = 8 d_i`, `Lx = {8, 16, 24, 32} d_i`, `dx = 0.125 = 0.625 d_e`, `dt = 0.04` (`omega_pe * dt = 0.20`, `omega_pe,sheet * dt = 0.346`, `omega_ce * dt = 0.124`, `dt/dx = 0.32`).

The solver advances particles with a relativistic Boris push, deposits `J` and `rho` by CIC with reciprocal Gaussian smoothing `f(k) = exp(-0.5 dx^2 |k|^2)` (Nyquist modes zeroed), and advances transverse spectral Maxwell fields with exact piecewise-constant-current propagators while reconstructing longitudinal `E_L` from filtered `rho` via Gauss's law (`div E = rho_f`, no trajectory-based charge-conserving continuity).

### Archive Integrity (`verify.py`)

All 4 shards (`results_0.json.gz`–`results_3.json.gz`) pass fail-closed checks:
- **512/512 complete**, `failed = 0`, 8 cases × 64 realizations (32 at `ppc = 16`, 32 at `ppc = 32`), 33 snapshots each (**16,896 snapshots**), **zero `NaN`/`Inf`**.
- `max_gauss = 1.318989e-18`, `max_divB = 3.386435e-17`.
- `max |Etot - (Eb + Ee + Ek_i + Ek_e)| = 3.740000e-11`.
- `max |random - (kinetic - bulk)| = 1.000000e-11`.
- `max |P(t) - P(0)| = 5.847272e-06`.
- `max |Eb(0) - Eb0_analytic| = 2.343617e-12` across all 512 runs.
- Spectrum weighted density sum lies in `[1.728552, 1.729700]` vs exact analytic `<n> = 1.729186` (`42.1693%` excess Harris-sheet particles).
- Re-running `data/solve_fixed.cpp.gz` in compatibility mode (`check_c0`, Case 0, `seed_pair = 1`, `ppc = 32`) matches all 33 archive snapshots to **`1.000000e-10`** (1 ULP of `setprecision(9)` on `flux_range` at snapshots 30–31; `Eb`, `Ee`, `kinetic_i`, `kinetic_e` match to `< 1e-12`).

---

## 3. Defects and Caveats Identified in `solve.cpp` (`!wave` Branch)

### 3.1 Defect 1 — Nominal `beta_e <= 0.02` is never attained anywhere in the domain (`lines 63, 76, 79`)
The double Harris sheet uses `B_x0 = B0 tanh(cos(y)/(k_y delta))` with `Ly = 8 d_i`, `k_y = 2 pi / 8 = 0.7854`, `delta = 0.65 d_i`, so `k_y delta = 0.510509` and `1/(k_y delta) = 1.958830`. Even at the upstream lobe midplane (`y = 0`, farthest from both sheets):
- `B_x(0)/B0 = tanh(1.958830) = 0.961000` (`7.65%` magnetic-pressure deficit),
- `a(0) = sech^2(1.958830) = 0.076478`, `n(0) = 1 + 2 a(0) = 1.152956`,
- Nominal `beta = 0.006` (`beta_e,nom = 0.003`, `T_e,nom = 2.160e-5`): actual `T_e(0) = 2.575e-4` (**`11.92x`** hotter), **`beta_e(0) = 0.044654`** using `B_x(0)` (**`14.88x`** nominal) or **`0.041824`** using `B_tot(0)` (**`13.94x`** nominal),
- Nominal `beta = 0.030` (`beta_e,nom = 0.015`, `T_e,nom = 1.080e-4`): actual `T_e(0) = 3.325e-4` (**`3.08x`** hotter), **`beta_e(0) = 0.057648`** using `B_x(0)` (**`3.84x`** nominal) or **`0.053994`** using `B_tot(0)` (**`3.60x`** nominal).

Thus both nominal cases sit above `beta_e = 0.02` everywhere in the box, separated by only `29%` in actual lobe `beta_e` rather than `5x`, and **`98.38%`** of the initial thermal energy at `beta = 0.006` resides inside the Harris sheets rather than the upstream lobes.

### 3.2 Defect 2 — Seed perturbation `pert*(k_y/k_x)` blows up with `Lx`, plus accidental `e = 1.15` 2D boost (`lines 62-63`)
At `nz = 1` (`z = 0`), `e = 1 + 0.15 cos(0) = 1.15` boosts the 2D perturbation by `15%` (`pert_eff = 0.092`). Worse, because `B_pert,x = B0 * pert * (k_y/k_x) * cos(x) cos(y) * e` with `k_y/k_x = Lx/Ly in {1, 2, 3, 4}`:

| `Lx` | `pert_x/B0` | `pert_y/B0` | `dEb_pert` | `Eb0_analytic` | `dEb_pert / |dEb_arch(ppc=32)|` | `0.5 m_e <(curl B_pert)^2>` | `0.5 <(curl B_pert)^2> dt^2` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 8 | 0.092 | 0.092 | `3.047e-5` | `0.00505540` | 19.8% | `1.504e-6` | `6.015e-8` |
| 16 | 0.184 | 0.092 | `7.618e-5` | `0.00510110` | 17.1% | `2.349e-6` | `9.398e-8` |
| 24 | 0.276 | 0.092 | `1.524e-4` | `0.00517728` | 20.8% | `4.177e-6` | `1.671e-7` |
| 32 | 0.368 | 0.092 | `2.590e-4` | `0.00528393` | 26.6% | `6.790e-6` | `2.716e-7` |

At `Lx = 32`, the imposed `B_pert,x` reaches **`36.8%` of `B0`** and its initial energy (`2.590e-4`) is **`8.5x`** larger than at `Lx = 8`. Additionally, `A_z,pert` grows linearly with `Lx` (`flux_range(0)` jumps from `0.02782` to `0.11187`). Note that switching to `--pert_mode 1 --fix_e1 1` (`p_bx = pert`, `p_by = pert * k_x / k_y`, `e = 1.0`; `data/solve_fixed.cpp.gz` lines 117–121) weakens the **entire seed mode** `(B_pert,x, B_pert,y, A_z,pert)` by `e * (k_y/k_x)` (`2.30x` at `Lx = 16`, `4.60x` at `Lx = 32`), not only `B_pert,x`.

### 3.3 Defect 3 — Missing perturbation current `J_z,pert = (curl B_pert)_z` at `t = 0` (`line 78`)
Only the Harris background current `J_z0 = B0 sin(Y) a / delta` is loaded on particles; `(curl B_pert)_z = B0 e (p_by k_x + p_bx k_y) cos(X) sin(Y)` is omitted. Our patch (`--fix_jpert 1`) loads `-J_z,pert / n` onto electrons. In paired `rep = 1` runs at `Lx = 8` (`check_c0` vs `c0_fixj_p32`), removing this imbalance eliminates an early `dEke(orig - fixj) = +1.34e-6` (`t = 2.08`) / `+1.66e-6` (`t = 4.16`) and `dEb(orig - fixj) = -1.29e-6` / `-1.84e-6` transient, matching the analytic missing electron kinetic energy `0.5 m_e <(curl B_pert)^2> = 1.504e-6` (at `Lx = 32`, `6.790e-6`). This transient is secondary (`~1%` of `|dEb|`) compared to Defects 1, 2, 4, and 5.

### 3.4 Defect 4 — Non-Jüttner Gaussian 4-velocity draw + filter softening drive 1D Harris-sheet breathing (`lines 79-84, 126-127`)
Drawing Gaussian 4-velocity `u ~ N(0, T/m)` rather than a Maxwell-Jüttner distribution yields a relativistic pressure deficit `p_yy/(n T) ≈ 1 - 2.5 (T/m)`. At the Harris sheet center (`T_sheet = 1.207e-3`, `T_sheet/m_e = 0.0302`), electron `p_e,yy` is **`7.5%` too low**, giving box-averaged `<dp_yy> = -7.785e-5` (electrons) and `-3.470e-6` (ions), total **`-8.132e-5`** (partially offset by Gaussian-filter softening of `B_x0`: `Bx0_filter_dEb = -5.416e-5`). It also suppresses initial electron `Ek_e(0)` (`0.001963` vs nonrelativistic `0.002015`, while Harris drift accounts for `0.000344` ions vs `0.000014` electrons) and cuts `t = 0` electron `tail_frame` by `40%` (`2.005e-5` vs `3.327e-5` ions and analytic nonrelativistic `3.444e-5`). At `m_i/m_e = 100`, `T_sheet/m_e = 0.120` makes this deficit `4x` worse (`~30%`!). In the unperturbed `pert = 0` control `h0_b006_p64` (`ppc = 64`), the sheets undergo a large 1D fast-magnetosonic breathing oscillation (`T_osc ≈ 50`, `dEb = -7.534e-5` at `t = 33.36`, bouncing back to `-1.205e-5` at `t = 50.00`, `-5.518e-5` at `t = 66.68`) with `By_m < 0.007`.

### 3.5 Defect 5 — `O(1/ppc)` finite-grid self-heating, shot noise, and `t_end` confound (`lines 140-158, 193-206, 215`)
- At nominal `beta = 0.006` and `0.03`, `dx/lambda_De,nom = 26.90` and `12.03`, causing severe aliasing self-heating (Langdon 1970) compounded by non-charge-conserving Gauss projection.
- Total energy drift `dEtot` scales strictly as `t_end / ppc`: **`14.64%–26.63%`** of `|dEb|` at `ppc = 16`, **`7.40%–14.05%`** at `ppc = 32` (`dEtot(16)/dEtot(32) = 1.984–2.015` across all 8 cases).
- Opposite-velocity particle pairing cancels `bulk(0)` identically, creating a spurious step-1 jump in `bulk_e` (`+2.38e-5` to `+3.16e-5` at `ppc = 32`, `+4.48e-5` to `+5.55e-5` at `ppc = 16`) and matching drop in `random_e` (`-1.68e-5` to `-2.57e-5` at `ppc = 32`).
- Electron `jet_max` scales as `1/sqrt(ppc)` (ratio `16/32` = `1.275–1.378` vs `sqrt(2) = 1.414`; `pert = 0` gives `0.0789, 0.0581, 0.0388` at `ppc = 16, 32, 64`).
- `t_end = min(210, Lx/B0) = {66.68, 133.32, 200.00, 210.00}` (`Omega_ci t_end = {8, 16, 24, 25.2}`) varies `3.15x` across `Lx`, confounding system-length scaling with evolution time.

### 3.6 Defect 6 — Legacy staggered `JdotE` bug and pre-rotation `v_-` bias in `work_epar + work_eperp` (`line 194`)
Trapezoidal integration of legacy `JdotE_e` yields the **wrong sign and up to `6x` overestimate** (`-0.00276` vs actual `+0.00046` in Case 3 `ppc = 16`; `-0.00141` vs `+0.00040` at `ppc = 32`), scaling as `-1/ppc`.

In `data/solve_fixed.cpp.gz`, we derive and implement the **exact midpoint Boris work identity**:
```
dE = m*(gamma_1 - gamma_0) = (q*dt/2) * E . [(u_0 + u_-)/(gamma_0 + gamma_-) + (u_+ + u_1)/(gamma_+ + gamma_1)]
```
which satisfies `|w_exact - dE| <= 7.51e-21` and `|(w_epar + w_eperp) - dE| <= 7.51e-21` across all 23 control runs (compared with a **`+2.56e-5` (`+32.6%`) `O(dt)` bias** in pre-rotation `v_-` electron `work_eperp` in `check_c0`!).

### 3.7 Defect 7 — `tail_frame`, `flux_range`, and `Ez_sheet_mean` diagnostic caveats (`lines 176-180, 202-206`)
- `tail_frame` uses NGP cell velocity lookup (`int(a.x.x)`) over CIC moments, overlaps `random`, and sets threshold `max(6 T_s, B0^2/2) = 0.0072` (`667 T_up` at `beta = 0.006`, `133 T_up` at `beta = 0.03`), which equals `~6 T_sheet`. Thus `tail_frame(0)` is already nonzero purely from the Harris sheet Maxwellian (`3.33e-5` / `4.01e-5` ions, `2.01e-5` / `2.42e-5` electrons). In `check_c0`, **`100.0%`** of electron `tail_frame` (`2.270e-5`) and `96.7%` of ion `tail_frame` (`3.595e-5` vs `1.229e-6` upstream) lie inside the Harris sheets, and NGP inflates `tail_frame` over CIC velocity lookup by `+8.7%` (electrons) and `+14.5%` (ions).
- `flux_range` misses higher harmonics: in `check_c0`, `B_y(m=1..4)/B0 = [0.106, 0.010, 0.018, 0.011]` (`m=3` exceeds the entire `m=1` growth of `+0.015`); in `c0_Ly16_b006_t200_p32`, `B_y(m=1..3)/B0 = [0.131, 0.045, 0.057]`.
- `Ez_sheet_mean` is a global sheet average (`+3.039e-4` in `check_c0`), not the reconnection electric field `Ez(X) - Ez(O)` (`-7.882e-4`).

---

## 4. Archive Ensemble Results (512 Runs, 16 Strata)

All values below are verified in `summary.json` by `verify.py`.

### 4.1 Terminal Statistics (`ppc = 32`, `n = 32` realizations per case)

| Case | `Lx` | `beta` | `t_end` | `dEb` | `dEtot` (`% |dEb|`) | `dEki/|dEb|` | `dEke/|dEb|` | `flux: 0 -> end` | `peakR/B0^2` | `tfi: 0 -> end` | `tfe: 0 -> end` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 8 | 0.006 | 66.68 | `-0.000154` | `+2.12e-5` (`13.76%`) | 0.560 | 0.517 | `0.0278 -> 0.0334` | 0.0155 | `3.33e-5 -> 3.23e-5` | `2.01e-5 -> 2.71e-5` |
| 1 | 16 | 0.006 | 133.32 | `-0.000446` | `+4.35e-5` (`9.75%`) | 0.596 | 0.474 | `0.0559 -> 0.0720` | 0.0207 | `3.35e-5 -> 4.74e-5` | `1.97e-5 -> 4.92e-5` |
| 2 | 24 | 0.006 | 200.00 | `-0.000731` | `+6.80e-5` (`9.31%`) | 0.623 | 0.450 | `0.0839 -> 0.1105` | 0.0244 | `3.36e-5 -> 7.08e-5` | `1.95e-5 -> 7.00e-5` |
| 3 | 32 | 0.006 | 210.00 | `-0.000973` | `+7.20e-5` (`7.40%`) | 0.644 | 0.414 | `0.1119 -> 0.1294` | 0.0189 | `3.36e-5 -> 1.17e-4` | `1.95e-5 -> 9.48e-5` |
| 4 | 8 | 0.030 | 66.68 | `-0.000152` | `+2.13e-5` (`14.05%`) | 0.561 | 0.517 | `0.0278 -> 0.0334` | 0.0160 | `4.01e-5 -> 3.82e-5` | `2.42e-5 -> 3.22e-5` |
| 5 | 16 | 0.030 | 133.32 | `-0.000436` | `+4.33e-5` (`9.94%`) | 0.598 | 0.473 | `0.0559 -> 0.0712` | 0.0222 | `4.01e-5 -> 5.56e-5` | `2.40e-5 -> 5.66e-5` |
| 6 | 24 | 0.030 | 200.00 | `-0.000717` | `+6.71e-5` (`9.35%`) | 0.625 | 0.447 | `0.0839 -> 0.1097` | 0.0238 | `4.01e-5 -> 8.07e-5` | `2.37e-5 -> 8.03e-5` |
| 7 | 32 | 0.030 | 210.00 | `-0.000958` | `+7.14e-5` (`7.46%`) | 0.645 | 0.413 | `0.1119 -> 0.1282` | 0.0167 | `4.01e-5 -> 1.30e-4` | `2.37e-5 -> 1.07e-4` |

At `ppc = 16`, `dEtot/|dEb|` doubles to `26.36%, 19.00%, 17.96%, 14.64%` (`beta = 0.006`) and `26.63%, 19.13%, 18.05%, 14.71%` (`beta = 0.030`), and `JdotE_e` integrates to `-0.00037` to `-0.00276` (wrong sign, up to `6x` wrong magnitude). Normalized peak reconnection rates `peakR/B0^2 = 0.0155–0.0244` remain well below the canonical `~0.1` collisionless rate.

Welch `t`-tests between `ppc = 32` and `ppc = 16` confirm strong `1/ppc` contamination: `t(dEb) = +4.3 to +13.4`, `t(dEki) = -7.3 to -20.1`, `t(dEke) = -13.6 to -74.2`, `t(dBe) = -106.0 to -175.0`, and `t(tfe) = -4.1 to -19.2` for `Lx >= 16`.

### 4.2 Fixed-Time (`t ≈ 66.68`, `ppc = 32`) Comparison Exposes the `pert*(k_y/k_x)` Artifact

| `Lx` (`beta = 0.006`) | `t` | `dEb` | `dEtot` (`%`) | `dEki/|dEb|` | `dEke/|dEb|` | `dflux_range` |
|---:|---:|---:|---:|---:|---:|---:|
| 8 | 66.68 | `-0.000154` | `+2.12e-5` (`13.8%`) | 0.560 | 0.517 | `+0.00553` |
| 16 | 66.68 | `-0.000265` | `+2.12e-5` (`8.0%`) | 0.666 | 0.378 | `+0.00281` |
| 24 | 68.76 | `-0.000311` | `+2.21e-5` (`7.1%`) | 0.735 | 0.304 | `+0.00105` |
| 32 | 65.64 | `-0.000334` | `+2.12e-5` (`6.4%`) | 0.768 | 0.265 | `+0.00024` |

At fixed `t ≈ 66.68`, reconnected flux collapses toward zero (`+0.00553 -> +0.00024`) while `|dEb|` more than doubles and `dEki/|dEb|` climbs to `0.768`: this is Alfvénic/compressional relaxation of the blown-up `B_pert,x = 0.092 (Lx/Ly) B0` seed field into ion motion, not reconnection scaling. Meanwhile `dEtot` stays constant at `+2.12e-5`, independent of `Lx`.

### 4.3 Spectral Shape Analysis: No Hard Nonthermal Power Law (Not Strictly Single-Temperature Maxwellian)

Comparing the terminal `ppc = 32` ensemble-mean differential spectrum `dN/dE = h[b] / dE[b]` for `E >= 0.006` and `h[b] >= 1e-6` against a single Maxwell-Boltzmann tail (`dN/dE ∝ sqrt(E) exp(-E/T)`) and a single power law (`dN/dE ∝ E^-p`) using **both** (i) unweighted log-space OLS (with 32-realization jackknife standard errors) and (ii) **exact bin-integrated weighted `chi^2/dof`** using the 32-seed standard errors (`se[b] = stdev(h_r[b]) / sqrt(32)`, `dof = nbins - 2`):

| Case | Species | `nbins` | `E_max,occ` | OLS Maxw `T_eff ± SE` | OLS Maxw `R^2` | Bin-int Maxw `T_int` | Bin-int Maxw `chi^2/dof` | OLS PL `p ± SE` | OLS PL `R^2` | Bin-int PL `chi^2/dof` |
|---:|:---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | i | 5 | `2.054e-2` | `0.001417 ± 0.000038` | 0.99988 | `0.001355` | 0.58 | `8.05 ± 0.21` | 0.97206 | 882.29 |
| 0 | e | 4 | `1.540e-2` | `0.001035 ± 0.000035` | 0.99657 | `0.001079` | **10.12** | `9.37 ± 0.31` | 0.96413 | 376.42 |
| 1 | i | 5 | `2.054e-2` | `0.001461 ± 0.000019` | 0.99983 | `0.001427` | 1.52 | `7.77 ± 0.10` | 0.96574 | 2540.07 |
| 1 | e | 5 | `2.054e-2` | `0.001261 ± 0.000054` | 0.99995 | `0.001204` | 0.17 | `9.10 ± 0.37` | 0.96948 | 876.41 |
| 2 | i | 5 | `2.738e-2` | `0.001553 ± 0.000014` | 0.99999 | `0.001502` | 0.47 | `7.29 ± 0.06` | 0.96916 | 3768.28 |
| 2 | e | 5 | `2.738e-2` | `0.001369 ± 0.000028` | 0.99989 | `0.001283` | 3.84 | `8.35 ± 0.16` | 0.97225 | 1451.34 |
| 3 | i | 6 | `2.738e-2` | `0.001618 ± 0.000040` | 0.99989 | `0.001582` | 3.12 | `8.32 ± 0.19` | 0.95127 | 8316.85 |
| 3 | e | 5 | `2.738e-2` | `0.001488 ± 0.000016` | 0.99955 | `0.001368` | **16.87** | `7.66 ± 0.08` | 0.97618 | 2622.83 |
| 4 | i | 5 | `2.054e-2` | `0.001424 ± 0.000035` | 0.99987 | `0.001386` | 0.37 | `7.99 ± 0.19` | 0.96655 | 1153.37 |
| 4 | e | 4 | `1.540e-2` | `0.001188 ± 0.000019` | 0.99891 | `0.001105` | 2.41 | `8.19 ± 0.13` | 0.98880 | 211.03 |
| 5 | i | 5 | `2.054e-2` | `0.001504 ± 0.000020` | 0.99998 | `0.001454` | 0.37 | `7.54 ± 0.10` | 0.96852 | 2528.71 |
| 5 | e | 5 | `2.054e-2` | `0.001368 ± 0.000042` | 0.99825 | `0.001222` | 3.01 | `8.40 ± 0.25` | 0.98159 | 601.30 |
| 6 | i | 5 | `2.738e-2` | `0.001586 ± 0.000012` | 0.99997 | `0.001524` | 0.12 | `7.14 ± 0.05` | 0.97061 | 4229.63 |
| 6 | e | 5 | `2.738e-2` | `0.001416 ± 0.000022` | 0.99951 | `0.001315` | 1.88 | `8.07 ± 0.12` | 0.97620 | 1099.36 |
| 7 | i | 6 | `2.738e-2` | `0.001613 ± 0.000041` | 0.99962 | `0.001607` | 3.77 | `8.33 ± 0.20` | 0.94698 | 10429.67 |
| 7 | e | 5 | `2.738e-2` | `0.001494 ± 0.000015` | 0.99981 | `0.001398` | **11.25** | `7.62 ± 0.07` | 0.97357 | 2617.43 |

**No hard nonthermal power law is seen in this archive:** across all 16 strata, bin-integrated single power-law fits are overwhelmingly rejected (`chi^2/dof = 211.03–10429.67`; OLS `R^2 = 0.94698–0.98880`, steep `p = 7.14 ± 0.05` to `9.37 ± 0.31`), the fit window spans only `0.38–0.63` decades up to `E_max,occ = 2.738e-2` (`3.80x` `B0^2/2 = 0.0072`), and local log-log slopes across occupied bins (`E >= 1.3e-3`) steepen monotonically from `-0.95` to `-16.87`.

At the same time, the **archive spectra are not all strictly single-temperature Maxwellians.** Although unweighted log-space OLS yields high `R^2 = 0.99657–0.99999` (dominated by the steep multi-decade exponential drop), the bin-integrated `chi^2/dof` test with the 32-seed errors clearly rejects a single Maxwellian for the `Lx = 32` electrons — **`chi^2/dof = 16.87`** (`chi^2 = 50.61`, `dof = 3`, Case 3, `beta = 0.006`) and **`11.25`** (`chi^2 = 33.75`, `dof = 3`, Case 7, `beta = 0.030`) — as well as Case 0 electrons (`chi^2/dof = 10.12`, `dof = 2`), with moderate excess in Cases 2, 3, 5, and 7 (`1.88–3.84`). A relativistic bin-integrated Maxwell-Jüttner fit does not remove this excess (`chi^2/dof = 18.64` for Case 3 electrons and `12.88` for Case 7 electrons), and adjacent-bin electron slope temperatures rise with energy across the fitted bins:
- Case 3 (`Lx = 32, beta = 0.006`): `T_loc,int = [0.001348, 0.001398, 0.001422, 0.001463]` (midpoint formula: `[0.001381, 0.001447, 0.001490, 0.001554]`).
- Case 7 (`Lx = 32, beta = 0.030`): `T_loc,int = [0.001379, 0.001409, 0.001454, 0.001427]` (midpoint formula: `[0.001412, 0.001458, 0.001523, 0.001518]`, flat within uncertainty in the last bin `h = 1.16e-5 ± 1.19e-6`).

Thus the supported conclusion is that **no hard power law forms in `PC-3172`**, while the `Lx = 32` electron tails exhibit modest but statistically significant positive curvature (consistent with multi-temperature / spatially heterogeneous heating or weak energization, not a single Maxwellian). Consequently, `tail_frame` (`0.000027–0.000130`) is dominated by heated quasi-thermal Harris-sheet particles (plus `1/ppc` self-heating), explaining why nominal `beta = 0.03` shows *higher* `tail_frame` (`+9.2` to `+22.9 sigma`) than `beta = 0.006` despite *smaller* `|dEb|`.

---

## 5. Solver Unit Tests and 23 Controlled Experiments (`data/solve_fixed.cpp.gz`)

### 5.1 Unit Checks
- Relativistic Boris cyclotron 2nd-order convergence: ratios `3.9937`, `3.9984`, `max |dgamma|/gamma = 2.12e-16`.
- `E x B` drift: `u_x = 0.050040` vs target `0.05`.
- Vacuum spectral Maxwell dispersion: phase error `1.08e-14`.
- Exact midpoint Boris work identity: `|w_exact - dE| = 2.71e-18`, `|(w_epar + w_eperp) - dE| = 2.71e-18` (vs pre-rotation `v_-` error `6.55e-6`, `1.86%`). Across all 23 full PIC runs, `max_work_err <= 7.51e-21` and `max_dgamma_split_err <= 7.51e-21`.

### 5.2 Key Controlled Experiments (Selected Summary; Full 23 Runs in `data/controls.json.gz`)

| Control | Description | `t_end` | `dEb` | `dEtot` (`%`) | `dEki/|b|` | `dEke/|b|` | `dflux` | `epar_e%` | `max|E_par|` | `tail_up_e` |
|:---|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `u_b006_p16/32/64` | Uniform, `beta=0.006`, `ppc=16,32,64` | 133.32 | `~1e-7` | `+1.11e-5, +6.95e-6, +3.83e-6` | — | — | `0` | `82–85%` | `2.99, 2.13, 1.67e-3` | `0` |
| `h0_b006_p16/32/64` | Unperturbed Harris (`pert=0`), `ppc=16,32,64` | 66.68 | `-6.68, -5.92, -5.52e-5` | `+4.33, +2.14, +1.06e-5` | — | — | `0.001–0.004` | `21–32%` | `8.87, 6.65, 4.34e-3` | `0` |
| `check_c0` | Case 0 orig (`ppc=32`) | 66.68 | `-1.55e-4` | `+2.09e-5` (`13.5%`) | 0.566 | 0.507 | `+0.00692` | `13.8%` | `5.64e-3` | `0` |
| `c0_orig_p64` | Case 0 orig (`ppc=64`) | 66.68 | `-1.47e-4` | `+1.06e-5` (`7.2%`) | 0.553 | 0.487 | `+0.00435` | `6.2%` | `4.77e-3` | `0` |
| `c0_orig_p128` | Case 0 orig (`ppc=128`) | 66.68 | `-1.50e-4` | `+5.51e-6` (`3.7%`) | 0.550 | 0.470 | `+0.00478` | `3.9%` | `3.75e-3` | `0` |
| `c0_dx0625_p16` | Case 0 `dx=0.0625, dt=0.02, ppc=16` | 66.68 | `-1.66e-4` | `+1.01e-5` (`6.1%`) | 0.567 | 0.437 | `+0.00457` | `4.1%` | `6.98e-3` | `0` |
| `c0_fixj_p32` | Case 0 + `J_z,pert` loaded | 66.68 | `-1.54e-4` | `+2.08e-5` (`13.5%`) | 0.574 | 0.500 | `+0.00773` | `9.8%` | `6.14e-3` | `0` |
| `c0_fixje_p32` | Case 0 + `J_z,pert` + `e=1.0` | 66.68 | `-1.36e-4` | `+1.98e-5` (`14.6%`) | 0.561 | 0.521 | `+0.00520` | `9.7%` | `5.87e-3` | `0` |
| `c0_mi100_p32` | Case 0 `m_i/m_e=100, dt=0.02` | 66.68 | `-1.67e-4` | `+3.43e-5` (`20.5%`) | 0.638 | 0.447 | `+0.00564` | `19.1%` | `7.83e-3` | `0` |
| `c0_long_p32` | Case 0 extended to `t=210` | 210.00 | `-1.65e-4` | `+6.87e-5` (`41.5%`) | 0.563 | 0.759 | `+0.01270` | `14.6%` | `9.67e-3` | `0` |
| `c1_fixbx_p32` | `Lx=16`, `pert_mode=1, e=1, J_z,pert` (seed `2.3x` weaker) | 133.32 | `-1.61e-4` | `+4.30e-5` (`26.7%`) | 0.584 | 0.611 | `+0.01080` | `13.9%` | `9.24e-3` | `0` |
| `c3_fixbx_p16` | `Lx=32`, `pert_mode=1, e=1, J_z,pert` (seed `4.6x` weaker) | 210.00 | `-1.92e-4` | `+1.35e-4` (`70.5%`) | 0.636 | 0.929 | `+0.02138` | `17.4%` | `1.25e-2` | `3.42e-8` |
| `c3_fixj_p16` | `Lx=32`, orig pert + `J_z,pert` | 66.68 | `-3.34e-4` | `+4.27e-5` (`12.8%`) | 0.793 | 0.278 | `+0.00196` | `-28.8%` | `1.06e-2` | `9.96e-8` |
| `c0_Ly16_b006_t200_p32` | `Ly=16`, true `beta_e,mid=0.0038` | 200.00 | `-1.22e-4` | `+3.48e-5` (`28.5%`) | 0.545 | 0.666 | `+0.02147` | `13.2%` | `6.54e-3` | `0` |
| `c0_Ly16_b03_t200_p32` | `Ly=16`, true `beta_e,mid=0.0158` | 200.00 | `-1.20e-4` | `+3.58e-5` (`29.9%`) | 0.559 | 0.663 | `+0.02021` | `11.8%` | `7.59e-3` | `0` |

Five decisive conclusions emerge:
1. **Unperturbed (`pert=0`) noise explains much of the field/drift/noise diagnostics, while `dphi_par_max/T_e,nom` falls far short of `1/ppc` scaling:** `dEtot`, `dEe`, `dBe`, and `jet_e` in `h0_b006` match Case 0 quantitatively and scale cleanly as `1/ppc` (`dEtot`, `dEe`, `dBe`) or `1/sqrt(ppc)` (`jet_e`, `max|E_par|` in `h0_b006`, where `16 -> 64` drops `2.05x`, and second-half `rms_Epar` in Case 0, where `32 -> 128` drops `1.97x`). Electron parallel work `work_epar` falls `3.97x` (`1.086e-5 -> 4.407e-6 -> 2.738e-6`; fraction `epar_e%` falls `13.8% -> 6.2% -> 3.9%`, and `4.1%` at `dx = 0.0625`). **However, we withdraw the earlier statement that `dphi_par/T_e` of about `250–1386` (specifically `255.39` to `1385.81`) is proven to be dominated by `1/ppc` grid noise:** in the Case 0 controls at `ppc = 32, 64, 128` (`check_c0`, `c0_orig_p64`, `c0_orig_p128`), `dphi_par_max / T_e,nom` is **`345.32, 258.46, 255.39`** at the final time (`t = 66.68`, falling only **`1.35x`** from `ppc = 32` to `128`) and **`294.59, 227.50, 176.66`** averaged over the second half of the run (`t >= t_end/2`, falling only **`1.67x`**), whereas a `1/ppc` law requires **`4.00x`** (and `1/sqrt(ppc)` requires `2.00x`). Moreover, the upper value **`1385.81`** (`~1386`) comes from `c3_fixbx_p16` (`Lx = 32, ppc = 16, t = 210`), a single run without a `ppc` scan. Thus the data support a **sizeable noise contribution**, not proven `1/ppc` dominance over this diagnostic. Two definition caveats also apply (`data/solve_fixed.cpp.gz`, lines 327–340): (i) `dphi_par_max` is the maximum peak-to-trough range of `-sum_i E_par(i, j) dx` summed along constant-`y` **`x` grid rows rather than along magnetic field lines**; and (ii) `T_e` is the **nominal** value `T_e,nom = 2.160e-5`, which is **`11.92x`** (`11.9x`) below the actual lobe midplane value `T_e(0) = 2.575e-4` in the `Ly = 8 d_i` (`beta = 0.006`) runs (normalized by `T_e(0)`, the final values are `28.96, 21.68, 21.42` in Case 0 and `116.23` in `c3_fixbx_p16`; second-half averages in Case 0 are `24.71, 19.08, 14.82`).
2. **The `Lx = 32` patch (`pert_mode = 1, fix_e1 = 1`) weakens the whole seed mode by `4.6x`, cutting `|dEb|` by `5.17x` as the response to a weaker seed:** In `data/solve_fixed.cpp.gz` (lines 117–121), switching `Lx = 32` from `pert_mode = 0, e = 1.15` to `pert_mode = 1, e = 1.0` weakens the **entire seed mode** by **`4.60x`** in amplitude (`e * k_y/k_x = 1.15 * 4`), not only `B_pert,x`: `B_pert,x/B0` falls `0.368 -> 0.080`, **`B_y,pert/B0` falls `0.092 -> 0.020`**, initial **`flux_range(0)` falls `0.11187 -> 0.02432` (`0.112 -> 0.024`)**, and initial **seed magnetic energy `dEb_pert` falls `2.590e-4 -> 1.224e-5` (`21.16x`, about `21x`)**. At `Lx = 32, t = 210, ppc = 16`, the single-seed `c3_fixbx_p16` run yields a **comparable** flux change (`+0.02138` vs the 32-seed archive mean `+0.01945`, seed-to-seed standard deviation `0.00225`, range `+0.01532` to `+0.02533`, `7/32` archive seeds `>= +0.02138`, `z = +0.86`) while releasing **`5.17x` less** magnetic energy (`-1.915e-4` vs `-9.897e-4`, change `Delta|dEb| = 7.982e-4`, about `8.0e-4`). This `5.17x` drop in `|dEb|` is **the response to a weaker seed, not the removal of the artificial `B_pert` energy alone**, because the initial seed-energy difference (`2.590e-4 - 1.224e-5 = 2.468e-4`, about `2.5e-4`) covers only **`30.9%` (`~31%`)** of `Delta|dEb|` (`7.982e-4`); with this `4.6x` weaker seed, secular drift rises to `dEtot/|dEb| = 70.5%`. (Because `c3_fixbx_p16` is a single seed, it also does not establish statistically greater reconnected flux.) The same caveat applies at `Lx = 16` (`c1_fixbx_p32`), where `pert_mode = 1, fix_e1 = 1` weakens the whole seed mode by `2.30x` (`B_pert,x: 0.184 -> 0.080 B0`, `B_y,pert: 0.092 -> 0.040 B0`, `flux_range(0): 0.05588 -> 0.02430`, seed energy `7.618e-5 -> 1.440e-5`, `5.29x` smaller): the seed-energy difference (`6.178e-5`) covers `39.2%` of the `t = 66.68` `Delta|dEb|` (`1.575e-4`, cutting `|dEb|` from `2.65e-4` to `1.07e-4`, `dflux +0.00272` vs `+0.00306`, `dEki/|dEb|: 0.667 -> 0.594`) and `21.6%` of the `t = 133.32` `Delta|dEb|` (`2.854e-4`).
3. **True `beta_e <= 0.02` lobes (`Ly = 16`, `beta_e,mid = 0.0038` vs `0.0158`) still produce no power law up to `t = 200`:** Both `c0_Ly16_b006_t200_p32` and `c0_Ly16_b03_t200_p32` develop strong secondary islands (`B_y,m2 = 0.045`, `B_y,m3 = 0.051–0.057`, `dflux = 0.020–0.021`), yet yield nearly identical `dEb`, `dEki/|dEb|`, `dEke/|dEb|`, and single-seed spectra showing no power law (`tail_up_e = 0`). For `E >= 0.006` and `h >= 1e-6`, unweighted Maxwell-Boltzmann `R^2` spans **`0.99705–0.99989`** (min `0.99705` for `beta = 0.03` ions, `nbins = 5`; `beta = 0.03` electrons `0.99811`, `beta = 0.006` ions `0.99968`, electrons `0.99989`; power-law `R^2 = 0.96812–0.98623`, `p = 6.76–9.05`). Under the stricter cut `h >= 1e-5` (dropping `b = 42` for `beta = 0.03` ions and `b = 41` for `beta = 0.03` electrons), Maxwell-Boltzmann `R^2` is **`0.99854–0.99993`** (power-law `R^2 = 0.97995–0.98623`, `p = 6.76–8.32`). Without multi-seed error bars, these single-seed spectra are described as showing no power law rather than as strictly Maxwellian.
4. **Refined resolution (`dx = 0.0625, ppc = 16`) cuts `dEtot` by `4.16x` (`26.4% -> 6.1%`)** and lowers `dEke/|dEb|` from `0.575` to `0.437` while leaving `dEki/|dEb| = 0.567`, with no power law in the high-energy spectrum (single-seed `E >= 0.006`: with `h >= 1e-6`, Maxwell-Boltzmann `R^2 = 0.99729` ions / `0.99743` electrons vs power-law `0.98454` / `0.96679`; with `h >= 1e-5`, `0.99729` ions / `0.99999` electrons on `nbins = 3` vs power-law `0.98454` / `0.99274`).
5. **Anisotropy stays weak:** `T_par/T_perp` remains within `0.955–1.075` across all 23 controls (no firehose/mirror regime reached).

---

## 6. Why `PC-3172` Cannot Resolve the Open Problem (Scope Limits)

Consistent with the verified literature on reconnection heating and nonthermal acceleration:
- **Box size & horizon:** `Lx = 8–32 d_i` and `Ly = 8 d_i` (`Omega_ci t <= 25.2`) are orders of magnitude below the macroscopic plasmoid-chain regime needed for extended power-law tails (Sironi & Spitkovsky 2014; Guo et al. 2014; Werner et al. 2016, 2018; Ball et al. 2018; Petropoulou & Sironi 2018; Arnold et al. 2021; Guo et al. 2024).
- **Magnetization & guide field:** Sub-relativistic `sigma_i = 0.0144`, `sigma_e = 0.36`, `B_g/B_0 = 0.25` produce bulk/thermal heating scaling with `m_i V_A^2` (Phan et al. 2013, 2014; Shay et al. 2014; Haggerty et al. 2015) rather than hard power laws (Werner et al. 2018; Ball et al. 2018).
- **Dimensionality & transport:** 2D (`nz = 1`) lacks 3D turbulent cross-field transport and electron mixing (Dahlin et al. 2014, 2017; Li et al. 2019; Comisso & Sironi 2018; Kilian et al. 2020; Zhang et al. 2021).
- **Missing `S` and kinetic-cavity physics:** Collisionless PIC (`eta = 0` formally, numerical collisionality `O(1/ppc)`) does not vary the Lundquist number `S`, and `dx/lambda_De = 12–27` plus `O(1/ppc)` noise obscure genuine `beta_e <= 0.02` parallel-potential cavities and double layers that also lie beyond fluid-hybrid models (Yin et al. 2024; Seo et al. 2024; Ji et al. 2022).
- **Full `PC-003172` remains open.** A genuine test requires a Maxwell-Jüttner force-free or well-separated Harris sheet (`Ly >> delta`, true `beta_e <= 0.02`), fixed-amplitude perturbation with `J_z,pert`, charge-conserving current deposition (Esirkepov/Villasenor-Buneman) resolving `lambda_De`, `m_i/m_e >= 100–400`, `L/d_i >= 200–1000` in 3D, and a separate controlled resistive-MHD/hybrid Lundquist-number scan.

---

## 7. Verified References

All references below were verified directly via the Crossref REST API:

1. H. Ji, W. Daughton, J. Jara-Almonte et al. (2022), *Magnetic reconnection in the era of exascale computing and multiscale experiments*, Nat. Rev. Phys. **4**, 263–282. https://doi.org/10.1038/s42254-021-00419-x
2. L. Sironi and A. Spitkovsky (2014), *Relativistic Reconnection: An Efficient Source of Non-Thermal Particles*, ApJ **783**, L21. https://doi.org/10.1088/2041-8205/783/1/L21
3. F. Guo, H. Li, W. Daughton, and Y.-H. Liu (2014), *Formation of Hard Power Laws in the Energetic Particle Spectra Resulting from Relativistic Magnetic Reconnection*, Phys. Rev. Lett. **113**, 155005. https://doi.org/10.1103/PhysRevLett.113.155005
4. G. R. Werner, D. A. Uzdensky, B. Cerutti et al. (2016), *The Extent of Power-Law Energy Spectra in Collisionless Relativistic Magnetic Reconnection in Pair Plasmas*, ApJL **816**, L8. https://doi.org/10.3847/2041-8205/816/1/L8
5. G. R. Werner, D. A. Uzdensky, M. C. Begelman et al. (2018), *Non-thermal particle acceleration in collisionless relativistic electron–proton reconnection*, MNRAS **473**, 4840–4861. https://doi.org/10.1093/mnras/stx2530
6. D. Ball, L. Sironi, and F. Özel (2018), *Electron and Proton Acceleration in Trans-relativistic Magnetic Reconnection: Dependence on Plasma Beta and Magnetization*, ApJ **862**, 80. https://doi.org/10.3847/1538-4357/aac820
7. M. Petropoulou and L. Sironi (2018), *The steady growth of the high-energy spectral cut-off in relativistic magnetic reconnection*, MNRAS **481**, 5687–5701. https://doi.org/10.1093/mnras/sty2702
8. J. T. Dahlin, J. F. Drake, and M. Swisdak (2014), *The mechanisms of electron heating and acceleration during magnetic reconnection*, Phys. Plasmas **21**, 092304. https://doi.org/10.1063/1.4894484
9. J. T. Dahlin, J. F. Drake, and M. Swisdak (2017), *The role of three-dimensional transport in driving enhanced electron acceleration during magnetic reconnection*, Phys. Plasmas **24**, 092110. https://doi.org/10.1063/1.4986211
10. X. Li, F. Guo, H. Li et al. (2019), *Formation of Power-law Electron Energy Spectra in Three-dimensional Low-beta Magnetic Reconnection*, ApJ **884**, 118. https://doi.org/10.3847/1538-4357/ab4268
11. F. Guo, Y.-H. Liu, S. Zenitani, and M. Hoshino (2024), *Magnetic Reconnection and Associated Particle Acceleration in High-Energy Astrophysics*, Space Sci. Rev. **220**, 43. https://doi.org/10.1007/s11214-024-01073-2
12. H. Arnold, J. F. Drake, M. Swisdak et al. (2021), *Electron Acceleration during Macroscale Magnetic Reconnection*, Phys. Rev. Lett. **126**, 135101. https://doi.org/10.1103/PhysRevLett.126.135101
13. M. A. Shay, C. C. Haggerty, T. D. Phan et al. (2014), *Electron heating during magnetic reconnection: A simulation scaling study*, Phys. Plasmas **21**, 122902. https://doi.org/10.1063/1.4904203
14. C. C. Haggerty, M. A. Shay, J. F. Drake et al. (2015), *The competition of electron and ion heating during magnetic reconnection*, Geophys. Res. Lett. **42**, 9657–9665. https://doi.org/10.1002/2015gl065961
15. T. D. Phan, M. A. Shay, J. T. Gosling, and M. Fujimoto (2013), *Electron bulk heating in magnetic reconnection at Earth's magnetopause: Dependence on the inflow Alfvén speed and magnetic shear*, Geophys. Res. Lett. **40**, 4475–4480. https://doi.org/10.1002/grl.50917
16. T. D. Phan, J. F. Drake, M. A. Shay, and J. T. Gosling (2014), *Ion bulk heating in magnetic reconnection exhausts at Earth's magnetopause: Dependence on the inflow Alfvén speed and magnetic shear angle*, Geophys. Res. Lett. **41**, 7002–7010. https://doi.org/10.1002/2014gl061547
17. L. Comisso and L. Sironi (2018), *Particle Acceleration in Relativistic Plasma Turbulence*, Phys. Rev. Lett. **121**, 255101. https://doi.org/10.1103/PhysRevLett.121.255101
18. P. Kilian, X. Li, F. Guo, and H. Li (2020), *Exploring the Acceleration Mechanisms for Particle Injection and Power-law Formation during Transrelativistic Magnetic Reconnection*, ApJ **899**, 151. https://doi.org/10.3847/1538-4357/aba1e9
19. H. Zhang, L. Sironi, and D. Giannios (2021), *Fast Particle Acceleration in Three-dimensional Relativistic Reconnection*, ApJ **922**, 261. https://doi.org/10.3847/1538-4357/ac2e08
20. Z. Yin, J. F. Drake, and M. Swisdak (2024), *A computational model for ion and electron energization during macroscale magnetic reconnection*, Phys. Plasmas **31**, 062901. https://doi.org/10.1063/5.0199679
21. J. Seo, F. Guo, X. Li, and H. Li (2024), *Proton Acceleration in Low-beta Magnetic Reconnection with Energetic Particle Feedback*, ApJ **977**, 146. https://doi.org/10.3847/1538-4357/ad8e64
22. A. B. Langdon (1970), *Effects of the spatial grid in simulation plasmas*, J. Comput. Phys. **6**, 247–267. https://doi.org/10.1016/0021-9991(70)90024-0
