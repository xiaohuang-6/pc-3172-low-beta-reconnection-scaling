# PC-003172: Low-Beta Reconnection PIC Audit, Solver Fixes, and Nonthermal-Tail Assessment

Partial, machine-verified audit, patched-solver verification, and negative nonthermal-tail finding for Physics Commons problem **`PC-003172`** (*Scaling of nonthermal particle acceleration and energy partition to macroscopic, very-low-beta reconnection*).

## Headline Findings

1. **Shared solver lineage disclosed:** `data/solve.cpp.gz` (`10,803` bytes raw, `md5 = 09cf10e29988011193c770e57b33f8a9`) is byte-identical to sibling issues `PC-8963` (`#7317`), `PC-755` (`#7336`), `PC-4227` (`#7345`), and `PC-4850`.
2. **Complete 512-run archive verified:** 4 shards, **512/512 complete**, `failed = 0`, 16,896 snapshots, zero `NaN`/`Inf`, `max_gauss = 1.318989e-18`, `max_divB = 3.386435e-17`, `max_etot_resid = 3.740000e-11`, `max_random_resid = 1.000000e-11`, `max_dP = 5.847272e-06`, `max_eb0_analytic_err = 2.343617e-12`, spectrum density sums in `[1.728552, 1.729700]` vs analytic `1.729186`.
3. **Nominal `beta_e <= 0.02` is never attained in the box:** Because `Ly = 8 d_i` and `delta = 0.65 d_i` give `1/(k_y delta) = 1.9588`, even the lobe midplane (`y = 0`) has `beta_e(0) = 0.044654` (`14.88x` nominal `0.003`) and `0.057648` (`3.84x` nominal `0.015`), and `98.38%` of initial thermal energy (`beta = 0.006`) sits in the Harris sheets.
4. **Seed perturbation `pert*(k_y/k_x)` and `e = 1.15` dominate the apparent `Lx` scaling:** Effective `pert_x/B0 = {0.092, 0.184, 0.276, 0.368}` grows `4x` (`dEb_pert`: `8.5x`, reaching `26.6%` of `|dEb|` at `Lx = 32`). Fixing constant `B_pert,x = 0.08 B0`, `e = 1`, and `J_z,pert = (curl B_pert)_z` (`data/solve_fixed.cpp.gz`) cuts `Lx = 32` `|dEb|` by **`5.17x`** (`-9.897e-4 -> -1.915e-4`) while producing a **comparable** flux change (single-seed `+0.02138` vs 32-seed archive mean `+0.01945`, seed-to-seed SD `0.00225`, `z = +0.86`, `7/32` archive seeds `>= +0.02138`).
5. **No hard nonthermal power law forms (and spectra are not strictly single-temperature Maxwellians):** Above `E >= 0.006` (`h >= 1e-6`), bin-integrated power-law fits are rejected (`chi^2/dof = 211–10430`; unweighted OLS `R^2 = 0.94698–0.98880`, steep `p = 7.14 ± 0.05` to `9.37 ± 0.31`, spanning only `0.38–0.63` decades up to `2.738e-2 = 3.80 B0^2/2`). Although unweighted Maxwell-Boltzmann OLS gives `R^2 = 0.99657–0.99999`, exact bin-integrated fits using the 32-seed errors reject a single Maxwellian for `Lx = 32` electrons (`chi^2/dof = 16.87` at `beta = 0.006` and `11.25` at `beta = 0.030`, and `10.12` for Case 0 electrons; Maxwell-Jüttner gives `18.64` and `12.88`), and their local slope temperature rises with energy. In `Ly = 16` controls reaching true `beta_e,mid = 0.0038 / 0.0158` at `t = 200` (with strong secondary islands), single-seed spectra show no power law (`tail_up_e = 0`; Maxwell-Boltzmann `R^2 = 0.99705–0.99989` at `h >= 1e-6`, min `0.99705` for `beta = 0.03` ions, and `0.99854–0.99993` under `h >= 1e-5`) rather than being strictly Maxwellian.
6. **Non-Jüttner breathing, `1/ppc` self-heating, and exact Boris work:** Gaussian-4-velocity draws create a `7.5%` sheet-center electron pressure deficit (`<dp_yy> = -8.132e-5`) driving 1D sheet breathing (`dEb = -7.53e-5` at `pert = 0`). Secular `dEtot/|dEb|` is `14.6–26.6%` (`ppc = 16`) and `7.4–14.1%` (`ppc = 32`), `JdotE_e` has the wrong sign and up to `6x` wrong magnitude, and `work_epar` drops `13.8% -> 6.2% -> 3.9%` across `ppc = 32, 64, 128`. The patched solver implements the exact midpoint Boris work identity (`max_work_err <= 7.51e-21`, eliminating the `+32.6%` pre-rotation `v_-` electron bias).

Full `PC-003172` remains open. See [proof.md](proof.md) for full derivations, tables, scope limits, and Crossref-verified references.

## Reproduction

Pure Python 3 standard library only:

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Verified byte-identical across two consecutive runs with **14/14 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `a583d8eb97e4135a1ef62d0713d3f8d232085403e1da54d559275cde08337756`

## Repository Contents

- `proof.md` — full audit, defects, fixes, 16-stratum & fixed-time tables, spectral fits, 23 controlled runs, scope limits, and 22 Crossref-verified citations
- `verify.py` / `verify.sh` — pure-stdlib verifier and 14/14 fail-closed tamper suite
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 sh verify.sh`
- `summary.json` — machine-readable verified summary cross-checked by `verify.py`
- `log.md` — concise audit and verification log
- `manifest.json` — SHA-256 and byte sizes of all tracked files
- `data/` — losslessly compressed (`gzip -9 -n`) `problem.json.gz`, `solve.cpp.gz`, `solve_fixed.cpp.gz`, `results_0.json.gz`–`results_3.json.gz`, `controls.json.gz` (23 runs), and `data/manifest.json` (`10,133,097` bytes gz / `31,354,809` bytes raw)
