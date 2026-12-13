# REFEREE_R1.md — Blind CLEAN_ROOM Audit of `alien_wd_water_accretion` (Lead #33)

**Target Commit Audited:** `0bbc640647e78e80420daa78816e17e9c818163e` (`HEAD`)
**Pre-Registration Commit:** `2130610dcbffc2bfdd19ee7aff2e07a83867ae40`
**Audit Date (UTC):** 2026-12-13T19:27:00Z
**VERDICT: MINOR REVISION**

---

## 1. Executive Summary

The pipeline, pre-registration discipline, 4,500-trial null/injection calibration, fresh-clone reproducibility, PEWDD `-1` upper-limit sentinel fix, core Koester/stoichiometric calculations, and the `Model C` DB `F_O_ex` vs `log10(tau_Fe)` correlation (`rho = +0.595, p = 3.32e-4`) are all independently verified and technically strong. The authors also deserve credit for an unusually honest `GRIEF.md` that caught the PEWDD `-1` sentinel bug and retracted a naive "widespread water population" claim.

However, this audit uncovered **one concrete factual error in `GRIEF.md`**, **one major undisclosed diffusion-table sensitivity in DBs (Koester 2020 vs PEWDD/MWDD)**, and **two concrete code bugs** (CO mass-balance denominator omission and PEWDD `Sinking_time_*` seconds-vs-years unit mismatch) that must be fixed and covered by pytest regression tests before final acceptance.

---

## 2. Audit Checklist Verification

### 2.1 Git Pre-Registration Ordering & Raw Data Hashes — **PASS**
- `2130610dcbffc2bfdd19ee7aff2e07a83867ae40` (`2026-12-13 14:19:40 -0500`) committed `FREEZE.md`, `ASSUMPTIONS.md`, `src/`, `tests/`, and `results/null_injection_4500.json` strictly before `0bbc640647e78e80420daa78816e17e9c818163e` (`2026-12-13 14:23:31 -0500`).
- All 6 SHA-256 hashes in `FREEZE.md:10-15` match `data/raw/PEWDD_Feb2026.csv` and `data/raw/koester2020/*.txt` byte-for-byte.
- All 4,500-trial calibration statistics quoted in `FREEZE.md:34-44` and `STATUS.md:10-13` match `results/null_injection_4500.json`.

### 2.2 Pytest Suite & Fresh-Clone Reproducibility — **PASS**
- `pytest -v` passes **7/7** (`0.66s`) in a clean fresh clone (`/tmp/referee_clone_wd_audit`).
- Running `python -m src.run_unblinded` and `python -m src.grief_checks` in the fresh clone (peak RSS `75.2 MB`, well below `0.35 GB`) reproduces `results/unblinded_results.json` and `results/grief_checks.json` to `< 1.5e-14` relative error (exact to 14–15 significant digits; IEEE 754 ULP rounding only).

### 2.3 PEWDD `-1` Sentinel Handling & `N = 47` Clean Sample Provenance — **PASS**
- Independent scan of raw `data/raw/PEWDD_Feb2026.csv`:
  - `102` rows have numeric `O, Mg, Si, Fe`, `T_eff`, `logg`, and `atmosphere in {"H", "He"}`.
  - Filtering `e < 0` (`src/pewdd_loader.py:103,121`) removes `38` rows with `-1` upper-limit sentinels (`32` on O, `12` on Fe, `14` on Si, `3` on Mg), leaving `64` clean rows.
  - Abundance-blind deduplication by `Gaia_designation` (`src/pewdd_loader.py:168-186`) yields **`N = 47` unique stars** (`14` Hot DAs, `1` Cool DA, `32` DBs), with `0` missing `Gaia_designation` entries, `0` duplicate star names, and only `2` hot DAs (`WD0842+572`, `WD0145+234`) using the `0.15 dex` imputed error fallback.
  - `infrared_excess` in PEWDD only records positive detections (`disc`, `disc?`, `gas`) and blanks (`''`), explaining `n_db_ir_yes = 10, n_db_ir_no = 0` (`results/unblinded_results.json:140-141`).

### 2.4 Core Stoichiometry, Koester Timescales, Model C, & Sensitivity Checks — **PASS WITH REQUIRED REVISIONS**
- Independently recomputed baseline steady-state numbers (`q_Fe = 1.0`, Koester `ov=1.0` + Koester 2013 hot-DA extension):
  - `WD 1647+375` (`Sahu 2025`, `H`, `22,040 K`, `logg = 7.88`, `DA_logtaudiff_2013.txt`): `tau_O/tau_Fe = 0.8374`, `F_O_ex_ss = 0.8714`, `f_H2O_ss = 75.4%`, `Z_O = +5.25σ`, `log BF = +17.19`.
  - `GD 61` (`Farihi 2013`, `He`, `17,280 K`, `logg = 8.20`, `DB_diff_ov1.0.txt`): `tau_O/tau_Fe = 2.4094`, `F_O_ex_ss = 0.2987`, `f_H2O_ss = 17.0%`, `phi_min = 1.664 tau_Fe`.
  - `WD 1425+540` (`Xu 2017 Model 1`, `He`, `14,490 K`, `logg = 7.95`, `DB_diff_ov1.0.txt`): `tau_O/tau_Fe = 2.3212`, `F_O_ex_ss = 0.7822`, `f_H2O_ss = 58.8%`, `phi_min = 4.104 tau_Fe`.
- DB-only (`N = 32`, Koester 2020 `ov=1.0`, `q_Fe = 1.0`) gives `ln BF_10 = -0.122`.
- Model C DB correlation `Spearman(F_O_ex_ss, log10_tau_Fe) = +0.5946, p = 3.32e-4` is verified and survives `ov=0.0` (`+0.5862, p = 4.23e-4`), `q_Fe = 0.25` (`+0.6320, p = 1.04e-4`), and PEWDD/MWDD timescales (`N = 19` DBs: `+0.6632, p = 1.97e-3`).
- Combined `GALEX 1931+0117` (`Melis 2011` swap) + adversarial O-error inflation:
  - `Melis 2011` + `+0.10 dex`: `ln BF_10 = +8.373` (`> 5.0`, **survives**, anchored by `WD 1647+375`).
  - `Melis 2011` + `+0.15 dex`: `ln BF_10 = +4.749` (drops just below the pre-registered `+5.0` threshold).

---

## 3. Required Revisions (Must Fix Before Acceptance)

### R1 (CRITICAL — Factual Error & Major Undisclosed Diffusion-Table Dependence): `GRIEF.md:38`
- **Issue:** `GRIEF.md:38` states:
  > *"However, even using `WD 1647+375`'s own PEWDD literature-tabulated sinking times (`pewdd_tabulated_tau_subset`, `N = 23`), Model B still gives `ln BF_10 = +6.70`"*
- **Audit Proof:** In `data/raw/PEWDD_Feb2026.csv`, `WD 1647+375` (`Sahu 2025`) has **empty** `Sinking_time_O/Mg/Si/Fe` fields (`''`) and is **NOT in `pewdd_tabulated_tau_subset` (`N = 23`: 4 DAs + 19 DBs)**.
- **Scientific Impact:** On those exact `N = 23` stars (and `N = 19` DBs):
  - Under **Koester (2020) `ov=1.0`**, median DB `tau_O / tau_Fe = 2.371` (`[2.315, 3.037]`) $\implies$ `ln BF_10 = -0.364` (all 23) and `+0.282` (19 DBs).
  - Under **PEWDD/MWDD literature-tabulated timescales**, median DB `tau_O / tau_Fe = 1.574` (`[1.115, 2.692]`) $\implies$ **`ln BF_10 = +6.695` (all 23)** and **`+8.477` (19 DBs)** (driven by `GALEXJ2339` `log BF = +5.19`, `SDSS J0956+5912` `+2.08`, `SDSS J1242+5226` `+1.72`, `SDSS J1248+1005` `+1.66`, `GD 378` `+1.61`, `Gaia J0218+3625` `+1.58`).
- **Required Fix:**
  1. Correct `GRIEF.md:38` to remove the false claim that `WD 1647+375` is in `pewdd_tabulated_tau_subset`.
  2. Explicitly disclose in `GRIEF.md` and `STATUS.md` that the DB-only null (`ln BF_10 = -0.12` under Koester 2020) is **sensitive to diffusion-timescale physics**: on the 19 DBs with literature-tabulated (predominantly MWDD/Dufour/Heinonen) timescales, smaller `tau_O / tau_Fe` (`~1.57` vs Koester `~2.37`) flips the DB-only Bayes factor from `+0.28` to `+8.48` (even while the DB `F_O_ex` vs `log10(tau_Fe)` trend persists at `rho = +0.663, p = 1.97e-3`).

### R2 (Code Bug — CO Mass Balance): `src/model_a_stoichiometry.py:93-107`
- **Issue:** When `include_c_as_co=True`, `o_rock` adds `1.0 * flux_ratios["C"]` (so `m_o_rock` includes the O mass bound in CO), but `m_metals` (`src/model_a_stoichiometry.py:100-103`) only sums `("Mg", "Si", "Fe", "Ca", "Al")` and **omits Carbon's mass** (`flux_ratios["C"] * ATOMIC_MASS["C"]`) from the denominator `m_h2o + m_rock` (same omission in MC loop at `src/model_a_stoichiometry.py:240-253`).
- **Quantitative Impact:**
  - `WD 1425+540 (Xu 2017 Model 1)`: `f_H2O_ss_FeO_minus_CO` is overestimated as `45.9%` (`0.4587`) instead of **`42.0%`** (`0.4201`, `+3.86` pp).
  - `WD 1647+375 (Sahu 2025)` (which also has detected `C = -5.18 ± 0.21`): deducting CO drops `f_H2O_ss` from `75.4%` (`F_O_ex = 0.871`) to `61.8%` (buggy code) vs **`56.2%`** (with C mass in denominator, `F_O_ex = 0.702`, `+5.58` pp).
- **Required Fix:** Include `flux_ratios["C"] * ATOMIC_MASS["C"]` in the non-$\rm H_2O$ mass denominator whenever `include_c_as_co=True` (in both `compute_oxide_budget` and `evaluate_model_a_star`), add a permanent pytest regression test in `tests/test_pipeline.py`, and update the `WD 1425+540` minus-CO number (`42.0%`) in `results/unblinded_results.json`, `GRIEF.md:35`, and `STATUS.md:29`.

### R3 (Code Bug — PEWDD `Sinking_time_*` Unit Mismatch): `src/pewdd_loader.py:37,135` & `src/model_b_hierarchical.py:240,315`
- **Issue:** `PEWDD_Feb2026.csv` stores `Sinking_time_*` in **seconds** (e.g., `GD 61` `Sinking_time_Fe = 2698174800000` s $\implies \log_{10}(\tau/\text{s}) = 12.431$, vs Koester $\log_{10}(\tau/\text{yr}) = 5.033$). `src/pewdd_loader.py:135` takes `math.log10(t_val)` without converting seconds to years, contradicting its docstring `log10(tau / yr)` (`src/pewdd_loader.py:37`) and biasing `ModelAStarResult.log10_tau_fe` by `+7.499 dex` when `use_pewdd_tau=True`. (Ratio-only quantities in Model A and Model B are unaffected, and `src/model_b_hierarchical.py:240,315` used `wd.log10_tau["Fe"]` rather than `wd.pewdd_log10_tau["Fe"]`.)
- **Required Fix:** Convert `Sinking_time_*` from seconds to years (`t_val / 31557600.0`) in `src/pewdd_loader.py:135`, use the active `log10_tau["Fe"]` in `src/model_b_hierarchical.py:240,315` when `use_pewdd_tau=True`, and add a pytest unit test verifying `GD 61`'s `pewdd_log10_tau["Fe"]` is in `~4.9–5.1` (`log10(yr)`), not `~12.4`.

### R4 (Disclosure & Completeness): `STATUS.md` & `GRIEF.md`
- Explicitly note in `STATUS.md` that the pre-registered `strict_koester2020_in_grid` gate (`FREEZE.md:39`) returned `ln BF_10 = -0.68` (`< 5.0`) because it excludes all 7 `Teff > 20,000 K` hot DAs (including `WD 1647+375`), motivating the narrowed two-component conclusion.
- Add the combined `GALEX 1931+0117 (Melis 2011)` + `+0.10 dex` (`ln BF_10 = +8.37`) and `+0.15 dex` (`ln BF_10 = +4.75`) O-error inflation checks to `src/grief_checks.py` and `GRIEF.md`.

---

## 4. Verdict

**VERDICT: MINOR REVISION** — Fix R1–R4, add regression tests for R2 and R3, re-run `src/run_unblinded.py` and `src/grief_checks.py`, verify fresh-clone reproducibility, and resubmit for quick R2 sign-off.
