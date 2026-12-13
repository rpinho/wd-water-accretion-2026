# STATUS.md — `alien_wd_water_accretion` (Lead #33)

**Last Updated (UTC):** 2026-12-13T19:31:00Z
**Status:** COMPLETE (R1 Minor Revisions Fixed) — Frozen, calibrated (4,500 synthetic trials), unblinded, GRIEF-audited, R1 referee fixes (R1–R4) applied with permanent regression tests, and verified for fresh-clone reproducibility.

---

## Key Milestones
- **Pre-Unblinding FREEZE Commit:** `2130610dcbffc2bfdd19ee7aff2e07a83867ae40` (`FREEZE.md` untouched during R1 revision)
- **Synthetic Calibration Suite (`results/null_injection_4500.json`):** 4,500 trials (3,000 dry steady/async nulls + 1,500 wet+async injections) executed on M4 in 396.0s.
  - Model A (naive steady-state): 21.6%–99.2% FPR under dry declining-phase settling (disqualified as standalone population test).
  - Model B (hierarchical Bayesian marginalizing $\phi = t_{\rm dec}/\tau_{\rm Fe}$): **0/3,000 (0.000) FPR** at $\ln \mathcal{B}_{10} > 5.0$ (99th percentile under extreme dry async = `+1.34`), **100.0% TPR** on strong wet+async injection (median $\ln \mathcal{B}_{10} = +38.50$).
  - Model C (Hot DA vs DB cross-check): **0.1%–0.7% FPR** on Hot DA $N(Z_{\rm O} > 2) \ge 3$ across all 3,000 dry nulls.
- **Pytest Regression Suite (`tests/test_pipeline.py`):** **9/9 PASSED** (permanent regressions for Koester 2020 velocity-vs-timescale parsing, PEWDD `-1` upper-limit sentinel exclusion, R2 CO mass-balance denominator, and R3 PEWDD `Sinking_time_*` seconds-to-years conversion).

## Headline Unblinded Results (`N = 47` Clean Unique PEWDD Detections: 14 Hot DA, 1 Cool DA, 32 DB)
- **Model B (Primary Confirmatory, `q_Fe = 1.0`, Koester 2020 `ov=1.0` + Koester 2013 hot-DA extension):**
  - Full sample (`N = 47`): **`ln BF_10 = +24.97`**, `pi_wet = 0.259` (68% CI `[0.142, 0.350]`).
  - Survives `ov=0.0` (`+24.72`), `q_Fe = 1.5` (`+18.49`), `Melis 2011` swap for `GALEX 1931+0117` (`+14.12`), `+0.10 dex` O-error inflation (`+10.83`), combined `Melis 2011 + 0.10 dex` (`+8.37`), and `+0.15 dex` (`+5.54`; combined `Melis 2011 + 0.15 dex` drops to `+4.75`, just below `+5.0`).
  - **Pre-registered `strict_koester2020_in_grid` gate (`N = 40`, excluding all 7 `Teff > 20,000 K` hot DAs including `WD 1647+375`):** **`ln BF_10 = -0.68`** (`< 5.0`), motivating the narrowed two-component conclusion below.
  - **Subgroup, Jackknife & Diffusion-Table Dependence:**
    - **Hot DAs only (`N = 14`):** **`ln BF_10 = +24.80`** (anchored by `WD 1647+375`, `Teff = 22,040 K`, `f_H2O = 75.4%` [`56.2%` minus CO], `Z = +5.25σ`, `log BF = +17.19`, immune to declining-phase settling).
    - **DBs only (`N = 32`, Koester 2020 `ov=1.0`):** **`ln BF_10 = -0.12`** (`q_Fe = 1.0`) / `+4.41` (`q_Fe = 0.25`), `0` stars with `P_wet > 0.9`.
    - **Full minus top 2 Hot DAs (`N = 45`, Koester 2020):** **`ln BF_10 = -1.12`** (`q_Fe = 1.0`).
    - **Koester (2020) vs PEWDD/MWDD DB Diffusion-Table Sensitivity (`N = 23` subset with literature-tabulated `Sinking_time_*`: 4 DAs + 19 DBs; does NOT contain `WD 1647+375`):** Under Koester `ov=1.0` (median DB `tau_O/tau_Fe = 2.371`), `ln BF_10 = -0.36` (all 23) / `+0.28` (19 DBs). Under PEWDD/MWDD tabulated timescales (median DB `tau_O/tau_Fe = 1.574`), **`ln BF_10 = +6.63` (all 23) / `+8.48` (19 DBs)**, demonstrating that DB population inference is sensitive to diffusion-timescale physics!
- **Model C (DA vs DB & Sinking-Timescale Cross-Check):**
  - `median F_O_ex (DB) = +0.169` vs `median F_O_ex (Hot DA) = -0.024` (`Delta = +0.193`, `p_perm = 0.104`).
  - Within DBs: **`Spearman(F_O_ex_ss, log10_tau_Fe) = +0.595`, `p = 3.32e-4`** (`N = 32`, Koester 2020) and **`+0.663`, `p = 1.97e-3`** (`N = 19`, PEWDD/MWDD); `Spearman(log[Fe/He], T_eff) = +0.398` (`p = 0.024`) while `Spearman(log[O/He], T_eff) = +0.123` (`p = 0.502`); `Spearman(F_O_ex_ss, [Fe/Mg]_ss) = -0.293` (`p = 0.104`, matching the `-0.28` dry-async simulation slope).
- **Positive Controls:**
  - `GD 61` (`Farihi 2013`, DB): `F_O_ex_ss = 0.299`, `f_H2O = 17.0%` (`[0%, 31.1%]`), `Z = +0.89σ`, erased by `phi_min = 1.66 tau_Fe` (requires external IR-disk evidence of ongoing accretion).
  - `WD 1425+540` (`Xu 2017 Model 1`, DB): `F_O_ex_ss = 0.782`, `f_H2O = 58.8%` (`[33.1%, 73.1%]`, **`42.0%`** after deducting CO with carbon mass in denominator), `Z = +2.22σ`, requires `phi_min = 4.10 tau_Fe`.

## Scientific Conclusion
**Two-component resolution with diffusion-model caveat:** Pure dry asynchronous settling across all polluted WDs is falsified (`ln BF_10 = +14.12` to `+24.97`; `+8.37` under combined `Melis 2011 + 0.10 dex` O-error inflation) by rare, genuine volatile-rich outer-system bodies in hot radiative DAs immune to differential settling (anchored by `WD 1647+375`, plus Kuiper-belt DB `WD 1425+540`). Conversely, under Koester (2020), the **DB population (`N = 32`) shows no excess over dry asynchronous declining-phase settling (`ln BF_10 = -0.12`; `strict_koester2020_in_grid` `N = 40` gives `-0.68`)** and exhibits a `3.6σ` `F_O_ex` vs `log10(tau_Fe)` correlation (`rho = +0.595, p = 3.32e-4`) driven by Fe depletion in longer-`tau_Fe` DBs — though substituting PEWDD/MWDD tabulated DB timescales (`tau_O/tau_Fe ~ 1.57` vs Koester `~2.37`) flips the 19-DB Bayes factor from `+0.28` to `+8.48` while preserving the `F_O_ex` vs `log10(tau_Fe)` trend (`rho = +0.663, p = 1.97e-3`).
