# REFEREE_R2.md — Blind CLEAN_ROOM R2 Sign-Off of `alien_wd_water_accretion` (Lead #33)

**Target Commit Audited:** `81c2bcd69d8d1aacc3481c86663abf4274c1dc1d` (`HEAD`)
**Pre-Registration Commit:** `2130610dcbffc2bfdd19ee7aff2e07a83867ae40` (`FREEZE.md` untouched during R1 revision)
**Audit Date (UTC):** 2026-12-13T19:33:00Z
**VERDICT: ACCEPT**

---

## R2 Verification Summary

All four required revisions from `REFEREE_R1.md` have been independently verified against `81c2bcd6`:

1. **R1 (Koester vs PEWDD/MWDD DB Sensitivity & Attribution) — VERIFIED:**
   - `GRIEF.md:28-35` and `STATUS.md:25,34` remove the erroneous `WD 1647+375` attribution (`contains_WD1647 = false`; `N = 23`: 4 DAs + 19 DBs) and accurately report the Koester 2020 `ov=1.0` vs PEWDD/MWDD DB sensitivity (`ln BF_10 = +0.28` vs `+8.48` on the 19 DBs; median `tau_O/tau_Fe = 2.371` vs `1.574`; `Spearman(F_O_ex_ss, log10_tau_Fe) = +0.663, p = 1.97e-3`).
2. **R2 (CO Mass-Balance Denominator) — VERIFIED:**
   - `src/model_a_stoichiometry.py:104-105,245` includes `flux_ratios["C"] * ATOMIC_MASS["C"]` in both deterministic and Monte Carlo denominators when `include_c_as_co=True`.
   - `WD 1425+540` minus-CO `f_H2O = 42.0%` (`0.4201`) and `WD 1647+375` minus-CO `f_H2O = 56.2%` (`0.5618`) match independent recomputation, guarded by `tests/test_pipeline.py::test_co_mass_balance_denominator_regression`.
3. **R3 (PEWDD `Sinking_time_*` Seconds-to-Years Conversion) — VERIFIED:**
   - `src/pewdd_loader.py:20,137` converts `Sinking_time_*` from seconds to Julian years (`/ 31557600.0`), and `src/model_b_hierarchical.py:219-223,247,323` uses `_active_log10_tau_fe(wd, use_pewdd_tau)`.
   - Guarded by `tests/test_pipeline.py::test_pewdd_sinking_time_seconds_to_years_regression` (`GD 61` `log10(tau_Fe/yr) in (4.8, 5.2)`).
4. **R4 (Disclosures & Combined Sensitivity) — VERIFIED:**
   - `GRIEF.md:15,24-25`, `STATUS.md:19-20`, and `src/grief_checks.py` explicitly disclose `strict_koester2020_in_grid` (`ln BF_10 = -0.68`) and combined `Melis 2011 + sigma_O` inflation (`+0.10 dex` -> `+8.37`; `+0.15 dex` -> `+4.75`).
5. **Fresh-Clone Reproducibility & Test Suite — VERIFIED:**
   - `pytest -v` passes **9/9** (`0.69s`) in a clean fresh clone of `81c2bcd6`.
   - `python -m src.run_unblinded` and `python -m src.grief_checks` reproduce `results/unblinded_results.json` and `results/grief_checks.json` to `< 1.5e-14` relative error (IEEE 754 ULP only).

---

**VERDICT: ACCEPT**
