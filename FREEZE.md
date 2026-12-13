# FREEZE.md — Pre-Registration Protocol (Committed BEFORE Unblinding)

**Lane:** `alien_wd_water_accretion` (Lead #33)
**Freeze Timestamp (UTC):** 2026-12-13T19:20:00Z
**Status at Freeze:** Strictly blinded to real PEWDD oxygen-excess statistics. Zero real target abundance statistics have been computed or inspected. All 6 pytest regression tests pass and all 4,500 synthetic null & wet-injection calibration trials have completed.

---

## 1. Frozen Input Data & SHA-256 Hashes
- `data/raw/PEWDD_Feb2026.csv`: `4d20fb49fab1077cba1272528cd485e7da25f52ea8915fcbc56b522239a5c767`
- `data/raw/koester2020/DA_diff_ov1.0.txt`: `71eca38e220058368622cd98bc7a7265a8644b6f9c339218add79b6b5812ac1d`
- `data/raw/koester2020/DB_diff_ov1.0.txt`: `16783cc17b4bcda934078e5b2f89ed0039498e2b9649132e502cffa35de8f3ba`
- `data/raw/koester2020/DA_diff_ov0.0.txt`: `7ab99ec620d9acdd0a22badfa96163cd7e615c774d7f64ca82e4701c2237b276`
- `data/raw/koester2020/DB_diff_ov0.0.txt`: `6e2b0771d6360e11cdf6685ec6e96157dd3959402c0228d82bc75a0d7b1488ca`
- `data/raw/koester2020/DA_logtaudiff_2013.txt`: `a91a5d97c32df1fbd1f6fcaad48f3d633bd01aa15fbd86b85e39945fb46d6dea`

## 2. Frozen Sample Selection & Abundance-Blind Deduplication
- Retain all rows in `PEWDD_Feb2026.csv` with `atmosphere in {"H", "He"}`, numeric `T_eff` and `logg`, and numeric detections (not upper/lower limits) for all 4 core elements `{O, Mg, Si, Fe}`.
- Deduplicate to 1 row per unique `Gaia_designation` (75 unique stars) using the strictly abundance-blind ranking tuple:
  1. Maximum count of measured elements among `{O, Mg, Si, Fe, Ca, Al}`.
  2. Complete explicit numeric errors on all 4 core elements `{O, Mg, Si, Fe}`.
  3. Most recent publication year parsed from `Paper`.
  4. Deterministic lexicographical tie-break on `(Paper, Star)`.
- Explicit positive controls evaluated in parallel on their canonical literature entries:
  - `GD 61` (`Farihi 2013`)
  - `WD 1425+540 (Model 1)` (`Xu 2017`)

## 3. Primary Baseline Parameters
- Diffusion timescales: Koester (2020) `ov=1.0` (`DA_diff_ov1.0.txt`, `DB_diff_ov1.0.txt`), with `DA_logtaudiff_2013.txt` for radiative hot DAs above `20,000 K`.
- Conservative rock stoichiometry: `MgO (1.0)`, `SiO2 (2.0)`, `FeO (q_Fe = 1.0)`, `CaO (1.0)`, `Al2O3 (1.5)`.
- Imputed error fallback (only if blank in PEWDD): `0.15 dex`.

## 4. Pre-Registered Calibration & Decision Thresholds (Locked from 4,500-Trial Suite)
Based on `results/null_injection_4500.json` (3,000 dry nulls + 1,500 wet injections):
- **Model A (Stoichiometric Oxide Budget):** Demonstrated to have 21.6%–99.2% FPR under dry declining-phase settling; therefore Model A is used for **diagnostic characterization** ($F_{\rm O,ex}$, $f_{\rm H_2O}$, $\phi_{\min}$) and positive-control verification, NOT as a standalone population-discovery claim!
- **Model B (Primary Confirmatory Estimator — Hierarchical Bayesian Marginalizing $\phi = t_{\rm dec}/\tau_{\rm Fe}$):**
  - Calibrated 3,000-trial dry-null FPR at $\ln \mathcal{B}_{10} > 5.0$ is **0/3,000 (0.000)** (99th percentile under extreme dry async is `+1.34`).
  - **Pre-registered Decision Rule (Primary):**
    - **CONFIRMED INTRINSIC WATER POPULATION:** $\ln \mathcal{B}_{10} > 5.0$ (strong Bayesian evidence for $\pi_{\rm wet} > 0$ AFTER marginalizing asynchronous declining-phase settling) AND survival under `ov=0.0`, `strict_koester2020_in_grid`, and `+0.10 dex` adversarial O-error inflation.
    - **CONSISTENT WITH DRY ASYNCHRONOUS SETTLING / INCONCLUSIVE:** $\ln \mathcal{B}_{10} \le 5.0$, or evidence collapses under `ov=0.0` / `q_Fe = 1.5` / `+0.10 dex` systematic error inflation.
- **Model C (Independent Cross-Check — Hot DA vs DB & Declining-Phase Signatures):**
  - Under dry asynchronous settling ($\mathcal{H}_0$), Hot DAs ($T_{\rm eff} \ge 12{,}000\text{ K}$) have calibrated FPR($N_{\rm hot\ DA}(Z_{\rm O} > 2) \ge 3$) $\le 0.7\%$ and median $F_{\rm O,ex}^{\rm hot\ DA} \le 0$.
  - Observing $N_{\rm hot\ DA}(Z_{\rm O} > 2) \ge 3$ independently falsifies pure declining-phase settling.
  - Observing $\Delta(\text{DB} - \text{Hot DA}) > 0$ with $p_{\rm perm} < 0.05$ AND negative $\rho_{\rm DB}(F_{\rm O,ex}, \log[\text{Fe/Mg}]_{\rm ss})$ indicates significant declining-phase contamination in DBs (even if some individual stars are intrinsically wet!).

## 5. Pre-Registered Sensitivity Checks
1. Iron oxidation state: `q_Fe = 0.0` (metallic core), `0.25` (Earth-like), `1.5` ($\rm Fe_2O_3$).
2. Convective overshoot: Koester 2020 `ov=0.0` vs `ov=1.0`.
3. Strict Koester 2020 in-grid-only stars (`Teff <= 20,000 K` for DA, `[5000, 40000]` for DB, `logg in [7.5, 8.5]`).
4. PEWDD literature-tabulated `Sinking_time_*` subset.
5. Carbon-bound oxygen (`include_c_as_co=True`).
6. Adversarial systematic O-error inflation (`+0.10 dex` and `+0.15 dex` in quadrature).

---

## 6. Protocol Amendment v1.1 (Post-Unblinding Bug Disclosure — 2026-12-13T19:22Z)
- **Original Freeze Commit:** `2130610dcbffc2bfdd19ee7aff2e07a83867ae40`
- **Bug Discovered During GRIEF Audit:** In `PEWDD_Feb2026.csv` (verified in `jamietwilliams/PEWDD/PEWDD_functions.py` line 522: `upper_limit_up_right[i] = (num_ref_err[i] == -1.0)`), upper limits are encoded as `log(X/H(e))e == -1` rather than `<` prefixes in the abundance column. Commit `2130610` treated `e == -1` as a blank error (imputing `0.15 dex`), erroneously ingesting 28 stars with upper limits (e.g., `LSPM J0207+3331`, `WD2157-574`, `WD J2356-209`, `J1227`, `GD 17`, `WD0122-227`, `J1313`, `PG 1225-079`) as detections and inflating `ln BF_10` from `+24.97` (`N=47` genuine detections) to `+190.89` (`N=75`).
- **Fix & Permanent Regression Test:** `src/pewdd_loader.py` now strictly rejects any element with `e < 0` as an upper limit, permanently guarded by `test_pewdd_loader_rejects_upper_limits_encoded_as_neg1_regression` in `tests/test_pipeline.py`. All thresholds, models, and hypotheses remain unchanged from `2130610`.
