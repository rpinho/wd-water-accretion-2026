# GRIEF.md — Harsh Referee Attack on Our Own Result

We attack our own unblinded result (`N = 47` clean detections, `ln BF_10 = +24.97`) as the harshest possible referee. Every attack below is backed by executable code (`src/grief_checks.py` -> `results/grief_checks.json`) and incorporates all fixes from the blind R1 CLEAN_ROOM audit (`REFEREE_R1.md`).

---

## Attack 1 (CRITICAL — Caught & Fixed): PEWDD `-1` Upper-Limit Sentinel Bug
- **What broke in our first unblinded run (`commit 2130610`):** Our initial `pewdd_loader.py` only filtered `<` / `>` string prefixes and imputed `0.15 dex` whenever `e <= 0`. In PEWDD, `log(X/H(e))e == -1` encodes an **upper limit** (`PEWDD_functions.py:522`). That silently ingested 28 upper-limit stars (especially cool WDs with `O < -2` to `-5`) as detections, producing a completely bogus `ln BF_10 = +190.89` and `99.9%` water fractions in cool stars!
- **Fix:** Excluded all `e < 0` upper limits in `src/pewdd_loader.py` and added permanent regression test `test_pewdd_loader_rejects_upper_limits_encoded_as_neg1_regression`. Clean sample size dropped from `N = 75` to `N = 47` (`14` Hot DAs, `1` Cool DA, `32` DBs), and `ln BF_10` dropped from `+190.89` to `+24.97`.

## Attack 2 (FATAL TO A "WIDESPREAD WATER POPULATION" CLAIM): Two Hot DAs Drive 100% of `ln BF_10 = +24.97`!
- **Referee objection:** "Your headline `ln BF_10 = +24.97` looks like a population-wide detection (`pi_wet = 25.9%`). Show me the jackknife, the DB-only Bayes factor, and your pre-registered `strict_koester2020_in_grid` gate!"
- **Exact result (`results/grief_checks.json` & `results/unblinded_results.json`):**
  - **DBs only (`N = 32`, Koester 2020 `ov=1.0`, conservative `q_Fe = 1.0`):** **`ln BF_10 = -0.122`** (`0` stars with `P_wet > 0.9`!). Even under Earth-like metallic-core `q_Fe = 0.25`, DB-only `ln BF_10 = +4.41` (still `< 5.0`!).
  - **Pre-registered `strict_koester2020_in_grid` gate (`N = 40`, excluding the 7 `Teff > 20,000 K` hot DAs including `WD 1647+375`):** **`ln BF_10 = -0.678`** (`< 5.0`, **does NOT pass** the pre-registered confirmation gate when hot `>20,000 K` DAs are excluded!).
  - **Hot DAs only (`N = 14`, `q_Fe = 1.0`):** **`ln BF_10 = +24.80`** (`2` stars with `P_wet > 0.9`: `WD 1647+375` with `log BF = +17.19` and `GALEX 1931+0117` with `log BF = +12.43`).
  - **Leave-two-out jackknife (remove `WD 1647+375` and `GALEX 1931+0117`, `N = 45`):** **`ln BF_10 = -1.116`** (`q_Fe = 1.0`) and `+3.714` (`q_Fe = 0.25`)!
- **Verdict:** The referee is **RIGHT** against any claim of a *widespread* water-rich rocky population! Once asynchronous declining-phase settling is marginalized under Koester (2020), **the remaining 45 polluted white dwarfs (including all 32 DBs!) are statistically consistent with DRY asynchronous accretion (`ln BF_10 = -1.12`)**. The positive population Bayes factor is driven by **rare, extreme individual volatile-rich systems** in hot radiative DAs!

## Attack 3 (LITERATURE & COMBINED SYSTEMATICS): `GALEX 1931+0117` Paper Choice + Adversarial `sigma_O` Inflation
- **Referee objection:** "Your #2 star `GALEX 1931+0117` (`log BF = +12.43`) came from `Vennes 2011` (`O = -3.62 ± 0.05`, `F_O_ex = 0.600, Z = +5.33σ`), whereas `Melis 2011` (`T_eff = 23,470 K`) found `O = -3.68 ± 0.10`, `Mg = -4.10`, `Fe = -4.10` (`F_O_ex = 0.313, Z = +1.36σ`). What happens if you combine the `Melis 2011` swap WITH `+0.10 dex` and `+0.15 dex` O-error inflation?"
- **Exact result (`results/grief_checks.json`):**
  - `Melis 2011` swap alone: `ln BF_10` drops from `+24.97` to **`+14.12`** (`pi_wet = 0.211`, `1` star with `P_wet > 0.9`: `WD 1647+375`).
  - **Combined `Melis 2011` + `+0.10 dex` O-error inflation:** **`ln BF_10 = +8.37`** (`> 5.0`, **survives**, anchored by `WD 1647+375`).
  - **Combined `Melis 2011` + `+0.15 dex` O-error inflation:** **`ln BF_10 = +4.75`** (drops just below the pre-registered `+5.0` threshold!).
- **Verdict:** **Disclosed!** `GALEX 1931+0117` is NOT a robust water detection. `WD 1647+375` (`Sahu 2025`, `H`, `Teff = 22,040 K`, `F_O_ex = 0.871`, `f_H2O = 75.4%`, `Z = +5.25σ`, `log BF = +17.19`; and still `F_O_ex = 0.702`, `f_H2O = 56.2%` even after deducting C as CO with carbon mass in the denominator) survives `Melis 2011 + 0.10 dex` (`+8.37`), though extreme `+0.15 dex` combined error inflation brings the full-sample Bayes factor right to the threshold (`+4.75`).

## Attack 4 (MAJOR DIFFUSION-TABLE SENSITIVITY — R1): Koester (2020) vs PEWDD/MWDD Tabulated Timescales in DBs
- **Referee objection (R1):** "In your first draft you falsely attributed `pewdd_tabulated_tau_subset` (`N = 23`, `ln BF_10 = +6.63`) to `WD 1647+375`. `WD 1647+375` has EMPTY `Sinking_time_*` columns in PEWDD and is NOT in that subset! What actually drives `+6.63`?"
- **Exact audit (`results/grief_checks.json`, `pewdd_vs_koester_tabulated_tau_comparison`):**
  - `pewdd_tabulated_tau_subset` contains **`N = 23` stars (`4` DAs + `19` DBs)** and **`contains_WD1647 = false`**.
  - On those exact **`N = 23` stars** (`19` DBs):
    - Under **Koester (2020) `ov=1.0`**: median DB `tau_O / tau_Fe = 2.371` $\implies$ `ln BF_10 = -0.36` (all 23) and **`+0.28` (19 DBs)**.
    - Under **PEWDD/MWDD literature-tabulated timescales**: median DB `tau_O / tau_Fe = 1.574` $\implies$ **`ln BF_10 = +6.63` (all 23)** and **`+8.48` (19 DBs)**!
- **Verdict (CRITICAL DISCLOSURE):** The DB-only null (`ln BF_10 = -0.12` under Koester 2020) is **strongly sensitive to DB diffusion-timescale physics**! Because PEWDD/MWDD literature-tabulated timescales (predominantly Dufour/Heinonen/MWDD grids) have substantially smaller `tau_O / tau_Fe` (`~1.57`) than Koester (2020) (`~2.37`), differential settling in DBs has less leverage under MWDD tables, flipping the 19-DB Bayes factor from `+0.28` (Koester 2020) to **`+8.48` (PEWDD/MWDD)**. Resolving DB parent-body water fractions at the population level therefore requires reconciling Koester (2020) vs MWDD/Heinonen diffusion-timescale ratios — though crucially, **the DB `F_O_ex` vs `log10(tau_Fe)` correlation persists under BOTH grids** (`rho = +0.595, p = 3.32e-4` under Koester 2020; `rho = +0.663, p = 1.97e-3` under PEWDD/MWDD on the 19 DBs!).

## Attack 5: Strong DB `F_O_ex` vs `log10(tau_Fe)` Correlation (`rho = +0.595, p = 3.32e-4`) — Declining Phase or Detection Bias?
- **Exact test (`results/grief_checks.json`):**
  - `Spearman(F_O_ex_ss, log10_tau_Fe) = +0.595` (`p = 3.32e-4`, Koester 2020 `N = 32`); `+0.663` (`p = 1.97e-3`, PEWDD/MWDD `N = 19`).
  - `Spearman(log[O/He], T_eff) = +0.123` (`p = 0.502` — NO trend in detected O abundance with `T_eff`!)
  - `Spearman(log[Fe/He], T_eff) = +0.398` (`p = 0.024` — Fe is systematically LOWER in cooler, longer-`tau_Fe` DBs!)
  - `Spearman(F_O_ex_ss, [Fe/Mg]_ss) = -0.293` (`p = 0.104` — matches the `-0.28` co-depletion slope of our 1,000-trial `null_dry_async_moderate` simulation!).
- **Verdict:** Both declining-phase Fe depletion and optical O/Fe detection thresholds bias naive steady-state DB oxygen excesses upward; steady-state DB O excesses cannot be taken at face value without accounting for accretion phase AND diffusion-table systematics.

## Attack 6: Positive Controls `GD 61` and `WD 1425+540` (with Fixed CO Mass Balance — R2)
- **`GD 61` (`Farihi 2013`, DB):** Under Koester 2020 `ov=1.0` + conservative `FeO`, `F_O_ex_buildup = 0.515`, `F_O_ex_ss = 0.299` (`f_H2O = 17.0%`, 68% CI `[0%, 31.1%]`, `Z = +0.89σ`; under Earth-like `q_Fe = 0.25`, `f_H2O = 19.2%, Z = +1.09σ`). Crucially, **`phi_min = 1.66 tau_Fe` of declining-phase settling erases `GD 61`'s O excess completely** (Farihi 2013 relied on `GD 61`'s IR dust disk as external evidence for ongoing accretion, $\phi \approx 0$).
- **`WD 1425+540` (`Xu 2017 Model 1`, DB):** `F_O_ex_ss = 0.782` (`f_H2O = 58.8%`, 68% CI `[33.1%, 73.1%]`, `Z = +2.22σ`; **`42.0%`** after deducting all C as CO with carbon mass properly included in the denominator), requiring `phi_min = 4.10 tau_Fe` to erase — a genuine volatile-rich Kuiper-belt analog, though Model B gives `P_wet = 0.74` when `phi` is uninformative.

## Attack 7: Radiative Levitation & Koester 2013 Extension for `Teff > 20,000 K` Hot DAs
- `WD 1647+375` (`Teff = 22,040 K`) lies above Koester 2020's `20,000 K` DA grid ceiling (hence excluded from `strict_koester2020_in_grid`, where `ln BF_10 = -0.68`) and has no PEWDD-tabulated sinking times, so we rely on Koester (2013) `DA_logtaudiff_2013.txt`. Even so, `WD 1647+375`'s raw photospheric `O/Si = +1.05 dex` and `O/Mg = +1.43 dex` (build-up `F_O_ex > 0.85`; still `F_O_ex_ss = 0.702, f_H2O = 56.2%` minus CO) cannot be produced by ~0.1–0.2 dex $\tau$-ratio uncertainties.

## Summary of What Survives GRIEF
1. **Pure dry asynchronous settling across ALL polluted WDs is FALSIFIED** (`ln BF_10 = +24.97` full; `+14.12` after `GALEX 1931+0117` Melis-2011 swap; `+8.37` under combined `Melis 2011 + 0.10 dex` O-error inflation; `+4.75` under extreme `Melis 2011 + 0.15 dex`), anchored by hot radiative DA `WD 1647+375` (`log BF = +17.19, Z = +5.25σ`, immune to declining-phase settling) and volatile-rich DB `WD 1425+540` (`f_H2O = 58.8%` / `42.0%` minus CO, `phi_min = 4.10 tau_Fe`).
2. **HOWEVER, the DB population (`N = 32`) shows NO significant excess over dry asynchronous settling under Koester (2020) (`ln BF_10 = -0.12` under `FeO`; `+4.41` under `q_Fe = 0.25`; and `strict_koester2020_in_grid` `N = 40` gives `-0.68`)**, AND exhibits a `3.6σ` correlation between `F_O_ex` and `log10(tau_Fe)` (`rho = +0.595, p = 3.32e-4`) driven by Fe depletion in longer-`tau_Fe` DBs (`rho(log[Fe/He], T_eff) = +0.398, p = 0.024`).
3. **CRITICAL DIFFUSION-MODEL CAVEAT:** On the `N = 19` DBs with PEWDD/MWDD literature-tabulated sinking times, smaller `tau_O / tau_Fe` (`1.574` vs Koester `2.371`) flips the DB-only Bayes factor from `+0.28` (Koester 2020) to `+8.48` (PEWDD/MWDD), even while the DB `F_O_ex` vs `log10(tau_Fe)` correlation persists (`rho = +0.663, p = 1.97e-3`).
