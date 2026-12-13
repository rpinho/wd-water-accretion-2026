# Pre-Registered Hierarchical Bayesian Test of Water-Rich Planetesimal Accretion vs. Dry Asynchronous Declining-Phase Settling in Polluted White Dwarfs

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25165028.svg)](https://doi.org/10.5281/zenodo.25165028)

A pre-registered, three-model reanalysis of **`N = 47`** clean metal-polluted white dwarfs (`14` hot radiative DAs, `1` cool DA, `32` DBs) from the **Polluted White Dwarf Database (PEWDD, February 2026 release)** paired with **Koester (2020)** and **Koester (2013)** diffusion-timescale grids, testing whether apparent photospheric oxygen excesses reflect genuine $\text{H}_2\text{O}$-rich planetesimal accretion or **dry asynchronous declining-phase settling** ($\tau_{\rm O} > \tau_{\rm Fe}$).

---

## Authorship & AI-Assistance Disclosure

- **Author:** Ricardo Pinho ([ORCID: 0009-0006-2744-2599](https://orcid.org/0009-0006-2744-2599))
- **Disclosure:** Directed by Ricardo Pinho; pipeline implementation, 4,500-trial synthetic calibration, hierarchical Bayesian inference, GRIEF self-audit, and independent blind `CLEAN_ROOM` refereeing were performed with AI assistance. All numbers, positive-control checks, sensitivity sweeps, and diffusion-table comparisons are reproduced directly from public PEWDD and Koester diffusion tables and locked by **9 permanent pytest regression tests**. Not externally peer-reviewed.
- **Independent Blind Audit:** **`VERDICT: ACCEPT`** in Round 2 ([`REFEREE_R2.md`](REFEREE_R2.md)), after resolving all four required revisions (R1–R4) from Round 1 ([`REFEREE_R1.md`](REFEREE_R1.md)).

---

## Headline Results

Three independent analysis frameworks — **Model A** (naive steady-state oxide stoichiometry + Monte Carlo), **Model B** (primary confirmatory hierarchical Bayesian model marginalizing over declining-phase settling $\phi = t_{\rm dec}/\tau_{\rm Fe}$), and **Model C** (hot radiative DA vs. convective DB cross-check & sinking-timescale correlations) — were frozen (`commit 2130610`) and calibrated before unblinding:

### 1. Pre-Unblinding 4,500-Trial Calibration ([`results/null_injection_4500.json`](results/null_injection_4500.json))
- **Model A (naive steady-state):** **`21.6%–99.2%` false-positive rate (FPR)** under dry declining-phase settling (disqualified as a standalone population test).
- **Model B (hierarchical Bayesian):** **`0 / 3,000` (`0.000%`) dry-null FPR** at $\ln \mathcal{B}_{10} > 5.0$ (99th percentile under extreme dry async = `+1.34`), and **`100.0%` TPR** on strong wet+async injections (median $\ln \mathcal{B}_{10} = +38.50$).
- **Model C (Hot DA vs. DB cross-check):** **`0.1%–0.7%` FPR** on Hot DA $N(Z_{\rm O} > 2) \ge 3$ across all 3,000 dry nulls.

### 2. Unblinded Two-Component Resolution (`N = 47` Clean Unique PEWDD Detections)
After fixing a critical PEWDD `-1` upper-limit sentinel bug (`GRIEF.md` Attack 1, reducing `N = 75` to `N = 47` verified detections):

- **Full Sample (`N = 47`, Model B, `q_Fe = 1.0`, Koester 2020 `ov=1.0` + Koester 2013 hot-DA extension):**
  - **`ln BF_10 = +24.97`**, $\pi_{\rm wet} = 0.259$ (68% CI `[0.142, 0.350]`).
  - **Robustness:** Survives `ov=0.0` (`+24.72`), `q_Fe = 1.5` (`+18.49`), `GALEX 1931+0117` `Melis 2011` swap (`+14.12`), `+0.10 dex` O-error inflation (`+10.83`), **combined `Melis 2011 + 0.10 dex` (`+8.37`)**, and `+0.15 dex` (`+5.54`; combined `Melis 2011 + 0.15 dex` drops to `+4.75`, just below `+5.0`).
  - **Anchor system (`WD 1647+375`, Hot DA, $T_{\rm eff} = 22,040\text{ K}$):** `f_H2O = 75.4%` (`56.2%` after deducting C as CO with carbon mass in the denominator), **`+5.25σ`**, `log BF = +17.19`, immune to declining-phase settling ($\tau_{\rm Fe} \approx 10^{-2}\text{ yr}$).
  - **Pre-registered `strict_koester2020_in_grid` gate (`N = 40`, excluding the 7 $T_{\rm eff} > 20,000\text{ K}$ hot DAs including `WD 1647+375`):** **`ln BF_10 = -0.68`** (`< 5.0`), confirming that the population-wide excess is driven by rare volatile-rich hot-DA systems rather than a universal wet DB population.
- **DB-Only Sample (`N = 32`, Koester 2020 `ov=1.0`):**
  - **`ln BF_10 = -0.12`** (`q_Fe = 1.0`) / `+4.41` (`q_Fe = 0.25`), `0` stars with `P_wet > 0.9` — **indistinguishable from dry asynchronous settling** under Koester (2020).
  - **Sinking-timescale correlation (Model C):** **`Spearman(F_O_ex_ss, log10_tau_Fe) = +0.595`, `p = 3.32e-4`** (`3.6σ`), driven by Fe depletion in cooler, longer-$\tau_{\rm Fe}$ DBs (`Spearman(log[Fe/He], T_eff) = +0.398, p = 0.024`; `Spearman(log[O/He], T_eff) = +0.123, p = 0.502`).
- **Disclosed DB Diffusion-Table Sensitivity (`N = 23` subset with PEWDD/MWDD `Sinking_time_*`: 4 DAs + 19 DBs; does NOT contain `WD 1647+375`):**
  - Under **Koester (2020) `ov=1.0`** (median DB $\tau_{\rm O}/\tau_{\rm Fe} = 2.371$): `ln BF_10 = -0.36` (all 23) / **`+0.28` (19 DBs)**.
  - Under **PEWDD/MWDD literature-tabulated timescales** (median DB $\tau_{\rm O}/\tau_{\rm Fe} = 1.574$): **`ln BF_10 = +6.63` (all 23) / `+8.48` (19 DBs)**, while the `F_O_ex` vs. `log10(tau_Fe)` correlation persists (`rho = +0.663, p = 1.97e-3`).
- **Positive Controls:**
  - **`GD 61` (`Farihi 2013`, DB):** `F_O_ex_ss = 0.299`, **`f_H2O = 17.0%`** (`[0%, 31.1%]`), `Z = +0.89σ`, erased by $\phi_{\min} = 1.66\,\tau_{\rm Fe}$ (requires external IR-disk evidence of ongoing accretion).
  - **`WD 1425+540` (`Xu 2017 Model 1`, DB):** `F_O_ex_ss = 0.782`, **`f_H2O = 58.8%`** (`[33.1%, 73.1%]`; **`42.0%`** minus CO with carbon mass in denominator), `Z = +2.22σ`, requires $\phi_{\min} = 4.10\,\tau_{\rm Fe}$.

---

## Summary Table

| Subset / Test | `N` | Diffusion Grid | `ln BF_10` | Key Diagnostic |
|---|---:|---|---:|---|
| **Full clean PEWDD sample** | `47` | Koester 2020 `ov=1.0` + 2013 | **`+24.97`** | $\pi_{\rm wet} = 0.259$ (`[0.142, 0.350]`) |
| **Full (`GALEX 1931+0117` Melis 2011 swap)** | `47` | Koester 2020 `ov=1.0` + 2013 | **`+14.12`** | Anchored by `WD 1647+375` (`log BF = +17.19`) |
| **Full (`Melis 2011 + 0.10 dex` O-error)** | `47` | Koester 2020 `ov=1.0` + 2013 | **`+8.37`** | Survives (`> +5.0`); `+0.15 dex` gives `+4.75` |
| **Hot DAs only** | `14` | Koester 2020 + 2013 | **`+24.80`** | `WD 1647+375`: `75.4%` (`56.2%` minus CO), `+5.25σ` |
| **`strict_koester2020_in_grid` ($T_{\rm eff} \le 20\text{ kK}$)** | `40` | Koester 2020 `ov=1.0` | **`-0.68`** | Excludes 7 hot DAs including `WD 1647+375` |
| **DBs only (Koester 2020)** | `32` | Koester 2020 `ov=1.0` | **`-0.12`** | `rho(F_O_ex, log10 tau_Fe) = +0.595, p = 3.32e-4` |
| **19 DBs with PEWDD `Sinking_time_*`** | `19` | Koester 2020 `ov=1.0` | **`+0.28`** | Median $\tau_{\rm O}/\tau_{\rm Fe} = 2.371$ |
| **19 DBs with PEWDD `Sinking_time_*`** | `19` | PEWDD / MWDD tabulated | **`+8.48`** | Median $\tau_{\rm O}/\tau_{\rm Fe} = 1.574$; `rho = +0.663` |

---

## Repository Structure

```text
.
├── ASSUMPTIONS.md                 # Diffusion physics, stoichiometry & grid assumptions
├── CITATION.cff                   # Machine-readable citation metadata
├── FREEZE.md                      # Pre-unblinding freeze protocol (commit 2130610)
├── GRIEF.md                       # Adversarial self-audit & diffusion-table disclosure
├── LICENSE                        # CC-BY-4.0
├── README.md                      # This file
├── REFEREE_R1.md                  # Independent blind CLEAN_ROOM R1 audit (REVISE)
├── REFEREE_R2.md                  # Independent blind CLEAN_ROOM R2 sign-off (VERDICT: ACCEPT)
├── STATUS.md                      # Exact calibration, unblinded & sensitivity metrics
├── pyproject.toml                 # Package & pytest config
├── data/
│   └── raw/
│       ├── PEWDD_Feb2026.csv      # Public PEWDD catalog (Feb 2026)
│       └── koester2020/           # Koester (2020) DA/DB ov=0.0,1.0 + Koester (2013) hot-DA tables
├── results/
│   ├── grief_checks.json          # All jackknife, sensitivity & diffusion-table checks
│   ├── null_injection_4500.json   # 4,500-trial pre-unblinding calibration output
│   └── unblinded_results.json     # Unblinded Model A, B, C & positive-control results
├── src/
│   ├── grief_checks.py            # Automated adversarial audit & sensitivity runner
│   ├── koester_grid.py            # Koester (2020) & (2013) diffusion-timescale interpolator
│   ├── model_a_stoichiometry.py   # Model A: steady-state oxide stoichiometry & CO mass balance
│   ├── model_b_hierarchical.py    # Model B: hierarchical Bayesian declining-phase marginalization
│   ├── model_c_dadb_crosscheck.py # Model C: DA vs DB permutation & timescale correlation tests
│   ├── null_injection_suite.py    # 4,500-trial synthetic dry-null & wet-injection suite
│   ├── pewdd_loader.py            # PEWDD CSV parser with -1 upper-limit sentinel exclusion
│   └── run_unblinded.py           # Main unblinding pipeline
└── tests/
    └── test_pipeline.py           # 9 permanent pytest regression tests
```

---

## Quick Reproduction

```bash
# 1. Run all 9 permanent regression tests
uv run --with numpy --with scipy --with pytest pytest -v

# 2. Reproduce unblinded results and GRIEF sensitivity checks
uv run --with numpy --with scipy python -m src.run_unblinded
uv run --with numpy --with scipy python -m src.grief_checks
```

---

## Citation

If you use this code, protocol, or analysis, please cite the archived Zenodo record (see [`CITATION.cff`](CITATION.cff)):

> Pinho, R. (2026). *Pre-Registered Hierarchical Bayesian Test of Water-Rich Planetesimal Accretion vs. Dry Asynchronous Declining-Phase Settling in Polluted White Dwarfs* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25165028 (Concept DOI: https://doi.org/10.5281/zenodo.25165027)

