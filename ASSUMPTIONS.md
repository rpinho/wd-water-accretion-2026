# ASSUMPTIONS.md — Implicit Assumptions, Proofs & Counterexamples

Every implicit physical and statistical assumption in the `alien_wd_water_accretion` pipeline is listed below with either a mathematical/numerical proof or a concrete counterexample showing where it can fail and how our sensitivity checks test it.

---

## A1. Iron Oxidation State ($q_{\rm Fe} \in \{0.0, 0.25, 1.0, 1.5\}$)
- **Assumption:** Our primary baseline sets $q_{\rm Fe} = 1.0$ (all accreted Fe oxidized as $\rm FeO$), which is the standard conservative upper bound on rock-bound oxygen for planetary mantles (Farihi et al. 2013; Doyle et al. 2019).
- **Proof of conservatism:** For any rocky body with metallic iron core ($\rm Fe^0$, $q_{\rm Fe}=0$, as in Earth where ~75% of bulk Fe is metallic core and ~25% is mantle $\rm FeO$, giving $q_{\rm Fe} \approx 0.25$), the true rock-bound oxygen is strictly *less* than the $q_{\rm Fe}=1.0$ budget:
  $$\dot{N}_{\rm O,rock}(q_{\rm Fe}=0.25) < \dot{N}_{\rm O,rock}(q_{\rm Fe}=1.0) \implies F_{\rm O,ex}(1.0) < F_{\rm O,ex}(0.25).$$
  Thus $q_{\rm Fe}=1.0$ biases *against* false-positive water detections.
- **Counterexample (where $q_{\rm Fe}=1.0$ underestimates rock-bound O):** A hyper-oxidized ferric body dominated by hematite ($\rm Fe_2O_3$, $q_{\rm Fe}=1.5$) or magnetite ($\rm Fe_3O_4$, $q_{\rm Fe}=4/3$) binds up to $0.5\,\dot{N}_{\rm Fe}$ additional O atoms. For a chondritic rock ($\rm Mg:Si:Fe \approx 1:1:0.9$), $\dot{N}_{\rm O,rock}$ increases from $3.9$ to $4.35$ (+11.5%). We test $q_{\rm Fe} = 1.5$ explicitly as a sensitivity bound; an apparent oxygen excess of $F_{\rm O,ex} \lesssim 0.10$ can be erased by $\rm Fe_2O_3$, whereas $F_{\rm O,ex} > 0.25$ cannot.

## A2. Carbon-Bound Oxygen ($\rm CO$, $\rm CO_2$, Carbonates)
- **Assumption:** Primary baseline assumes excess O above refractory rock oxides ($\rm MgO, SiO_2, FeO, CaO, Al_2O_3$) is carried by $\rm H_2O$ rather than $\rm CO$, $\rm CO_2$, or carbonates.
- **Counterexample:** A carbon-rich comet/Kuiper-belt body (like `WD 1425+540`, Xu et al. 2017) with $\rm C/O \sim 0.1\text{--}0.3$ can bind a fraction of excess O in $\rm CO$ ($1\text{ O/C}$) or $\rm CO_2$ ($2\text{ O/C}$). Note that in astrobiology, $\rm CO$/$\rm CO_2$ ices still prove a **volatile-rich outer-system parent body** rather than dry asynchronous settling, though they reduce the strict $\rm H_2O$ mass fraction.
- **Mitigation:** We run an explicit sensitivity check (`include_c_as_co=True`) deducting $1\text{ O}$ per measured C atom (when C is detected in PEWDD) and report the exact shift in $F_{\rm O,ex}$ and $f_{\rm H_2O}$ (especially for `WD 1425+540`).

## A3. Constant-Rate Boxcar Accretion + Exponential Declining Phase (Koester 2009)
- **Assumption:** Accretion is modeled as steady-state ($\phi = 0$) or post-steady-state exponential decay ($n_X \propto \dot{N}_X \tau_X e^{-t_{\rm dec}/\tau_X}$).
- **Proof of bounding property:** For any finite accretion episode of duration $t_{\rm acc}$ followed by $t_{\rm dec} \ge 0$, the exact ratio is:
  $$\frac{n_X}{n_{\rm O}} = \frac{\dot{N}_X}{\dot{N}_{\rm O}} \frac{\tau_X}{\tau_{\rm O}} \frac{1 - e^{-t_{\rm acc}/\tau_X}}{1 - e^{-t_{\rm acc}/\tau_{\rm O}}} e^{-t_{\rm dec}(1/\tau_X - 1/\tau_{\rm O})}.$$
  Since $g(u) = (1 - e^{-u})/u$ is strictly decreasing in $u > 0$, when $\tau_{\rm O} > \tau_X$ (DBs), $t_{\rm acc}/\tau_X > t_{\rm acc}/\tau_{\rm O}$ implies $\frac{\tau_X(1-e^{-t_{\rm acc}/\tau_X})}{\tau_{\rm O}(1-e^{-t_{\rm acc}/\tau_{\rm O}})} \in [\tau_X/\tau_{\rm O}, 1]$. That is, finite build-up ($t_{\rm acc} < \infty, t_{\rm dec} = 0$) always lies *between* instantaneous build-up (higher apparent $F_{\rm O,ex}$) and steady state (lower apparent $F_{\rm O,ex}$). Thus steady state is the **most conservative ongoing-accretion bound** against fake O-excess!
- **Counterexample (asynchronous/differential sublimation or multi-body accretion):** If a disk accretes volatile-rich gas *first* and refractory dust *later* (or vice versa, e.g. Brouwers et al. 2023), a star could temporarily show excess O even in steady state ($\phi=0$). However, if volatile gas accretes first and dust later, the *population average* across random observation times must balance O-rich and O-poor phases (zero net population excess over dry rock!). Model B and Model C test both individual-star extremes and the population-level balance.

## A4. Hot Radiative DA White Dwarfs ($T_{\rm eff} \ge 12{,}000\text{ K}$) Are Immune to Declining-Phase Fake Oxygen Excess
- **Numerical proof (verified in `tests/test_pipeline.py`):** In Koester (2020) `DA_diff_ov1.0.txt` at $\log g = 8.0$:
  - At $T_{\rm eff} = 15{,}000\text{ K}$: $\log_{10}\tau_{\rm O} = -2.079$, $\log_{10}\tau_{\rm Mg} = -1.776$, $\log_{10}\tau_{\rm Si} = -1.875$, $\log_{10}\tau_{\rm Fe} = -2.152$ yr.
  - Because $\tau_{\rm O} < \tau_{\rm Si} < \tau_{\rm Mg}$ and $\rm MgO + SiO_2$ carries $\gtrsim 75\%$ of rock-bound oxygen, evolving a dry rock into declining phase *depletes* photospheric O relative to Mg and Si ($F_{\rm O,ex,ss} < 0$).
  - Furthermore, $\tau_{\rm Fe} \sim 2.6$ days means any detectable pollution must be actively accreting ($\phi \approx 0$).
- **Counterexample / Caveat:** Radiative levitation at $T_{\rm eff} \gtrsim 20{,}000\text{ K}$ can alter equilibrium photospheric abundances (Chayer et al. 1995; Koester et al. 2014). We check sensitivity by comparing `Teff <= 20,000 K` (strict Koester 2020 in-grid) vs all hot DAs.

## A5. Diffusion Timescale Model Dependence (Convective Overshoot `ov=1.0` vs `ov=0.0`, Koester 2020 vs PEWDD Tabulated $\tau$)
- **Assumption:** Primary baseline uses Koester (2020) with $1.0\,H_p$ convective overshoot (`ov=1.0`), extending hot DAs ($T_{\rm eff} > 20{,}000\text{ K}$) with Koester (2013) `DA_logtaudiff_2013.txt`.
- **Counterexample:** Overshoot changes absolute $\tau_X$ by up to ~0.3–0.6 dex in cool convective stars, though *ratios* $\tau_{\rm O}/\tau_X$ change much less (~5–15%). Additionally, Koester (2020) DB tables assume $[\text{H/He}] = -5.0$, whereas trace H in DBA/DZ stars can shift the convection zone depth.
- **Mitigation:** We re-run the entire pipeline under (1) `ov=0.0`, (2) strict Koester 2020 in-grid-only stars, and (3) PEWDD's own literature-tabulated `Sinking_time_*` (where all 4 elements are present), and report any differences.

## A6. Independence & Normality of Published Abundance Errors ($\sigma_{\log X}$)
- **Assumption:** Model A and Model B treat published $\sigma_{\log X}$ in PEWDD as independent Gaussian 1$\sigma$ uncertainties in $\log_{10}(X/\text{H(e)})$ (with 0.15 dex fallback if blank).
- **Counterexample:** Spectroscopic $T_{\rm eff}$ and $\log g$ errors induce *correlated* shifts across elements (especially UV vs optical lines, e.g. O I 7774 Å / UV O I 1302 Å vs optical Mg/Fe lines). If $\sigma_{\log X}$ is underestimated by systematic $T_{\rm eff}$ or NLTE/3D corrections (e.g., O I 7774 Å NLTE corrections in DA/DB atmospheres), both $Z_{\rm O}$ and $\ln \mathcal{B}_{10}$ will be inflated!
- **Mitigation:** In `GRIEF.md`, we explicitly run an adversarial systematic-error-inflation check (adding $+0.10$ dex and $+0.15$ dex in quadrature to every star's O uncertainty) to see whether our conclusions survive realistic NLTE/systematic uncertainty!

## A7. Abundance-Blind Deduplication of PEWDD Literature Entries
- **Assumption:** Multiple papers/models for the same `Gaia_designation` in PEWDD are collapsed to 1 entry per unique star using a strictly abundance-blind rule (most measured elements in `{O, Mg, Si, Fe, Ca, Al}`, then complete error bars, then latest publication year, then deterministic lexicographic tie-break).
- **Counterexample:** A newer paper might use a different spectral range (optical-only vs UV+optical) with larger O uncertainty than an older HST/COS study (e.g., `GD 61` Farihi 2013 vs Coutu 2019). We verify the exact selected rows for our positive controls (`GD 61`, `WD 1425+540`) and test sensitivity on all-rows vs deduplicated.
