"""Permanent pytest regression & physics verification suite."""

from __future__ import annotations

from pathlib import Path
import numpy as np
import pytest

from src.koester_grid import DiffusionTimescaleProvider, Koester2020Grid
from src.model_a_stoichiometry import (
    ATOMIC_MASS,
    MOLAR_H2O,
    compute_oxide_budget,
    evaluate_model_a_population,
    flux_ratios_from_photosphere,
    min_declining_phi_to_erase_excess,
)
from src.model_b_hierarchical import evaluate_model_b_population
from src.model_c_dadb_crosscheck import evaluate_model_c
from src.null_injection_suite import _build_synthetic_templates, generate_synthetic_population
from src.pewdd_loader import load_pewdd_sample

ROOT = Path(__file__).resolve().parent.parent
KOESTER_DIR = ROOT / "data" / "raw" / "koester2020"
PEWDD_CSV = ROOT / "data" / "raw" / "PEWDD_Feb2026.csv"


def test_koester_parser_excludes_diffusion_velocities_regression():
    """Regression test: Koester 2020 files contain both timescales AND velocities.
    Parser MUST read ONLY 'Diffusion time scales' (positive log10_tau in DBs)
    and never overwrite with negative log10(diffusion velocity).
    """
    db = Koester2020Grid(KOESTER_DIR / "DB_diff_ov1.0.txt")
    res = db.interpolate(8000.0, 8.0)
    assert res.in_grid is True
    assert res.log10_tau["Fe"] > 6.0, "DB log10(tau_Fe) at 8000 K must be > 6 yr (not negative velocity!)"
    assert res.log10_tau["O"] > res.log10_tau["Mg"] > res.log10_tau["Si"] > res.log10_tau["Fe"]
    tau_ratio = 10.0 ** (res.log10_tau["O"] - res.log10_tau["Fe"])
    assert 2.5 < tau_ratio < 3.5

    da = Koester2020Grid(KOESTER_DIR / "DA_diff_ov1.0.txt")
    res_hot = da.interpolate(15000.0, 8.0)
    assert res_hot.in_grid is True
    assert res_hot.log10_tau["Fe"] < -1.5, "Hot radiative DA must have day-scale sinking times"
    # In hot radiative DAs, O sinks FASTER than Mg and Si!
    assert res_hot.log10_tau["O"] < res_hot.log10_tau["Mg"]
    assert res_hot.log10_tau["O"] < res_hot.log10_tau["Si"]


def test_exact_stoichiometry_dry_olivine_and_wet_body():
    """Verify exact stoichiometric identities for dry olivine (Mg2SiO4) and 50%-excess-O wet rock."""
    # Pure forsterite Mg2SiO4: 2 Mg, 1 Si, 4 O -> Ndot_Mg/O = 0.5, Ndot_Si/O = 0.25, Fe=0
    f_ex, f_h2o, o_rock = compute_oxide_budget({"O": 1.0, "Mg": 0.5, "Si": 0.25, "Fe": 0.0}, q_fe=1.0)
    assert abs(f_ex) < 1e-12
    assert abs(f_h2o) < 1e-12
    assert abs(o_rock - 1.0) < 1e-12

    # Mg2SiO4 + 4 H2O -> total O = 8, so Mg/O = 0.25, Si/O = 0.125 -> O_rock/O = 0.5, F_O_ex = 0.5
    f_ex_w, f_h2o_w, o_rock_w = compute_oxide_budget({"O": 1.0, "Mg": 0.25, "Si": 0.125, "Fe": 0.0}, q_fe=1.0)
    assert abs(f_ex_w - 0.5) < 1e-12
    assert abs(o_rock_w - 0.5) < 1e-12
    expected_m_rock = 0.25 * ATOMIC_MASS["Mg"] + 0.125 * ATOMIC_MASS["Si"] + 0.5 * ATOMIC_MASS["O"]
    expected_m_h2o = 0.5 * MOLAR_H2O
    expected_fh2o = expected_m_h2o / (expected_m_h2o + expected_m_rock)
    assert abs(f_h2o_w - expected_fh2o) < 1e-12


def test_declining_phase_fake_excess_and_exact_phi_recovery_in_db():
    """A 100% dry rock in a DB evolved by phi=1.5 creates apparent steady-state O excess,
    and min_declining_phi_to_erase_excess recovers phi_min = 1.500 exactly.
    """
    prov = DiffusionTimescaleProvider(KOESTER_DIR, overshoot="1.0")
    tau = prov.get("He", 15000.0, 8.0).log10_tau
    # Dry parent body: Mg/Si=1, Fe/Si=1, O_rock = 2 + 1 + 1 = 4 -> ratios relative to O: Si=0.25, Mg=0.25, Fe=0.25
    phi_true = 1.5
    tau_fe = 10.0 ** tau["Fe"]
    abund = {}
    for el, r in {"O": 1.0, "Mg": 0.25, "Si": 0.25, "Fe": 0.25}.items():
        tau_x = 10.0 ** tau[el]
        abund[el] = -6.0 + np.log10(r) + (tau[el] - tau["O"]) - (phi_true / np.log(10.0)) * (tau_fe / tau_x - tau_fe / (10.0 ** tau["O"]))

    f_ss, _, _ = compute_oxide_budget(flux_ratios_from_photosphere(abund, tau, "steady_state"), q_fe=1.0)
    assert f_ss > 0.30, f"Expected substantial fake O excess in declining DB, got {f_ss}"

    phi_rec = min_declining_phi_to_erase_excess(abund, tau, q_fe=1.0)
    assert phi_rec is not None
    assert abs(phi_rec - phi_true) < 1e-3, f"Expected phi_rec={phi_true}, got {phi_rec}"


def test_hot_da_immune_to_declining_phase_fake_o_excess():
    """In a 15,000 K radiative DA, tau_O < tau_Mg, tau_Si, so declining-phase settling
    of a dry rock yields F_O_ex_ss < 0 (depletes O, never creates fake O excess).
    """
    prov = DiffusionTimescaleProvider(KOESTER_DIR, overshoot="1.0")
    tau = prov.get("H", 15000.0, 8.0).log10_tau
    phi_true = 1.5
    tau_fe = 10.0 ** tau["Fe"]
    abund = {}
    for el, r in {"O": 1.0, "Mg": 0.25, "Si": 0.25, "Fe": 0.25}.items():
        tau_x = 10.0 ** tau[el]
        abund[el] = -6.0 + np.log10(r) + (tau[el] - tau["O"]) - (phi_true / np.log(10.0)) * (tau_fe / tau_x - tau_fe / (10.0 ** tau["O"]))
    f_ss, _, _ = compute_oxide_budget(flux_ratios_from_photosphere(abund, tau, "steady_state"), q_fe=1.0)
    assert f_ss < 0.0, f"Hot DA declining phase should deplete O relative to Mg/Si, got F_O_ex={f_ss}"


def test_model_b_separates_synthetic_dry_async_from_wet_population():
    """Model B must yield low ln(BF_10) on dry-async synthetic population and high ln(BF_10) on wet injection."""
    prov = DiffusionTimescaleProvider(KOESTER_DIR, overshoot="1.0")
    templates = _build_synthetic_templates(prov, n_db=30, n_hot_da=10, n_cool_da=5)

    pop_dry = generate_synthetic_population(
        templates, np.random.default_rng(7), pi_wet=0.0, w_range=(0.5, 1.5), p_ss=0.4, mean_phi=1.5
    )
    res_dry = evaluate_model_b_population(pop_dry, q_fe=1.0)
    assert res_dry.ln_bf_10 < 3.0, f"Dry async null gave false high BF: {res_dry.ln_bf_10}"

    pop_wet = generate_synthetic_population(
        templates, np.random.default_rng(8), pi_wet=0.5, w_range=(0.8, 2.5), p_ss=0.4, mean_phi=1.5
    )
    res_wet = evaluate_model_b_population(pop_wet, q_fe=1.0)
    assert res_wet.ln_bf_10 > 15.0, f"Wet injection not recovered: ln_bf={res_wet.ln_bf_10}"
    assert 0.25 <= res_wet.pi_wet_mean <= 0.75


def test_pewdd_loader_determinism_and_positive_controls_present():
    """Loader is deterministic and retains GD 61 and WD 1425+540 without touching abundances."""
    prov = DiffusionTimescaleProvider(KOESTER_DIR, overshoot="1.0")
    s1 = load_pewdd_sample(PEWDD_CSV, prov, deduplicate=True)
    s2 = load_pewdd_sample(PEWDD_CSV, prov, deduplicate=True)
    assert len(s1) == len(s2)
    assert len(s1) >= 40
    assert [w.gaia_id for w in s1] == [w.gaia_id for w in s2]
    names = [w.star for w in s1]
    assert any("GD 61" in n for n in names), "Positive control GD 61 missing"
    assert any("1425+540" in n for n in names), "Positive control WD 1425+540 missing"


def test_pewdd_loader_rejects_upper_limits_encoded_as_neg1_regression():
    """Regression test: PEWDD encodes upper limits with error == -1.
    Stars with O upper limits (LSPM J0207+3331, WD2157-574, WD J2356-209,
    J1227, GD 17, WD0122-227, J1313, PG 1225-079) MUST be excluded!
    """
    prov = DiffusionTimescaleProvider(KOESTER_DIR, overshoot="1.0")
    stars = load_pewdd_sample(PEWDD_CSV, prov, deduplicate=False)
    names = [w.star for w in stars]
    for bad in ("LSPM J0207+3331", "WD2157-574", "WD J2356-209", "J1227", "GD 17", "WD0122-227", "J1313", "PG 1225-079"):
        assert not any(bad in n for n in names), f"Upper-limit star {bad} leaked into detections!"


def test_co_mass_balance_denominator_regression():
    """Regression test (R2): when include_c_as_co=True, carbon mass MUST be included
    in the non-H2O denominator (m_rock + m_CO) alongside CO's oxygen mass.
    """
    # 1 mol O total: 0.25 Mg (MgO -> 0.25 O), 0.125 Si (SiO2 -> 0.25 O), 0.20 C (CO -> 0.20 O)
    # Remaining O for H2O = 1.0 - 0.70 = 0.30 mol
    ratios = {"O": 1.0, "Mg": 0.25, "Si": 0.125, "Fe": 0.0, "C": 0.20}
    f_ex, f_h2o, o_rock = compute_oxide_budget(ratios, q_fe=1.0, include_c_as_co=True)
    assert abs(o_rock - 0.70) < 1e-12
    assert abs(f_ex - 0.30) < 1e-12
    expected_m_non_h2o = (
        0.25 * ATOMIC_MASS["Mg"]
        + 0.125 * ATOMIC_MASS["Si"]
        + 0.20 * ATOMIC_MASS["C"]
        + 0.70 * ATOMIC_MASS["O"]
    )
    expected_m_h2o = 0.30 * MOLAR_H2O
    expected_fh2o = expected_m_h2o / (expected_m_h2o + expected_m_non_h2o)
    assert abs(f_h2o - expected_fh2o) < 1e-12


def test_pewdd_sinking_time_seconds_to_years_regression():
    """Regression test (R3): PEWDD stores Sinking_time_* in seconds; loader MUST convert
    to Julian years (/ 31557600.0) so GD 61's pewdd_log10_tau['Fe'] is ~4.9-5.1 (yr), not ~12.4 (s).
    """
    prov = DiffusionTimescaleProvider(KOESTER_DIR, overshoot="1.0")
    stars = load_pewdd_sample(PEWDD_CSV, prov, deduplicate=False)
    gd61 = [w for w in stars if w.star == "GD 61" and "Farihi 2013" in w.paper]
    assert len(gd61) == 1
    assert "Fe" in gd61[0].pewdd_log10_tau
    tau_fe_yr = gd61[0].pewdd_log10_tau["Fe"]
    assert 4.8 < tau_fe_yr < 5.2, f"Expected GD 61 log10(tau_Fe/yr) in (4.8, 5.2), got {tau_fe_yr}"
