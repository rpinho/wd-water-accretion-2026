"""Model A: Deterministic stoichiometric oxide budget across accretion phases.

Computes fractional oxygen excess F_O_ex, inferred water mass fraction f_H2O,
Monte Carlo significance Z_O, and minimum declining-phase duration phi_min = t_dec / tau_Fe
required to explain an apparent oxygen excess with dry rocky debris.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional, Tuple

import numpy as np

from .pewdd_loader import PollutedWD

# Atomic weights (g/mol)
ATOMIC_MASS: Dict[str, float] = {
    "O": 15.999,
    "Mg": 24.305,
    "Si": 28.085,
    "Fe": 55.845,
    "Ca": 40.078,
    "Al": 26.982,
    "C": 12.011,
}
MOLAR_H2O = 18.015

# Default rock stoichiometry: O atoms bound per metal atom
# Primary baseline: MgO (1), SiO2 (2), FeO (1.0), CaO (1), Al2O3 (1.5)
BASE_OXIDE_O: Dict[str, float] = {
    "Mg": 1.0,
    "Si": 2.0,
    "Fe": 1.0,
    "Ca": 1.0,
    "Al": 1.5,
}


def flux_ratios_from_photosphere(
    abund: Dict[str, float],
    log10_tau: Dict[str, float],
    phase: str = "steady_state",
    phi_dec: float = 0.0,
) -> Dict[str, float]:
    """Convert photospheric log10(X/H(e)) to parent-body atomic flux ratios Ndot_X / Ndot_O.

    Parameters
    ----------
    phase : {"buildup", "steady_state", "declining"}
    phi_dec : float
        Declining-phase duration in units of tau_Fe (t_dec / tau_Fe >= 0).
        Only used when phase == "declining".
    """
    log_o = abund["O"]
    tau_o = 10.0 ** log10_tau["O"]
    tau_fe = 10.0 ** log10_tau["Fe"]
    t_dec = phi_dec * tau_fe if phase == "declining" else 0.0

    ratios: Dict[str, float] = {"O": 1.0}
    for el, log_x in abund.items():
        if el == "O":
            continue
        n_x_over_o = 10.0 ** (log_x - log_o)
        if phase == "buildup":
            ratios[el] = n_x_over_o
        elif phase == "steady_state":
            tau_x = 10.0 ** log10_tau[el]
            ratios[el] = n_x_over_o * (tau_o / tau_x)
        elif phase == "declining":
            tau_x = 10.0 ** log10_tau[el]
            # Clip exponent to avoid overflow on extreme synthetic tests
            expo = np.clip(t_dec * (1.0 / tau_x - 1.0 / tau_o), -50.0, 50.0)
            ratios[el] = n_x_over_o * (tau_o / tau_x) * float(np.exp(expo))
        else:
            raise ValueError(f"Unknown phase={phase}")
    return ratios


def compute_oxide_budget(
    flux_ratios: Dict[str, float],
    q_fe: float = 1.0,
    include_c_as_co: bool = False,
) -> Tuple[float, float, float]:
    """Compute (F_O_ex, f_H2O, O_rock_over_O_tot) from parent-body atomic flux ratios Ndot_X/Ndot_O."""
    o_rock = (
        1.0 * flux_ratios["Mg"]
        + 2.0 * flux_ratios["Si"]
        + q_fe * flux_ratios["Fe"]
        + 1.0 * flux_ratios.get("Ca", 0.0)
        + 1.5 * flux_ratios.get("Al", 0.0)
    )
    if include_c_as_co and "C" in flux_ratios:
        o_rock += 1.0 * flux_ratios["C"]

    f_o_ex = 1.0 - o_rock  # fractional oxygen excess (can be negative if O-poor / Fe-rich)
    o_excess_pos = max(0.0, f_o_ex)

    # Mass of dry rock (+ CO if C is bound as CO) per mole of total O
    m_metals = sum(
        flux_ratios.get(el, 0.0) * ATOMIC_MASS[el]
        for el in ("Mg", "Si", "Fe", "Ca", "Al")
    )
    if include_c_as_co and "C" in flux_ratios:
        m_metals += flux_ratios["C"] * ATOMIC_MASS["C"]
    m_o_rock = min(1.0, o_rock) * ATOMIC_MASS["O"]
    m_rock = m_metals + m_o_rock
    m_h2o = o_excess_pos * MOLAR_H2O
    f_h2o = m_h2o / (m_h2o + m_rock) if (m_h2o + m_rock) > 0 else 0.0
    return float(f_o_ex), float(f_h2o), float(o_rock)


def min_declining_phi_to_erase_excess(
    abund: Dict[str, float],
    log10_tau: Dict[str, float],
    q_fe: float = 1.0,
    phi_max: float = 10.0,
) -> Optional[float]:
    """Find smallest phi = t_dec / tau_Fe >= 0 such that F_O_ex(phi) <= 0.

    Returns 0.0 if already <= 0 in steady state, or None if declining-phase
    settling cannot erase the excess within [0, phi_max] (e.g. hot DAs where
    tau_O < tau_Mg, tau_Si so declining phase INCREASES apparent F_O_ex!).
    """
    f0, _, _ = compute_oxide_budget(
        flux_ratios_from_photosphere(abund, log10_tau, "steady_state"), q_fe=q_fe
    )
    if f0 <= 0.0:
        return 0.0

    # Vectorized grid scan over [0, phi_max]
    grid = np.linspace(0.0, phi_max, 201)
    tau_o = 10.0 ** log10_tau["O"]
    tau_fe = 10.0 ** log10_tau["Fe"]
    log_o = abund["O"]
    weights = {"Mg": 1.0, "Si": 2.0, "Fe": q_fe, "Ca": 1.0, "Al": 1.5}
    o_rock_grid = np.zeros_like(grid)
    for el, w in weights.items():
        if el in abund and w > 0.0:
            tau_x = 10.0 ** log10_tau[el]
            r_ss = (10.0 ** (abund[el] - log_o)) * (tau_o / tau_x)
            rate = tau_fe * (1.0 / tau_x - 1.0 / tau_o)
            o_rock_grid += w * r_ss * np.exp(np.clip(grid * rate, -50.0, 50.0))

    hits = np.where(o_rock_grid >= 1.0)[0]
    if len(hits) == 0:
        return None
    idx = int(hits[0])
    if idx == 0:
        return 0.0
    lo, hi = float(grid[idx - 1]), float(grid[idx])
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        fm, _, _ = compute_oxide_budget(
            flux_ratios_from_photosphere(abund, log10_tau, "declining", phi_dec=mid),
            q_fe=q_fe,
        )
        if fm <= 0.0:
            hi = mid
        else:
            lo = mid
    return float(hi)


@dataclass(frozen=True)
class ModelAStarResult:
    star: str
    gaia_id: str
    atmosphere: str
    is_hot_da: bool
    teff: float
    logg: float
    log10_tau_fe: float
    tau_o_over_tau_fe: float
    f_o_ex_buildup: float
    f_o_ex_ss: float
    f_o_ex_dec1: float
    f_o_ex_dec2: float
    f_h2o_ss: float
    f_h2o_ss_lo: float
    f_h2o_ss_hi: float
    z_o_ss: float  # signed significance in sigma of (O_tot - O_rock) > 0 at steady state
    p_wet_mc_ss: float  # MC fraction with F_O_ex > 0 at steady state
    phi_min_to_erase: Optional[float]
    log_fe_mg_phot: float
    log_fe_mg_ss: float


def evaluate_model_a_star(
    wd: PollutedWD,
    q_fe: float = 1.0,
    n_mc: int = 2000,
    rng: Optional[np.random.Generator] = None,
    use_pewdd_tau: bool = False,
    include_c_as_co: bool = False,
    compute_phi_min: bool = True,
) -> ModelAStarResult:
    if rng is None:
        rng = np.random.default_rng(42)

    log10_tau = dict(wd.log10_tau)
    if use_pewdd_tau and all(el in wd.pewdd_log10_tau for el in ("O", "Mg", "Si", "Fe")):
        for el, v in wd.pewdd_log10_tau.items():
            log10_tau[el] = v

    f_bu, _, _ = compute_oxide_budget(
        flux_ratios_from_photosphere(wd.abund, log10_tau, "buildup"),
        q_fe=q_fe,
        include_c_as_co=include_c_as_co,
    )
    f_ss, fh2o_ss, _ = compute_oxide_budget(
        flux_ratios_from_photosphere(wd.abund, log10_tau, "steady_state"),
        q_fe=q_fe,
        include_c_as_co=include_c_as_co,
    )
    f_d1, _, _ = compute_oxide_budget(
        flux_ratios_from_photosphere(wd.abund, log10_tau, "declining", phi_dec=1.0),
        q_fe=q_fe,
        include_c_as_co=include_c_as_co,
    )
    f_d2, _, _ = compute_oxide_budget(
        flux_ratios_from_photosphere(wd.abund, log10_tau, "declining", phi_dec=2.0),
        q_fe=q_fe,
        include_c_as_co=include_c_as_co,
    )

    # Vectorized Monte Carlo error propagation in steady state
    els = [el for el in ("O", "Mg", "Si", "Fe", "Ca", "Al", "C") if el in wd.abund]
    draws = {
        el: rng.normal(wd.abund[el], wd.err[el], size=n_mc)
        for el in els
    }
    tau_o = 10.0 ** log10_tau["O"]
    o_rock_mc = np.zeros(n_mc, dtype=float)
    m_metals_mc = np.zeros(n_mc, dtype=float)
    weights = {"Mg": 1.0, "Si": 2.0, "Fe": q_fe, "Ca": 1.0, "Al": 1.5}
    for el, w in weights.items():
        if el in draws:
            r_x = (10.0 ** (draws[el] - draws["O"])) * (tau_o / (10.0 ** log10_tau[el]))
            o_rock_mc += w * r_x
            m_metals_mc += r_x * ATOMIC_MASS[el]
    if include_c_as_co and "C" in draws:
        r_c = (10.0 ** (draws["C"] - draws["O"])) * (tau_o / (10.0 ** log10_tau["C"]))
        o_rock_mc += r_c
        m_metals_mc += r_c * ATOMIC_MASS["C"]

    # Log-ratio significance: log10(O_tot / O_rock) = -log10(o_rock_mc) is near-Gaussian
    log_o_ratio_mc = -np.log10(np.maximum(o_rock_mc, 1e-12))
    sd_log = float(np.std(log_o_ratio_mc))
    z_o_ss = float(np.median(log_o_ratio_mc) / sd_log) if sd_log > 0 else 0.0
    p_wet_mc_ss = float(np.mean(o_rock_mc < 1.0))

    f_o_mc = 1.0 - o_rock_mc
    m_h2o_mc = np.maximum(0.0, f_o_mc) * MOLAR_H2O
    m_rock_mc = m_metals_mc + np.minimum(1.0, o_rock_mc) * ATOMIC_MASS["O"]
    fh2o_mc = m_h2o_mc / np.maximum(m_h2o_mc + m_rock_mc, 1e-12)
    fh2o_lo, fh2o_hi = float(np.percentile(fh2o_mc, 16)), float(np.percentile(fh2o_mc, 84))

    phi_min = min_declining_phi_to_erase_excess(wd.abund, log10_tau, q_fe=q_fe) if compute_phi_min else None
    log_fe_mg_phot = float(wd.abund["Fe"] - wd.abund["Mg"])
    log_fe_mg_ss = float(log_fe_mg_phot + (log10_tau["Mg"] - log10_tau["Fe"]))

    return ModelAStarResult(
        star=wd.star,
        gaia_id=wd.gaia_id,
        atmosphere=wd.atmosphere,
        is_hot_da=wd.is_hot_da,
        teff=wd.teff,
        logg=wd.logg,
        log10_tau_fe=float(log10_tau["Fe"]),
        tau_o_over_tau_fe=float(10.0 ** (log10_tau["O"] - log10_tau["Fe"])),
        f_o_ex_buildup=f_bu,
        f_o_ex_ss=f_ss,
        f_o_ex_dec1=f_d1,
        f_o_ex_dec2=f_d2,
        f_h2o_ss=fh2o_ss,
        f_h2o_ss_lo=fh2o_lo,
        f_h2o_ss_hi=fh2o_hi,
        z_o_ss=z_o_ss,
        p_wet_mc_ss=p_wet_mc_ss,
        phi_min_to_erase=phi_min,
        log_fe_mg_phot=log_fe_mg_phot,
        log_fe_mg_ss=log_fe_mg_ss,
    )


def evaluate_model_a_population(
    stars: List[PollutedWD],
    q_fe: float = 1.0,
    n_mc: int = 2000,
    seed: int = 42,
    use_pewdd_tau: bool = False,
    include_c_as_co: bool = False,
    compute_phi_min: bool = True,
) -> Tuple[List[ModelAStarResult], Dict[str, float]]:
    rng = np.random.default_rng(seed)
    res = [
        evaluate_model_a_star(
            wd,
            q_fe=q_fe,
            n_mc=n_mc,
            rng=rng,
            use_pewdd_tau=use_pewdd_tau,
            include_c_as_co=include_c_as_co,
            compute_phi_min=compute_phi_min,
        )
        for wd in stars
    ]
    f_ss = np.array([r.f_o_ex_ss for r in res], dtype=float)
    f_d1 = np.array([r.f_o_ex_dec1 for r in res], dtype=float)
    f_d2 = np.array([r.f_o_ex_dec2 for r in res], dtype=float)
    z_ss = np.array([r.z_o_ss for r in res], dtype=float)
    fh2o = np.array([r.f_h2o_ss for r in res], dtype=float)

    summary = {
        "n_stars": len(res),
        "median_f_o_ex_buildup": float(np.median([r.f_o_ex_buildup for r in res])),
        "median_f_o_ex_ss": float(np.median(f_ss)),
        "median_f_o_ex_dec1": float(np.median(f_d1)),
        "median_f_o_ex_dec2": float(np.median(f_d2)),
        "median_f_h2o_ss": float(np.median(fh2o)),
        "frac_positive_o_ex_ss": float(np.mean(f_ss > 0.0)),
        "frac_z_gt_2_ss": float(np.mean(z_ss > 2.0)),
        "frac_z_gt_3_ss": float(np.mean(z_ss > 3.0)),
        "n_z_gt_2_ss": int(np.sum(z_ss > 2.0)),
        "n_z_gt_3_ss": int(np.sum(z_ss > 3.0)),
        "frac_unerasable_by_declining": float(
            np.mean([r.phi_min_to_erase is None for r in res])
        ),
    }
    return res, summary
