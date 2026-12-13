"""Model C: DA vs DB atmosphere and sinking-timescale cross-check.

Exploits the 10^4-10^9x shorter sinking timescales in hot radiative DA white dwarfs
(where tau_O < tau_Mg, tau_Si, making declining-phase fake O-excess impossible)
versus convective DB white dwarfs (where tau_O/tau_Fe ~ 2.3-3.7).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Optional

import numpy as np
from scipy.stats import mannwhitneyu, spearmanr

from .model_a_stoichiometry import ModelAStarResult
from .pewdd_loader import PollutedWD


@dataclass(frozen=True)
class ModelCResult:
    n_hot_da: int
    n_cool_da: int
    n_db: int
    median_f_o_ex_hot_da: float
    median_f_o_ex_db: float
    delta_db_minus_hot_da: float  # >0 predicted by dry declining-phase H0
    p_perm_db_gt_hot_da: float  # one-sided permutation p-value for DB > Hot DA
    p_mwu_two_sided: float
    frac_hot_da_z_gt_2: float
    n_hot_da_z_gt_2: int
    frac_db_z_gt_2: float
    n_db_z_gt_2: int
    # Test C2: Within DBs, correlation of F_O_ex_ss with log10(tau_Fe), tau_O/tau_Fe, and log(Fe/Mg)_ss
    db_rho_f_vs_tau_fe: float
    db_p_f_vs_tau_fe: float
    db_rho_f_vs_tau_ratio: float
    db_p_f_vs_tau_ratio: float
    db_rho_f_vs_fe_mg: float
    db_p_f_vs_fe_mg: float
    # Test C3: Within DBs, IR-excess (active disk) vs non-IR-excess
    n_db_ir_yes: int
    n_db_ir_no: int
    median_f_db_ir_yes: Optional[float]
    median_f_db_ir_no: Optional[float]
    p_perm_db_noir_gt_ir: Optional[float]


def _perm_test_diff_medians(
    group_a: np.ndarray,
    group_b: np.ndarray,
    n_perm: int = 5000,
    seed: int = 123,
) -> float:
    """One-sided permutation p-value for median(group_a) > median(group_b)."""
    if len(group_a) == 0 or len(group_b) == 0 or n_perm <= 0:
        return float("nan")
    obs = float(np.median(group_a) - np.median(group_b))
    pooled = np.concatenate([group_a, group_b])
    n_a = len(group_a)
    rng = np.random.default_rng(seed)
    count = 0
    for _ in range(n_perm):
        perm = rng.permutation(pooled)
        diff = float(np.median(perm[:n_a]) - np.median(perm[n_a:]))
        if diff >= obs:
            count += 1
    return float((count + 1) / (n_perm + 1))


def evaluate_model_c(
    stars: List[PollutedWD],
    model_a_results: List[ModelAStarResult],
    n_perm: int = 5000,
    seed: int = 123,
) -> ModelCResult:
    hot_da = [r for r in model_a_results if r.is_hot_da]
    cool_da = [r for r in model_a_results if r.atmosphere == "H" and not r.is_hot_da]
    db = [r for r in model_a_results if r.atmosphere == "He"]

    f_hot = np.array([r.f_o_ex_ss for r in hot_da], dtype=float)
    f_db = np.array([r.f_o_ex_ss for r in db], dtype=float)

    med_hot = float(np.median(f_hot)) if len(f_hot) > 0 else float("nan")
    med_db = float(np.median(f_db)) if len(f_db) > 0 else float("nan")
    delta = med_db - med_hot if (len(f_hot) > 0 and len(f_db) > 0) else float("nan")

    p_perm = _perm_test_diff_medians(f_db, f_hot, n_perm=n_perm, seed=seed)
    if len(f_hot) > 0 and len(f_db) > 0:
        p_mwu = float(mannwhitneyu(f_db, f_hot, alternative="two-sided").pvalue)
    else:
        p_mwu = float("nan")

    n_hot_z2 = sum(1 for r in hot_da if r.z_o_ss > 2.0)
    n_db_z2 = sum(1 for r in db if r.z_o_ss > 2.0)

    # Test C2 within DBs
    if len(db) >= 5:
        tau_fe_db = np.array([r.log10_tau_fe for r in db], dtype=float)
        tau_rat_db = np.array([r.tau_o_over_tau_fe for r in db], dtype=float)
        fe_mg_db = np.array([r.log_fe_mg_ss for r in db], dtype=float)
        r1, p1 = spearmanr(f_db, tau_fe_db)
        r2, p2 = spearmanr(f_db, tau_rat_db)
        r3, p3 = spearmanr(f_db, fe_mg_db)
    else:
        r1 = p1 = r2 = p2 = r3 = p3 = float("nan")

    # Test C3 within DBs: IR excess yes vs no
    ir_map = {w.gaia_id: w.has_ir_excess for w in stars}
    f_ir_yes = np.array([r.f_o_ex_ss for r in db if ir_map.get(r.gaia_id) is True], dtype=float)
    f_ir_no = np.array([r.f_o_ex_ss for r in db if ir_map.get(r.gaia_id) is False], dtype=float)

    if len(f_ir_yes) >= 3 and len(f_ir_no) >= 3:
        med_ir_yes: Optional[float] = float(np.median(f_ir_yes))
        med_ir_no: Optional[float] = float(np.median(f_ir_no))
        p_ir: Optional[float] = _perm_test_diff_medians(f_ir_no, f_ir_yes, n_perm=n_perm, seed=seed + 1)
    else:
        med_ir_yes = float(np.median(f_ir_yes)) if len(f_ir_yes) > 0 else None
        med_ir_no = float(np.median(f_ir_no)) if len(f_ir_no) > 0 else None
        p_ir = None

    return ModelCResult(
        n_hot_da=len(hot_da),
        n_cool_da=len(cool_da),
        n_db=len(db),
        median_f_o_ex_hot_da=med_hot,
        median_f_o_ex_db=med_db,
        delta_db_minus_hot_da=delta,
        p_perm_db_gt_hot_da=p_perm,
        p_mwu_two_sided=p_mwu,
        frac_hot_da_z_gt_2=n_hot_z2 / len(hot_da) if len(hot_da) > 0 else float("nan"),
        n_hot_da_z_gt_2=n_hot_z2,
        frac_db_z_gt_2=n_db_z2 / len(db) if len(db) > 0 else float("nan"),
        n_db_z_gt_2=n_db_z2,
        db_rho_f_vs_tau_fe=float(r1),
        db_p_f_vs_tau_fe=float(p1),
        db_rho_f_vs_tau_ratio=float(r2),
        db_p_f_vs_tau_ratio=float(p2),
        db_rho_f_vs_fe_mg=float(r3),
        db_p_f_vs_fe_mg=float(p3),
        n_db_ir_yes=len(f_ir_yes),
        n_db_ir_no=len(f_ir_no),
        median_f_db_ir_yes=med_ir_yes,
        median_f_db_ir_no=med_ir_no,
        p_perm_db_noir_gt_ir=p_ir,
    )
