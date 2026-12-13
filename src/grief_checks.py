"""Adversarial GRIEF diagnostics: subgroup splits, jackknife, GALEX 1931+0117 audit,
combined Melis 2011 + sigma_O inflation, Koester-vs-PEWDD/MWDD DB sensitivity, and DB Teff bias.
"""

from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List

import numpy as np
from scipy.stats import spearmanr

from .koester_grid import DiffusionTimescaleProvider
from .model_a_stoichiometry import evaluate_model_a_population, evaluate_model_a_star
from .model_b_hierarchical import evaluate_model_b_population
from .pewdd_loader import PollutedWD, load_pewdd_sample


def _inflate_sigma_o(stars: List[PollutedWD], extra_err: float) -> List[PollutedWD]:
    out: List[PollutedWD] = []
    for w in stars:
        new_err = dict(w.err)
        new_err["O"] = float(np.hypot(w.err["O"], extra_err))
        out.append(
            PollutedWD(
                star=w.star,
                paper=w.paper,
                paper_year=w.paper_year,
                gaia_id=w.gaia_id,
                atmosphere=w.atmosphere,
                teff=w.teff,
                logg=w.logg,
                abund=w.abund,
                err=new_err,
                err_imputed=w.err_imputed,
                log10_tau=w.log10_tau,
                tau_in_grid=w.tau_in_grid,
                tau_source=w.tau_source,
                pewdd_log10_tau=w.pewdd_log10_tau,
                has_ir_excess=w.has_ir_excess,
                is_hot_da=w.is_hot_da,
            )
        )
    return out


def run_grief_checks(root: Path, output_json: Path) -> Dict:
    prov = DiffusionTimescaleProvider(root / "data" / "raw" / "koester2020", "1.0")
    stars = load_pewdd_sample(root / "data" / "raw" / "PEWDD_Feb2026.csv", prov, deduplicate=True)
    all_rows = load_pewdd_sample(root / "data" / "raw" / "PEWDD_Feb2026.csv", prov, deduplicate=False)

    dbs = [w for w in stars if w.atmosphere == "He"]
    hot_das = [w for w in stars if w.is_hot_da]

    mb_db = evaluate_model_b_population(dbs, q_fe=1.0)
    mb_db_q25 = evaluate_model_b_population(dbs, q_fe=0.25)
    mb_hda = evaluate_model_b_population(hot_das, q_fe=1.0)

    no_1647 = [w for w in stars if "1647+375" not in w.star]
    no_1931 = [w for w in stars if "1931+0117" not in w.star]
    no_both = [w for w in stars if "1647+375" not in w.star and "1931+0117" not in w.star]

    mb_no_1647 = evaluate_model_b_population(no_1647, q_fe=1.0)
    mb_no_1931 = evaluate_model_b_population(no_1931, q_fe=1.0)
    mb_no_both = evaluate_model_b_population(no_both, q_fe=1.0)
    mb_no_both_q25 = evaluate_model_b_population(no_both, q_fe=0.25)

    galex_rows = []
    for w in all_rows:
        if "1931" in w.star:
            r = evaluate_model_a_star(w, q_fe=1.0, n_mc=2000, rng=np.random.default_rng(77))
            galex_rows.append(
                {
                    "star": w.star,
                    "paper": w.paper,
                    "teff": w.teff,
                    "O": w.abund["O"],
                    "O_err": w.err["O"],
                    "Mg": w.abund["Mg"],
                    "Si": w.abund["Si"],
                    "Fe": w.abund["Fe"],
                    "f_o_ex_ss": round(r.f_o_ex_ss, 4),
                    "z_o_ss": round(r.z_o_ss, 3),
                }
            )

    melis = [w for w in all_rows if "1931" in w.star and "Melis" in w.paper]
    melis_swap = None
    melis_plus_sigma_o: Dict[str, Dict] = {}
    if melis:
        stars_melis = [melis[0] if "1931" in w.star else w for w in stars]
        mb_m = evaluate_model_b_population(stars_melis, q_fe=1.0)
        melis_swap = {
            "ln_bf_10": mb_m.ln_bf_10,
            "pi_wet_mean": mb_m.pi_wet_mean,
            "n_stars_p_wet_gt_09": mb_m.n_stars_p_wet_gt_09,
        }
        # R4: Combined Melis 2011 swap + adversarial sigma_O inflation
        for extra_err in (0.10, 0.15):
            mb_ms = evaluate_model_b_population(_inflate_sigma_o(stars_melis, extra_err), q_fe=1.0)
            melis_plus_sigma_o[f"melis2011_plus_sigmaO_{extra_err:.2f}dex"] = {
                "ln_bf_10": mb_ms.ln_bf_10,
                "pi_wet_mean": mb_ms.pi_wet_mean,
                "n_stars_p_wet_gt_09": mb_ms.n_stars_p_wet_gt_09,
            }

    # R1: Koester 2020 ov=1.0 vs PEWDD/MWDD literature-tabulated sinking times on exact N=23 subset (4 DAs + 19 DBs)
    tab_all = [w for w in stars if all(el in w.pewdd_log10_tau for el in ("O", "Mg", "Si", "Fe"))]
    tab_db = [w for w in tab_all if w.atmosphere == "He"]
    tab_da = [w for w in tab_all if w.atmosphere == "H"]
    mb_tab_all_koester = evaluate_model_b_population(tab_all, q_fe=1.0, use_pewdd_tau=False)
    mb_tab_all_pewdd = evaluate_model_b_population(tab_all, q_fe=1.0, use_pewdd_tau=True)
    mb_tab_db_koester = evaluate_model_b_population(tab_db, q_fe=1.0, use_pewdd_tau=False)
    mb_tab_db_pewdd = evaluate_model_b_population(tab_db, q_fe=1.0, use_pewdd_tau=True)
    db_ratios_koester = [10.0 ** (w.log10_tau["O"] - w.log10_tau["Fe"]) for w in tab_db]
    db_ratios_pewdd = [10.0 ** (w.pewdd_log10_tau["O"] - w.pewdd_log10_tau["Fe"]) for w in tab_db]
    ma_tab_db_pewdd, _ = evaluate_model_a_population(tab_db, q_fe=1.0, n_mc=500, seed=42, use_pewdd_tau=True)
    s_pewdd_db_tau = spearmanr(
        [r.f_o_ex_ss for r in ma_tab_db_pewdd],
        [r.log10_tau_fe for r in ma_tab_db_pewdd],
    )

    # R2: WD 1647+375 minus-CO check (with C mass included in denominator)
    wd1647_matches = [w for w in stars if "1647+375" in w.star]
    wd1647_co_check = None
    if wd1647_matches:
        w16 = wd1647_matches[0]
        r16_base = evaluate_model_a_star(w16, q_fe=1.0, n_mc=2000, rng=np.random.default_rng(77), include_c_as_co=False)
        r16_co = evaluate_model_a_star(w16, q_fe=1.0, n_mc=2000, rng=np.random.default_rng(77), include_c_as_co=True)
        wd1647_co_check = {
            "star": w16.star,
            "paper": w16.paper,
            "has_pewdd_tabulated_tau": all(el in w16.pewdd_log10_tau for el in ("O", "Mg", "Si", "Fe")),
            "f_o_ex_ss_FeO": r16_base.f_o_ex_ss,
            "f_h2o_ss_FeO": r16_base.f_h2o_ss,
            "f_o_ex_ss_FeO_minus_CO": r16_co.f_o_ex_ss,
            "f_h2o_ss_FeO_minus_CO": r16_co.f_h2o_ss,
        }

    # DB Teff vs [O/He] and F_O_ex_ss (tests optical O detection-limit bias vs declining phase)
    ma_db, _ = evaluate_model_a_population(dbs, q_fe=1.0, n_mc=500, seed=42)
    teffs = [r.teff for r in ma_db]
    f_ex = [r.f_o_ex_ss for r in ma_db]
    o_ab = [w.abund["O"] for w in dbs]
    fe_ab = [w.abund["Fe"] for w in dbs]
    s_f_t = spearmanr(f_ex, teffs)
    s_o_t = spearmanr(o_ab, teffs)
    s_fe_t = spearmanr(fe_ab, teffs)

    out = {
        "subgroups": {
            "db_only_qFe1.0": {"n": len(dbs), "ln_bf_10": mb_db.ln_bf_10, "pi_wet_mean": mb_db.pi_wet_mean, "n_pwet_gt_09": mb_db.n_stars_p_wet_gt_09},
            "db_only_qFe0.25": {"n": len(dbs), "ln_bf_10": mb_db_q25.ln_bf_10, "pi_wet_mean": mb_db_q25.pi_wet_mean, "n_pwet_gt_09": mb_db_q25.n_stars_p_wet_gt_09},
            "hot_da_only_qFe1.0": {"n": len(hot_das), "ln_bf_10": mb_hda.ln_bf_10, "pi_wet_mean": mb_hda.pi_wet_mean, "n_pwet_gt_09": mb_hda.n_stars_p_wet_gt_09},
        },
        "jackknife_top_hot_das": {
            "minus_WD1647_qFe1.0": {"n": len(no_1647), "ln_bf_10": mb_no_1647.ln_bf_10, "pi_wet_mean": mb_no_1647.pi_wet_mean},
            "minus_GALEX1931_qFe1.0": {"n": len(no_1931), "ln_bf_10": mb_no_1931.ln_bf_10, "pi_wet_mean": mb_no_1931.pi_wet_mean},
            "minus_BOTH_qFe1.0": {"n": len(no_both), "ln_bf_10": mb_no_both.ln_bf_10, "pi_wet_mean": mb_no_both.pi_wet_mean},
            "minus_BOTH_qFe0.25": {"n": len(no_both), "ln_bf_10": mb_no_both_q25.ln_bf_10, "pi_wet_mean": mb_no_both_q25.pi_wet_mean},
        },
        "galex_1931_all_papers": galex_rows,
        "full_with_melis2011_swap": melis_swap,
        "combined_melis2011_plus_sigma_o": melis_plus_sigma_o,
        "pewdd_vs_koester_tabulated_tau_comparison": {
            "n_total": len(tab_all),
            "n_da": len(tab_da),
            "n_db": len(tab_db),
            "contains_WD1647": any("1647+375" in w.star for w in tab_all),
            "all_23_koester_ov1_ln_bf_10": mb_tab_all_koester.ln_bf_10,
            "all_23_pewdd_tau_ln_bf_10": mb_tab_all_pewdd.ln_bf_10,
            "db_19_koester_ov1_ln_bf_10": mb_tab_db_koester.ln_bf_10,
            "db_19_pewdd_tau_ln_bf_10": mb_tab_db_pewdd.ln_bf_10,
            "db_19_median_tauO_over_tauFe_koester": float(np.median(db_ratios_koester)),
            "db_19_median_tauO_over_tauFe_pewdd": float(np.median(db_ratios_pewdd)),
            "db_19_pewdd_spearman_f_vs_tau_fe_rho": float(s_pewdd_db_tau.statistic),
            "db_19_pewdd_spearman_f_vs_tau_fe_p": float(s_pewdd_db_tau.pvalue),
        },
        "wd1647_co_check": wd1647_co_check,
        "db_teff_selection_audit": {
            "rho_f_o_ex_vs_teff": float(s_f_t.statistic),
            "p_f_o_ex_vs_teff": float(s_f_t.pvalue),
            "rho_logO_vs_teff": float(s_o_t.statistic),
            "p_logO_vs_teff": float(s_o_t.pvalue),
            "rho_logFe_vs_teff": float(s_fe_t.statistic),
            "p_logFe_vs_teff": float(s_fe_t.pvalue),
        },
    }
    output_json.parent.mkdir(parents=True, exist_ok=True)
    output_json.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    res = run_grief_checks(root, root / "results" / "grief_checks.json")
    print(json.dumps(res, indent=2))
