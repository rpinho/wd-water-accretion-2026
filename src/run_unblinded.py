"""Unblinded runner for PEWDD + Koester 2020 water-accretion vs asynchronous-settling test.

MUST ONLY BE EXECUTED AFTER FREEZE.md IS COMMITTED TO GIT AND THE >=4,000-TRIAL
NULL & INJECTION SUITE HAS PASSED.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import asdict
from pathlib import Path
from typing import Dict, List

import numpy as np

from .koester_grid import DiffusionTimescaleProvider
from .model_a_stoichiometry import evaluate_model_a_population, evaluate_model_a_star
from .model_b_hierarchical import evaluate_model_b_population
from .model_c_dadb_crosscheck import evaluate_model_c
from .pewdd_loader import PollutedWD, load_pewdd_sample


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(65536), b""):
            h.update(chunk)
    return h.hexdigest()


def run_full_analysis(root: Path, output_json: Path) -> Dict:
    koester_dir = root / "data" / "raw" / "koester2020"
    pewdd_csv = root / "data" / "raw" / "PEWDD_Feb2026.csv"

    prov_ov1 = DiffusionTimescaleProvider(koester_dir, overshoot="1.0")
    prov_ov0 = DiffusionTimescaleProvider(koester_dir, overshoot="0.0")

    stars_ov1 = load_pewdd_sample(pewdd_csv, prov_ov1, deduplicate=True)
    stars_all_rows = load_pewdd_sample(pewdd_csv, prov_ov1, deduplicate=False)
    stars_ov0 = load_pewdd_sample(pewdd_csv, prov_ov0, deduplicate=True)

    # Primary baseline: ov=1.0, q_fe=1.0 (conservative FeO), deduplicated unique Gaia stars
    ma_stars, ma_summary = evaluate_model_a_population(stars_ov1, q_fe=1.0, n_mc=5000, seed=42)
    mb_res = evaluate_model_b_population(stars_ov1, q_fe=1.0)
    mc_res = evaluate_model_c(stars_ov1, ma_stars, n_perm=10000, seed=123)

    # Explicit positive controls: GD 61 (Farihi 2013) and WD 1425+540 (Xu 2017 Model 1)
    # Check both their deduplicated rows and their canonical literature rows
    controls: Dict[str, Dict] = {}
    for label, star_sub, paper_sub in [
        ("GD 61 (Farihi 2013 canonical)", "GD 61", "Farihi 2013"),
        ("WD 1425+540 (Xu 2017 Model 1 canonical)", "WD 1425+540 (Model 1)", "Xu 2017"),
    ]:
        matches = [w for w in stars_all_rows if star_sub in w.star and paper_sub in w.paper]
        if matches:
            w = matches[0]
            r_feo = evaluate_model_a_star(w, q_fe=1.0, n_mc=5000, rng=np.random.default_rng(77))
            r_fe25 = evaluate_model_a_star(w, q_fe=0.25, n_mc=5000, rng=np.random.default_rng(77))
            r_co = evaluate_model_a_star(w, q_fe=1.0, n_mc=5000, rng=np.random.default_rng(77), include_c_as_co=True)
            controls[label] = {
                "star": w.star,
                "paper": w.paper,
                "atmosphere": w.atmosphere,
                "teff": w.teff,
                "logg": w.logg,
                "abund": w.abund,
                "err": w.err,
                "tau_o_over_tau_fe": r_feo.tau_o_over_tau_fe,
                "log10_tau_fe": r_feo.log10_tau_fe,
                "f_o_ex_buildup_FeO": r_feo.f_o_ex_buildup,
                "f_o_ex_ss_FeO": r_feo.f_o_ex_ss,
                "f_o_ex_dec1_FeO": r_feo.f_o_ex_dec1,
                "f_o_ex_dec2_FeO": r_feo.f_o_ex_dec2,
                "f_h2o_ss_FeO": r_feo.f_h2o_ss,
                "f_h2o_ss_FeO_ci68": [r_feo.f_h2o_ss_lo, r_feo.f_h2o_ss_hi],
                "z_o_ss_FeO": r_feo.z_o_ss,
                "phi_min_to_erase_FeO": r_feo.phi_min_to_erase,
                "f_h2o_ss_EarthCore_qFe025": r_fe25.f_h2o_ss,
                "z_o_ss_EarthCore_qFe025": r_fe25.z_o_ss,
                "f_o_ex_ss_FeO_minus_CO": r_co.f_o_ex_ss,
                "f_h2o_ss_FeO_minus_CO": r_co.f_h2o_ss,
            }

    # Sensitivity analyses
    sensitivities: Dict[str, Dict] = {}

    # 1. Oxidation state q_Fe in {0.0, 0.25, 1.5}
    for q_fe_val, tag in [(0.0, "qFe_0.0_metallic_core"), (0.25, "qFe_0.25_earth_like"), (1.5, "qFe_1.5_Fe2O3")]:
        _, ma_q = evaluate_model_a_population(stars_ov1, q_fe=q_fe_val, n_mc=2000, seed=42)
        mb_q = evaluate_model_b_population(stars_ov1, q_fe=q_fe_val)
        sensitivities[tag] = {
            "ma_median_f_o_ex_ss": ma_q["median_f_o_ex_ss"],
            "ma_n_z_gt_2": ma_q["n_z_gt_2_ss"],
            "ma_n_z_gt_3": ma_q["n_z_gt_3_ss"],
            "mb_ln_bf_10": mb_q.ln_bf_10,
            "mb_pi_wet_mean": mb_q.pi_wet_mean,
            "mb_pi_wet_ci68": [mb_q.pi_wet_lo, mb_q.pi_wet_hi],
        }

    # 2. Overshoot ov=0.0
    ma_ov0_stars, ma_ov0 = evaluate_model_a_population(stars_ov0, q_fe=1.0, n_mc=2000, seed=42)
    mb_ov0 = evaluate_model_b_population(stars_ov0, q_fe=1.0)
    mc_ov0 = evaluate_model_c(stars_ov0, ma_ov0_stars, n_perm=5000, seed=123)
    sensitivities["koester_ov0.0"] = {
        "ma_median_f_o_ex_ss": ma_ov0["median_f_o_ex_ss"],
        "ma_n_z_gt_2": ma_ov0["n_z_gt_2_ss"],
        "mb_ln_bf_10": mb_ov0.ln_bf_10,
        "mb_pi_wet_mean": mb_ov0.pi_wet_mean,
        "mc_delta_db_minus_hot_da": mc_ov0.delta_db_minus_hot_da,
        "mc_p_perm_db_gt_hot_da": mc_ov0.p_perm_db_gt_hot_da,
    }

    # 3. Strict Koester 2020 in-grid only (excludes Teff > 20,000 K DAs and edge DBs)
    stars_ingrid = [w for w in stars_ov1 if w.tau_in_grid and "2013" not in w.tau_source]
    ma_ig_stars, ma_ig = evaluate_model_a_population(stars_ingrid, q_fe=1.0, n_mc=2000, seed=42)
    mb_ig = evaluate_model_b_population(stars_ingrid, q_fe=1.0)
    mc_ig = evaluate_model_c(stars_ingrid, ma_ig_stars, n_perm=5000, seed=123)
    sensitivities["strict_koester2020_in_grid"] = {
        "n_stars": len(stars_ingrid),
        "ma_median_f_o_ex_ss": ma_ig["median_f_o_ex_ss"],
        "ma_n_z_gt_2": ma_ig["n_z_gt_2_ss"],
        "mb_ln_bf_10": mb_ig.ln_bf_10,
        "mb_pi_wet_mean": mb_ig.pi_wet_mean,
        "mc_delta_db_minus_hot_da": mc_ig.delta_db_minus_hot_da,
        "mc_p_perm_db_gt_hot_da": mc_ig.p_perm_db_gt_hot_da,
    }

    # 4. PEWDD literature-tabulated sinking times (subset where all 4 O,Mg,Si,Fe present)
    stars_pewdd_tau = [
        w for w in stars_ov1 if all(el in w.pewdd_log10_tau for el in ("O", "Mg", "Si", "Fe"))
    ]
    if len(stars_pewdd_tau) >= 5:
        _, ma_pt = evaluate_model_a_population(stars_pewdd_tau, q_fe=1.0, n_mc=2000, seed=42, use_pewdd_tau=True)
        mb_pt = evaluate_model_b_population(stars_pewdd_tau, q_fe=1.0, use_pewdd_tau=True)
        sensitivities["pewdd_tabulated_tau_subset"] = {
            "n_stars": len(stars_pewdd_tau),
            "ma_median_f_o_ex_ss": ma_pt["median_f_o_ex_ss"],
            "ma_n_z_gt_2": ma_pt["n_z_gt_2_ss"],
            "mb_ln_bf_10": mb_pt.ln_bf_10,
            "mb_pi_wet_mean": mb_pt.pi_wet_mean,
        }

    # 5. Deduct C as CO where measured
    _, ma_co = evaluate_model_a_population(stars_ov1, q_fe=1.0, n_mc=2000, seed=42, include_c_as_co=True)
    sensitivities["deduct_C_as_CO"] = {
        "ma_median_f_o_ex_ss": ma_co["median_f_o_ex_ss"],
        "ma_n_z_gt_2": ma_co["n_z_gt_2_ss"],
        "ma_n_z_gt_3": ma_co["n_z_gt_3_ss"],
    }

    # 6. Adversarial systematic O-error inflation (+0.10 dex and +0.15 dex in quadrature)
    for extra_err in (0.10, 0.15):
        inflated: List[PollutedWD] = []
        for w in stars_ov1:
            new_err = dict(w.err)
            new_err["O"] = float(np.hypot(w.err["O"], extra_err))
            inflated.append(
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
        _, ma_inf = evaluate_model_a_population(inflated, q_fe=1.0, n_mc=2000, seed=42)
        mb_inf = evaluate_model_b_population(inflated, q_fe=1.0)
        sensitivities[f"adversarial_sigmaO_plus_{extra_err:.2f}dex"] = {
            "ma_n_z_gt_2": ma_inf["n_z_gt_2_ss"],
            "ma_n_z_gt_3": ma_inf["n_z_gt_3_ss"],
            "mb_ln_bf_10": mb_inf.ln_bf_10,
            "mb_pi_wet_mean": mb_inf.pi_wet_mean,
            "mb_n_pwet_gt_09": mb_inf.n_stars_p_wet_gt_09,
        }

    # Top wet candidates ranked by Model B log_bf_star
    mb_by_gaia = {s.gaia_id: s for s in mb_res.stars}
    ma_by_gaia = {r.gaia_id: r for r in ma_stars}
    top_candidates = []
    for s in sorted(mb_res.stars, key=lambda x: x.log_bf_star, reverse=True)[:15]:
        r = ma_by_gaia[s.gaia_id]
        top_candidates.append(
            {
                "star": s.star,
                "gaia_id": s.gaia_id,
                "atmosphere": s.atmosphere,
                "is_hot_da": s.is_hot_da,
                "teff": r.teff,
                "logg": r.logg,
                "f_o_ex_ss": round(r.f_o_ex_ss, 4),
                "f_h2o_ss": round(r.f_h2o_ss, 4),
                "z_o_ss": round(r.z_o_ss, 3),
                "phi_min_to_erase": round(r.phi_min_to_erase, 3) if r.phi_min_to_erase is not None else None,
                "mb_log_bf_star": round(s.log_bf_star, 3),
                "mb_p_wet_post": round(s.p_wet_post, 4),
                "mb_post_mean_phi_dry": round(s.post_mean_phi_dry, 3),
            }
        )

    out = {
        "data_hashes": {
            "PEWDD_Feb2026.csv": sha256_file(pewdd_csv),
            "DA_diff_ov1.0.txt": sha256_file(koester_dir / "DA_diff_ov1.0.txt"),
            "DB_diff_ov1.0.txt": sha256_file(koester_dir / "DB_diff_ov1.0.txt"),
        },
        "sample_counts": {
            "unique_stars": len(stars_ov1),
            "n_hot_da": mc_res.n_hot_da,
            "n_cool_da": mc_res.n_cool_da,
            "n_db": mc_res.n_db,
        },
        "positive_controls": controls,
        "primary_model_a": ma_summary,
        "primary_model_b": {
            "ln_bf_10": mb_res.ln_bf_10,
            "pi_wet_map": mb_res.pi_wet_map,
            "pi_wet_mean": mb_res.pi_wet_mean,
            "pi_wet_ci68": [mb_res.pi_wet_lo, mb_res.pi_wet_hi],
            "p_ss_map_dry": mb_res.p_ss_map_dry,
            "mean_phi_map_dry": mb_res.mean_phi_map_dry,
            "p_ss_map_wet": mb_res.p_ss_map_wet,
            "mean_phi_map_wet": mb_res.mean_phi_map_wet,
            "n_stars_p_wet_gt_05": mb_res.n_stars_p_wet_gt_05,
            "n_stars_p_wet_gt_09": mb_res.n_stars_p_wet_gt_09,
        },
        "primary_model_c": asdict(mc_res),
        "top_15_candidates": top_candidates,
        "sensitivities": sensitivities,
    }
    output_json.parent.mkdir(parents=True, exist_ok=True)
    output_json.write_text(json.dumps(out, indent=2), encoding="utf-8")
    return out


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    res = run_full_analysis(root, root / "results" / "unblinded_results.json")
    print(json.dumps(res, indent=2))
