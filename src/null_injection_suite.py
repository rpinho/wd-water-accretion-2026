"""Synthetic null & wet-injection calibration suite (>= 4,000 trials).

Uses ONLY Koester (2020) atmosphere/Teff/logg templates (never real target
abundances) to verify that Models A, B, and C:
  1. Reject dry steady-state and dry asynchronous declining-phase nulls,
  2. Quantify false-positive rates (FPR) under extreme declining-phase settling,
  3. Recover intrinsic water-bearing parent-body injections even in the presence
     of asynchronous declining-phase settling.
"""

from __future__ import annotations

import json
import time
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict
from pathlib import Path
from typing import Dict, List, Tuple

import numpy as np

from .koester_grid import DiffusionTimescaleProvider
from .model_a_stoichiometry import evaluate_model_a_population
from .model_b_hierarchical import evaluate_model_b_population
from .model_c_dadb_crosscheck import evaluate_model_c
from .pewdd_loader import PollutedWD

LN10 = float(np.log(10.0))


def _build_synthetic_templates(tau_provider: DiffusionTimescaleProvider, n_db: int = 50, n_hot_da: int = 18, n_cool_da: int = 7) -> List[Tuple[str, float, float, Dict[str, float]]]:
    """Create realistic (atm, Teff, logg, log10_tau) star templates matching PEWDD demographics without touching abundances."""
    rng = np.random.default_rng(2026)
    templates = []
    # DB stars: Teff 6000-22000 K, logg 7.7-8.4
    for _ in range(n_db):
        teff = float(rng.uniform(7000.0, 21000.0))
        logg = float(rng.uniform(7.8, 8.3))
        res = tau_provider.get("He", teff, logg)
        templates.append(("He", teff, logg, res.log10_tau))
    # Hot DA stars: Teff 12500-24000 K, logg 7.8-8.3
    for _ in range(n_hot_da):
        teff = float(rng.uniform(12500.0, 24000.0))
        logg = float(rng.uniform(7.8, 8.3))
        res = tau_provider.get("H", teff, logg)
        templates.append(("H", teff, logg, res.log10_tau))
    # Cool DA stars: Teff 6000-10500 K, logg 7.8-8.3
    for _ in range(n_cool_da):
        teff = float(rng.uniform(6000.0, 10500.0))
        logg = float(rng.uniform(7.8, 8.3))
        res = tau_provider.get("H", teff, logg)
        templates.append(("H", teff, logg, res.log10_tau))
    return templates


def generate_synthetic_population(
    templates: List[Tuple[str, float, float, Dict[str, float]]],
    rng: np.random.Generator,
    pi_wet: float,
    w_range: Tuple[float, float],
    p_ss: float,
    mean_phi: float,
    q_fe_true: float = 1.0,
    sigma_fe_rock: float = 0.25,
    err_dex: float = 0.12,
) -> List[PollutedWD]:
    """Generate a synthetic polluted WD population with known water fraction and declining-phase distribution."""
    stars: List[PollutedWD] = []
    for i, (atm, teff, logg, log10_tau) in enumerate(templates):
        # Latent parent-body rocky ratios relative to Si
        log_r_mg = float(rng.normal(0.02, 0.15))
        log_r_fe = float(rng.normal(-0.05, sigma_fe_rock))
        r_mg = 10.0 ** log_r_mg
        r_fe = 10.0 ** log_r_fe
        r_ca = 10.0 ** float(rng.normal(np.log10(0.060), 0.12))
        r_al = 10.0 ** float(rng.normal(np.log10(0.084), 0.12))

        o_rock = 2.0 + 1.0 * r_mg + q_fe_true * r_fe + 1.0 * r_ca + 1.5 * r_al
        is_wet = rng.random() < pi_wet
        w = float(10.0 ** rng.uniform(np.log10(w_range[0]), np.log10(w_range[1]))) if is_wet else 0.0
        o_tot = o_rock * (1.0 + w)

        # Declining phase phi = t_dec / tau_Fe (hot radiative DAs always steady-state)
        is_hot_da = (atm == "H" and teff >= 12000.0)
        if is_hot_da or log10_tau["Fe"] < 0.0 or rng.random() < p_ss:
            phi = 0.0
        else:
            phi = float(min(rng.exponential(mean_phi), 5.0))

        # Convert parent-body flux ratios to photospheric log10(X/H(e))
        # Pivot arbitrary Si baseline at -7.5
        base_si = -7.5
        tau_fe = 10.0 ** log10_tau["Fe"]
        tau_si = 10.0 ** log10_tau["Si"]

        true_ratios = {"Si": 1.0, "Mg": r_mg, "Fe": r_fe, "Ca": r_ca, "Al": r_al, "O": o_tot}
        abund = {}
        err = {}
        err_imp = {}
        for el, r_val in true_ratios.items():
            tau_x = 10.0 ** log10_tau[el]
            log_phot_rel_si = (
                np.log10(r_val)
                + (log10_tau[el] - log10_tau["Si"])
                - (phi / LN10) * (tau_fe / tau_x - tau_fe / tau_si)
            )
            abund[el] = float(base_si + log_phot_rel_si + rng.normal(0.0, err_dex))
            err[el] = err_dex
            err_imp[el] = False

        # IR excess correlated with steady state (active disk)
        has_ir = bool(phi == 0.0) if rng.random() < 0.7 else bool(phi > 0.0)

        stars.append(
            PollutedWD(
                star=f"SYN_{i:03d}",
                paper="Synthetic 2026",
                paper_year=2026,
                gaia_id=f"SYN_{i:03d}",
                atmosphere=atm,
                teff=teff,
                logg=logg,
                abund=abund,
                err=err,
                err_imputed=err_imp,
                log10_tau=log10_tau,
                tau_in_grid=True,
                tau_source="synthetic",
                pewdd_log10_tau={},
                has_ir_excess=has_ir,
                is_hot_da=is_hot_da,
            )
        )
    return stars


def _run_chunk(args: Tuple[str, int, int, int, str, Dict]) -> List[Dict[str, float]]:
    scenario_name, start_idx, n_trials, base_seed, koester_dir_str, cfg = args
    tau_provider = DiffusionTimescaleProvider(Path(koester_dir_str), overshoot="1.0")
    templates = _build_synthetic_templates(tau_provider)

    out = []
    for k in range(n_trials):
        trial_seed = base_seed + start_idx + k
        rng = np.random.default_rng(trial_seed)
        pop = generate_synthetic_population(
            templates,
            rng=rng,
            pi_wet=cfg["pi_wet"],
            w_range=cfg["w_range"],
            p_ss=cfg["p_ss"],
            mean_phi=cfg["mean_phi"],
            q_fe_true=cfg.get("q_fe_true", 1.0),
            sigma_fe_rock=cfg.get("sigma_fe_rock", 0.25),
            err_dex=cfg.get("err_dex", 0.12),
        )
        ma_stars, ma_sum = evaluate_model_a_population(pop, q_fe=1.0, n_mc=200, seed=trial_seed, compute_phi_min=False)
        mb = evaluate_model_b_population(pop, q_fe=1.0)
        mc = evaluate_model_c(pop, ma_stars, n_perm=0, seed=trial_seed)
        out.append(
            {
                "ma_med_f_ss": ma_sum["median_f_o_ex_ss"],
                "ma_n_z_gt_2": float(ma_sum["n_z_gt_2_ss"]),
                "ma_n_z_gt_3": float(ma_sum["n_z_gt_3_ss"]),
                "mb_ln_bf_10": mb.ln_bf_10,
                "mb_pi_wet_mean": mb.pi_wet_mean,
                "mb_n_pwet_gt_09": float(mb.n_stars_p_wet_gt_09),
                "mc_delta_db_minus_hot_da": mc.delta_db_minus_hot_da,
                "mc_med_f_hot_da": mc.median_f_o_ex_hot_da,
                "mc_n_hot_da_z_gt_2": float(mc.n_hot_da_z_gt_2),
                "mc_db_rho_fe_mg": mc.db_rho_f_vs_fe_mg,
            }
        )
    return out


def run_null_injection_suite(
    koester_dir: Path,
    output_json: Path,
    n_workers: int = 3,
) -> Dict:
    """Run 4,500 synthetic null & wet-injection trials across 5 scenarios."""
    t0 = time.time()
    scenarios = {
        "null_dry_steady": {
            "n_trials": 1000,
            "seed": 100000,
            "pi_wet": 0.0,
            "w_range": (0.5, 1.5),
            "p_ss": 1.0,
            "mean_phi": 0.5,
            "sigma_fe_rock": 0.25,
        },
        "null_dry_async_moderate": {
            "n_trials": 1000,
            "seed": 200000,
            "pi_wet": 0.0,
            "w_range": (0.5, 1.5),
            "p_ss": 0.4,
            "mean_phi": 1.5,
            "sigma_fe_rock": 0.25,
        },
        "null_dry_async_extreme": {
            "n_trials": 1000,
            "seed": 300000,
            "pi_wet": 0.0,
            "w_range": (0.5, 1.5),
            "p_ss": 0.1,
            "mean_phi": 2.5,
            "sigma_fe_rock": 0.40,
        },
        "inj_wet_moderate_async": {
            "n_trials": 750,
            "seed": 400000,
            "pi_wet": 0.30,
            "w_range": (0.4, 1.5),
            "p_ss": 0.5,
            "mean_phi": 1.0,
            "sigma_fe_rock": 0.25,
        },
        "inj_wet_strong_async": {
            "n_trials": 750,
            "seed": 500000,
            "pi_wet": 0.50,
            "w_range": (0.8, 2.5),
            "p_ss": 0.4,
            "mean_phi": 1.5,
            "sigma_fe_rock": 0.25,
        },
    }

    summary_all: Dict[str, Dict] = {}
    total_trials = 0

    for name, cfg in scenarios.items():
        n_trials = cfg["n_trials"]
        total_trials += n_trials
        chunk_size = max(1, (n_trials + n_workers - 1) // n_workers)
        tasks = []
        for w_idx in range(n_workers):
            start = w_idx * chunk_size
            cnt = min(chunk_size, n_trials - start)
            if cnt > 0:
                tasks.append((name, start, cnt, cfg["seed"], str(koester_dir), cfg))

        rows: List[Dict[str, float]] = []
        if n_workers > 1 and len(tasks) > 1:
            with ProcessPoolExecutor(max_workers=n_workers) as ex:
                for res in ex.map(_run_chunk, tasks):
                    rows.extend(res)
        else:
            for t in tasks:
                rows.extend(_run_chunk(t))

        def arr(key: str) -> np.ndarray:
            return np.array([r[key] for r in rows], dtype=float)

        ln_bf = arr("mb_ln_bf_10")
        pi_hat = arr("mb_pi_wet_mean")
        ma_nz2 = arr("ma_n_z_gt_2")
        mc_delta = arr("mc_delta_db_minus_hot_da")
        mc_hot_z2 = arr("mc_n_hot_da_z_gt_2")
        mc_rho_fe = arr("mc_db_rho_fe_mg")

        summary_all[name] = {
            "n_trials": len(rows),
            "true_pi_wet": cfg["pi_wet"],
            "true_p_ss": cfg["p_ss"],
            "true_mean_phi": cfg["mean_phi"],
            "model_a": {
                "median_f_o_ex_ss_p50": float(np.median(arr("ma_med_f_ss"))),
                "n_z_gt_2_p50": float(np.median(ma_nz2)),
                "n_z_gt_2_p95": float(np.percentile(ma_nz2, 95)),
                "fpr_or_tpr_n_z_gt_2_ge_10": float(np.mean(ma_nz2 >= 10)),
            },
            "model_b": {
                "ln_bf_10_p50": float(np.median(ln_bf)),
                "ln_bf_10_p95": float(np.percentile(ln_bf, 95)),
                "ln_bf_10_p99": float(np.percentile(ln_bf, 99)),
                "frac_ln_bf_gt_5": float(np.mean(ln_bf > 5.0)),
                "frac_ln_bf_gt_10": float(np.mean(ln_bf > 10.0)),
                "pi_wet_mean_p50": float(np.median(pi_hat)),
                "pi_wet_mean_p05": float(np.percentile(pi_hat, 5)),
                "pi_wet_mean_p95": float(np.percentile(pi_hat, 95)),
            },
            "model_c": {
                "delta_db_minus_hot_da_p50": float(np.median(mc_delta)),
                "med_f_hot_da_p50": float(np.median(arr("mc_med_f_hot_da"))),
                "hot_da_n_z_gt_2_p50": float(np.median(mc_hot_z2)),
                "hot_da_frac_n_z_gt_2_ge_3": float(np.mean(mc_hot_z2 >= 3)),
                "db_rho_fe_mg_p50": float(np.median(mc_rho_fe)),
            },
        }

    result = {
        "total_trials": total_trials,
        "elapsed_sec": round(time.time() - t0, 2),
        "scenarios": summary_all,
    }
    output_json.parent.mkdir(parents=True, exist_ok=True)
    output_json.write_text(json.dumps(result, indent=2), encoding="utf-8")
    return result


if __name__ == "__main__":
    root = Path(__file__).resolve().parent.parent
    res = run_null_injection_suite(
        koester_dir=root / "data" / "raw" / "koester2020",
        output_json=root / "results" / "null_injection_4500.json",
        n_workers=4,
    )
    print(json.dumps(res, indent=2))
