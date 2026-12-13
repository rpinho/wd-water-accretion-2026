"""Model B: Hierarchical Bayesian population model marginalizing accretion phase.

Jointly models photospheric (log(Mg/Si), log(Fe/Si), log(O/Si)) with exact
correlated measurement covariance, Gauss-Hermite marginalization over latent
parent-body rocky composition (Mg/Si, Fe/Si), and grid marginalization over
declining-phase duration phi = t_dec / tau_Fe and intrinsic water excess w.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Dict, List, Tuple

import numpy as np
from scipy.special import logsumexp

from .pewdd_loader import PollutedWD

LN10 = float(np.log(10.0))

# 7-point Gauss-Hermite quadrature for standard normal N(0, 1)
_GH_X, _GH_W = np.polynomial.hermite.hermgauss(7)
_STD_NODES = _GH_X * np.sqrt(2.0)
_STD_LOGW = np.log(_GH_W / np.sqrt(np.pi))

# 2D tensor grid of 49 nodes for (z_Mg, z_Fe)
_Z_MG, _Z_FE = np.meshgrid(_STD_NODES, _STD_NODES, indexing="ij")
_Z_MG_FLAT = _Z_MG.ravel()
_Z_FE_FLAT = _Z_FE.ravel()
_LOGW_2D = (_STD_LOGW[:, None] + _STD_LOGW[None, :]).ravel()


@dataclass(frozen=True)
class ModelBStarPosterior:
    star: str
    gaia_id: str
    atmosphere: str
    is_hot_da: bool
    log_lik_dry: float
    log_lik_wet: float
    log_bf_star: float  # log P(y_i | wet) - log P(y_i | dry) at MAP population params
    p_wet_post: float
    post_mean_phi_dry: float
    post_mean_phi_wet: float
    post_mean_w_given_wet: float


@dataclass(frozen=True)
class ModelBPopulationResult:
    ln_bf_10: float  # ln P(data | wet+async) - ln P(data | dry+async)
    pi_wet_map: float
    pi_wet_mean: float
    pi_wet_lo: float
    pi_wet_hi: float
    p_ss_map_dry: float
    mean_phi_map_dry: float
    p_ss_map_wet: float
    mean_phi_map_wet: float
    n_stars_p_wet_gt_05: int
    n_stars_p_wet_gt_09: int
    stars: List[ModelBStarPosterior]


def _star_log_likelihood_grid(
    wd: PollutedWD,
    phi_grid: np.ndarray,
    w_grid: np.ndarray,
    q_fe: float = 1.0,
    mu_mg: float = 0.02,
    s_mg: float = 0.25,
    mu_fe: float = -0.05,
    s_fe: float = 0.40,
    use_pewdd_tau: bool = False,
) -> np.ndarray:
    """Compute log p(y_i | phi, w) on (n_phi, n_w) grid via 2D Gauss-Hermite over (Mg/Si, Fe/Si)."""
    log10_tau = dict(wd.log10_tau)
    if use_pewdd_tau and all(el in wd.pewdd_log10_tau for el in ("O", "Mg", "Si", "Fe")):
        for el, v in wd.pewdd_log10_tau.items():
            log10_tau[el] = v

    # Observed photospheric log10 ratios relative to Si
    y = np.array(
        [
            wd.abund["Mg"] - wd.abund["Si"],
            wd.abund["Fe"] - wd.abund["Si"],
            wd.abund["O"] - wd.abund["Si"],
        ],
        dtype=float,
    )

    # Exact 3x3 measurement covariance including shared Si error
    s_si2 = wd.err["Si"] ** 2
    cov = np.array(
        [
            [wd.err["Mg"] ** 2 + s_si2, s_si2, s_si2],
            [s_si2, wd.err["Fe"] ** 2 + s_si2, s_si2],
            [s_si2, s_si2, wd.err["O"] ** 2 + s_si2],
        ],
        dtype=float,
    )
    inv_cov = np.linalg.inv(cov)
    sign, logdet = np.linalg.slogdet(cov)
    if sign <= 0:
        raise ValueError(f"Non-PD covariance for {wd.star}")
    const_norm = -0.5 * (3.0 * np.log(2.0 * np.pi) + logdet)

    # Tau ratios and differential decay rates per unit phi = t_dec / tau_Fe
    tau_fe = 10.0 ** log10_tau["Fe"]
    tau_si = 10.0 ** log10_tau["Si"]
    tau_mg = 10.0 ** log10_tau["Mg"]
    tau_o = 10.0 ** log10_tau["O"]

    dlog_tau = np.array(
        [
            log10_tau["Mg"] - log10_tau["Si"],
            log10_tau["Fe"] - log10_tau["Si"],
            log10_tau["O"] - log10_tau["Si"],
        ],
        dtype=float,
    )
    # Decay coefficient c_X such that delta_log10(n_X/n_Si) = -phi * c_X
    c_decay = np.array(
        [
            (tau_fe / tau_mg - tau_fe / tau_si) / LN10,
            (1.0 - tau_fe / tau_si) / LN10,
            (tau_fe / tau_o - tau_fe / tau_si) / LN10,
        ],
        dtype=float,
    )

    # Minor oxides CaO + Al2O3 contribution to O_rock / Si
    # Computed at each phi using measured Ca, Al if available; else CI chondritic 0.186
    has_ca = "Ca" in wd.abund
    has_al = "Al" in wd.abund
    r_minor_phi = np.zeros(len(phi_grid), dtype=float)
    if has_ca:
        tau_ca = 10.0 ** log10_tau["Ca"]
        c_ca = (tau_fe / tau_ca - tau_fe / tau_si) / LN10
        log_ca_si_ss = (wd.abund["Ca"] - wd.abund["Si"]) - (log10_tau["Ca"] - log10_tau["Si"])
        r_minor_phi += 1.0 * (10.0 ** np.clip(log_ca_si_ss + phi_grid * c_ca, -4.0, 1.0))
    else:
        r_minor_phi += 0.060  # CI Ca/Si
    if has_al:
        tau_al = 10.0 ** log10_tau["Al"]
        c_al = (tau_fe / tau_al - tau_fe / tau_si) / LN10
        log_al_si_ss = (wd.abund["Al"] - wd.abund["Si"]) - (log10_tau["Al"] - log10_tau["Si"])
        r_minor_phi += 1.5 * (10.0 ** np.clip(log_al_si_ss + phi_grid * c_al, -4.0, 1.0))
    else:
        r_minor_phi += 1.5 * 0.084  # CI Al/Si

    # Latent rocky composition nodes (49 nodes)
    log_r_mg = mu_mg + s_mg * _Z_MG_FLAT  # (49,)
    log_r_fe = mu_fe + s_fe * _Z_FE_FLAT  # (49,)
    r_mg = 10.0 ** log_r_mg
    r_fe = 10.0 ** log_r_fe
    base_o_rock = 2.0 + r_mg + q_fe * r_fe  # (49,)

    n_phi = len(phi_grid)
    n_w = len(w_grid)
    log_1_plus_w = np.log10(1.0 + w_grid)  # (n_w,)

    # Vectorized evaluation over (n_phi, 49, n_w)
    log_o_rock_nodes = np.log10(base_o_rock[None, :] + r_minor_phi[:, None])  # (n_phi, 49)

    pred_mg = log_r_mg[None, :] + dlog_tau[0] - phi_grid[:, None] * c_decay[0]  # (n_phi, 49)
    pred_fe = log_r_fe[None, :] + dlog_tau[1] - phi_grid[:, None] * c_decay[1]  # (n_phi, 49)
    res_mg = y[0] - pred_mg  # (n_phi, 49)
    res_fe = y[1] - pred_fe  # (n_phi, 49)

    # (n_phi, 49, n_w)
    pred_o = (
        log_o_rock_nodes[:, :, None]
        + log_1_plus_w[None, None, :]
        + dlog_tau[2]
        - phi_grid[:, None, None] * c_decay[2]
    )
    res_o = y[2] - pred_o

    q00 = (
        inv_cov[0, 0] * (res_mg ** 2)
        + inv_cov[1, 1] * (res_fe ** 2)
        + 2.0 * inv_cov[0, 1] * res_mg * res_fe
    )  # (n_phi, 49)
    q02 = 2.0 * (inv_cov[0, 2] * res_mg + inv_cov[1, 2] * res_fe)  # (n_phi, 49)
    quad = q00[:, :, None] + q02[:, :, None] * res_o + inv_cov[2, 2] * (res_o ** 2)  # (n_phi, 49, n_w)

    log_integrand = const_norm - 0.5 * quad + _LOGW_2D[None, :, None]
    return logsumexp(log_integrand, axis=1)


def _phi_prior_log_weights(
    phi_grid: np.ndarray,
    log10_tau_fe: float,
    p_ss: float,
    mean_phi: float,
) -> np.ndarray:
    """Prior over declining-phase duration phi = t_dec / tau_Fe.

    For stars with very short sinking times (log10_tau_Fe < 0, i.e. < 1 yr,
    radiative hot DAs), accretion must be ongoing so phi = 0 with prob 1.
    For stars with log10_tau_Fe >= 0 (cool DAs and DBs), mixture of steady state
    (prob p_ss at phi=0) and exponential declining phase with mean mean_phi.
    """
    n_phi = len(phi_grid)
    if log10_tau_fe < 0.0:
        lw = np.full(n_phi, -1e9, dtype=float)
        lw[0] = 0.0
        return lw

    w = np.zeros(n_phi, dtype=float)
    w[0] = p_ss
    if n_phi > 1:
        pos = np.exp(-phi_grid[1:] / mean_phi)
        pos /= np.sum(pos)
        w[1:] = (1.0 - p_ss) * pos
    return np.log(np.maximum(w, 1e-300))


def _active_log10_tau_fe(wd: PollutedWD, use_pewdd_tau: bool) -> float:
    """Return active log10(tau_Fe / yr), respecting use_pewdd_tau when available."""
    if use_pewdd_tau and all(el in wd.pewdd_log10_tau for el in ("O", "Mg", "Si", "Fe")):
        return float(wd.pewdd_log10_tau["Fe"])
    return float(wd.log10_tau["Fe"])


def evaluate_model_b_population(
    stars: List[PollutedWD],
    q_fe: float = 1.0,
    use_pewdd_tau: bool = False,
) -> ModelBPopulationResult:
    """Run hierarchical Bayesian population inference over dry+async vs wet+async."""
    phi_grid = np.linspace(0.0, 5.0, 21)  # step 0.25 tau_Fe
    # w = O_excess / O_rock: w=0 is dry; wet grid spans 0.10 to 5.0 (f_H2O ~ 3% to 60%)
    w_wet_grid = np.logspace(-1.0, 0.7, 15)
    w_grid = np.concatenate([[0.0], w_wet_grid])
    # Uniform prior on log10(w) over wet grid
    log_w_prior_wet = -np.log(len(w_wet_grid))

    # Precompute per-star log-likelihood grids: shape (n_stars, n_phi, n_w)
    ll_grids = np.stack(
        [
            _star_log_likelihood_grid(wd, phi_grid, w_grid, q_fe=q_fe, use_pewdd_tau=use_pewdd_tau)
            for wd in stars
        ],
        axis=0,
    )
    tau_fe_arr = np.array([_active_log10_tau_fe(wd, use_pewdd_tau) for wd in stars], dtype=float)

    # Hyperparameter grid for asynchronous declining-phase population prior
    p_ss_grid = np.array([0.05, 0.20, 0.40, 0.60, 0.80, 0.95], dtype=float)
    mean_phi_grid = np.array([0.5, 1.0, 1.5, 2.5, 4.0], dtype=float)
    pi_wet_grid = np.linspace(0.0, 1.0, 41)

    n_stars = len(stars)
    n_pss = len(p_ss_grid)
    n_mphi = len(mean_phi_grid)
    n_pi = len(pi_wet_grid)

    log_ev_dry_grid = np.empty((n_pss, n_mphi), dtype=float)
    log_ev_wet_grid = np.empty((n_pss, n_mphi, n_pi), dtype=float)

    # Store per-star dry/wet marginal log-likelihoods for each (p_ss, mean_phi)
    star_ll_dry_all = np.empty((n_pss, n_mphi, n_stars), dtype=float)
    star_ll_wet_all = np.empty((n_pss, n_mphi, n_stars), dtype=float)

    for i_p, p_ss in enumerate(p_ss_grid):
        for i_m, m_phi in enumerate(mean_phi_grid):
            # Build (n_stars, n_phi) prior log-weights
            lw_phi = np.stack(
                [_phi_prior_log_weights(phi_grid, tf, p_ss, m_phi) for tf in tau_fe_arr],
                axis=0,
            )  # (n_stars, n_phi)

            # Dry marginal per star: marginalize phi at w=0 (index 0)
            ll_dry = logsumexp(ll_grids[:, :, 0] + lw_phi, axis=1)  # (n_stars,)
            # Wet marginal per star: marginalize phi and w > 0 (indices 1:)
            ll_wet_phi = logsumexp(ll_grids[:, :, 1:] + log_w_prior_wet, axis=2)  # (n_stars, n_phi)
            ll_wet = logsumexp(ll_wet_phi + lw_phi, axis=1)  # (n_stars,)

            star_ll_dry_all[i_p, i_m] = ll_dry
            star_ll_wet_all[i_p, i_m] = ll_wet

            log_ev_dry_grid[i_p, i_m] = float(np.sum(ll_dry))

            # Vectorized population mixture over pi_wet: shape (n_pi, n_stars)
            # Handle endpoints pi=0 and pi=1 cleanly
            mid_pi = pi_wet_grid[1:-1]
            log_1mp = np.log(1.0 - mid_pi)[:, None]
            log_p = np.log(mid_pi)[:, None]
            log_ev_wet_grid[i_p, i_m, 0] = float(np.sum(ll_dry))
            log_ev_wet_grid[i_p, i_m, -1] = float(np.sum(ll_wet))
            mix_mid = np.logaddexp(log_1mp + ll_dry[None, :], log_p + ll_wet[None, :])
            log_ev_wet_grid[i_p, i_m, 1:-1] = np.sum(mix_mid, axis=1)

    # Exact marginal log-evidences integrating uniformly over hyperparameters
    ln_z_dry = float(logsumexp(log_ev_dry_grid) - np.log(n_pss * n_mphi))
    ln_z_wet = float(logsumexp(log_ev_wet_grid) - np.log(n_pss * n_mphi * n_pi))
    ln_bf_10 = ln_z_wet - ln_z_dry

    # Posterior over pi_wet (marginalized over p_ss, mean_phi)
    log_post_pi = logsumexp(log_ev_wet_grid, axis=(0, 1))
    post_pi = np.exp(log_post_pi - logsumexp(log_post_pi))
    pi_wet_mean = float(np.sum(pi_wet_grid * post_pi))
    cdf_pi = np.cumsum(post_pi)
    pi_wet_lo = float(np.interp(0.16, cdf_pi, pi_wet_grid))
    pi_wet_hi = float(np.interp(0.84, cdf_pi, pi_wet_grid))
    pi_wet_map = float(pi_wet_grid[int(np.argmax(post_pi))])

    # MAP hyperparameters under dry and wet models
    ip_d, im_d = np.unravel_index(int(np.argmax(log_ev_dry_grid)), log_ev_dry_grid.shape)
    ip_w, im_w, ipi_w = np.unravel_index(int(np.argmax(log_ev_wet_grid)), log_ev_wet_grid.shape)

    p_ss_map_dry = float(p_ss_grid[ip_d])
    mean_phi_map_dry = float(mean_phi_grid[im_d])
    p_ss_map_wet = float(p_ss_grid[ip_w])
    mean_phi_map_wet = float(mean_phi_grid[im_w])
    pi_for_stars = float(pi_wet_grid[ipi_w])

    # Per-star posteriors evaluated at MAP wet hyperparameters
    star_posts: List[ModelBStarPosterior] = []
    for idx, wd in enumerate(stars):
        lw_phi = _phi_prior_log_weights(
            phi_grid, _active_log10_tau_fe(wd, use_pewdd_tau), p_ss_map_wet, mean_phi_map_wet
        )
        ll_d_phi = ll_grids[idx, :, 0] + lw_phi
        ll_d = float(logsumexp(ll_d_phi))
        post_phi_d = np.exp(ll_d_phi - ll_d)
        mean_phi_d = float(np.sum(phi_grid * post_phi_d))

        ll_w_joint = ll_grids[idx, :, 1:] + lw_phi[:, None] + log_w_prior_wet
        ll_w = float(logsumexp(ll_w_joint))
        post_w_joint = np.exp(ll_w_joint - ll_w)
        mean_phi_w = float(np.sum(phi_grid * np.sum(post_w_joint, axis=1)))
        mean_w = float(np.sum(w_wet_grid * np.sum(post_w_joint, axis=0)))

        if pi_for_stars <= 0.0:
            p_wet_post = 0.0
        elif pi_for_stars >= 1.0:
            p_wet_post = 1.0
        else:
            l1 = np.log(pi_for_stars) + ll_w
            l0 = np.log(1.0 - pi_for_stars) + ll_d
            p_wet_post = float(np.exp(l1 - np.logaddexp(l0, l1)))

        star_posts.append(
            ModelBStarPosterior(
                star=wd.star,
                gaia_id=wd.gaia_id,
                atmosphere=wd.atmosphere,
                is_hot_da=wd.is_hot_da,
                log_lik_dry=ll_d,
                log_lik_wet=ll_w,
                log_bf_star=ll_w - ll_d,
                p_wet_post=p_wet_post,
                post_mean_phi_dry=mean_phi_d,
                post_mean_phi_wet=mean_phi_w,
                post_mean_w_given_wet=mean_w,
            )
        )

    return ModelBPopulationResult(
        ln_bf_10=ln_bf_10,
        pi_wet_map=pi_wet_map,
        pi_wet_mean=pi_wet_mean,
        pi_wet_lo=pi_wet_lo,
        pi_wet_hi=pi_wet_hi,
        p_ss_map_dry=p_ss_map_dry,
        mean_phi_map_dry=mean_phi_map_dry,
        p_ss_map_wet=p_ss_map_wet,
        mean_phi_map_wet=mean_phi_map_wet,
        n_stars_p_wet_gt_05=sum(1 for s in star_posts if s.p_wet_post > 0.5),
        n_stars_p_wet_gt_09=sum(1 for s in star_posts if s.p_wet_post > 0.9),
        stars=star_posts,
    )
