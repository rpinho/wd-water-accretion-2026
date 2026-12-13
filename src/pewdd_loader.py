"""PEWDD loader and deterministic star deduplicator.

Reads PEWDD_Feb2026.csv, extracts stars with numeric O, Mg, Si, Fe detections
plus Teff, logg, atmosphere, and optional Ca, Al, C, IR excess, and PEWDD
tabulated sinking times. Deduplicates multiple literature entries per
Gaia_designation using a strictly abundance-blind, pre-registered rule.
"""

from __future__ import annotations

import csv
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, List, Optional

from .koester_grid import DiffusionTimescaleProvider

DEFAULT_ERR_DEX = 0.15
SECONDS_PER_YEAR = 31557600.0  # Julian year (365.25 * 86400 s)


@dataclass(frozen=True)
class PollutedWD:
    star: str
    paper: str
    paper_year: int
    gaia_id: str
    atmosphere: str  # "H" (DA/DAZ) or "He" (DB/DBZ/DZ)
    teff: float
    logg: float
    abund: Dict[str, float]  # log10(X / H(e)) for O, Mg, Si, Fe (+ optional Ca, Al, C)
    err: Dict[str, float]  # 1-sigma uncertainty in dex
    err_imputed: Dict[str, bool]
    log10_tau: Dict[str, float]  # Koester log10(tau / yr)
    tau_in_grid: bool
    tau_source: str
    pewdd_log10_tau: Dict[str, float]  # PEWDD tabulated log10(tau / yr) when present
    has_ir_excess: Optional[bool]  # True, False, or None if unreported
    is_hot_da: bool  # atmosphere == "H" and teff >= 12000 K


def _parse_float(val: str) -> Optional[float]:
    v = (val or "").strip()
    if not v or v.startswith("<") or v.startswith(">"):
        return None
    try:
        return float(v)
    except ValueError:
        return None


def _parse_year(paper: str) -> int:
    matches = re.findall(r"(19\d{2}|20\d{2})", paper or "")
    return int(matches[-1]) if matches else 0


def _parse_ir_excess(val: str) -> Optional[bool]:
    v = (val or "").strip().lower()
    if not v:
        return None
    if v in ("1", "y", "yes", "true", "ir", "dust", "disk"):
        return True
    if v in ("0", "n", "no", "false", "none"):
        return False
    # PEWDD often uses "1" / "0" or descriptive strings
    if "no" in v or "upper" in v:
        return False
    return True


def load_pewdd_sample(
    csv_path: Path,
    tau_provider: DiffusionTimescaleProvider,
    deduplicate: bool = True,
) -> List[PollutedWD]:
    """Load stars with numeric O, Mg, Si, Fe detections from PEWDD.

    Pre-registered abundance-blind deduplication rule (per Gaia_designation):
    1. Prefer rows with more measured elements among {O, Mg, Si, Fe, Ca, Al}.
    2. Prefer rows with explicit numeric uncertainties on all 4 core elements {O, Mg, Si, Fe}.
    3. Prefer the most recent publication year.
    4. Deterministic lexicographical tie-break on (paper, star).
    """
    candidates: List[PollutedWD] = []
    with open(csv_path, "r", encoding="utf-8", newline="") as f:
        reader = csv.DictReader(f)
        for row in reader:
            atm = (row.get("atmosphere") or "").strip()
            if atm not in ("H", "He"):
                continue
            teff = _parse_float(row.get("T_eff", ""))
            logg = _parse_float(row.get("logg", ""))
            if teff is None or logg is None:
                continue

            core = {}
            core_err = {}
            core_imp = {}
            for el in ("O", "Mg", "Si", "Fe"):
                v = _parse_float(row.get(f"log({el}/H(e))", ""))
                e = _parse_float(row.get(f"log({el}/H(e))e", ""))
                # PEWDD encodes upper limits with error == -1 (any e < 0 is an upper limit, NOT a detection!)
                if v is None or (e is not None and e < 0.0):
                    break
                core[el] = v
                if e is not None and e > 0.0:
                    core_err[el] = e
                    core_imp[el] = False
                else:
                    core_err[el] = DEFAULT_ERR_DEX
                    core_imp[el] = True
            if len(core) < 4:
                continue

            abund = dict(core)
            err: Dict[str, float] = dict(core_err)
            err_imputed: Dict[str, bool] = dict(core_imp)
            for el in ("Ca", "Al", "C"):
                v = _parse_float(row.get(f"log({el}/H(e))", ""))
                e = _parse_float(row.get(f"log({el}/H(e))e", ""))
                if v is not None and not (e is not None and e < 0.0):
                    abund[el] = v
                    if e is not None and e > 0.0:
                        err[el] = e
                        err_imputed[el] = False
                    else:
                        err[el] = DEFAULT_ERR_DEX
                        err_imputed[el] = True

            pewdd_tau: Dict[str, float] = {}
            for el in ("O", "Mg", "Si", "Fe", "Ca", "Al", "C"):
                t_val = _parse_float(row.get(f"Sinking_time_{el}", ""))
                if t_val is not None and t_val > 0:
                    import math
                    # PEWDD tabulates Sinking_time_* in seconds; convert to Julian years
                    pewdd_tau[el] = math.log10(t_val / SECONDS_PER_YEAR)

            tau_res = tau_provider.get(atm, teff, logg)
            gaia_id = (row.get("Gaia_designation") or "").strip()
            star = (row.get("Star") or "").strip()
            paper = (row.get("Paper") or "").strip()
            if not gaia_id:
                gaia_id = f"NO_GAIA::{star}"

            candidates.append(
                PollutedWD(
                    star=star,
                    paper=paper,
                    paper_year=_parse_year(paper),
                    gaia_id=gaia_id,
                    atmosphere=atm,
                    teff=teff,
                    logg=logg,
                    abund=abund,
                    err=err,
                    err_imputed=err_imputed,
                    log10_tau=tau_res.log10_tau,
                    tau_in_grid=tau_res.in_grid,
                    tau_source=tau_res.source,
                    pewdd_log10_tau=pewdd_tau,
                    has_ir_excess=_parse_ir_excess(row.get("infrared_excess", "")),
                    is_hot_da=(atm == "H" and teff >= 12000.0),
                )
            )

    if not deduplicate:
        return candidates

    by_gaia: Dict[str, List[PollutedWD]] = {}
    for wd in candidates:
        by_gaia.setdefault(wd.gaia_id, []).append(wd)

    selected: List[PollutedWD] = []
    for gaia_id in sorted(by_gaia.keys()):
        group = by_gaia[gaia_id]
        best = max(
            group,
            key=lambda w: (
                sum(1 for el in ("O", "Mg", "Si", "Fe", "Ca", "Al") if el in w.abund),
                int(all(not w.err_imputed[el] for el in ("O", "Mg", "Si", "Fe"))),
                w.paper_year,
                w.paper,
                w.star,
            ),
        )
        selected.append(best)
    return selected
