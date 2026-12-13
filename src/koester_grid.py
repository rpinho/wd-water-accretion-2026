"""Koester (2020) and Koester (2013) white dwarf diffusion timescale interpolator.

Strictly parses ONLY the 'Diffusion time scales' tables (log10(taudiff[yrs]))
and ignores the 'Diffusion velocities' tables in the same Kiel files.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Tuple

import numpy as np

ELEMENT_Z: Dict[str, int] = {
    "C": 6,
    "N": 7,
    "O": 8,
    "Na": 11,
    "Mg": 12,
    "Al": 13,
    "Si": 14,
    "Ca": 20,
    "Fe": 26,
}


@dataclass(frozen=True)
class DiffusionResult:
    log10_tau: Dict[str, float]  # log10(tau / yr)
    in_grid: bool
    source: str


class Koester2020Grid:
    """Bilinear interpolator in (logg, Teff) for Koester (2020) diffusion timescales."""

    def __init__(self, path: Path) -> None:
        self.path = Path(path)
        self.table, self.loggs, self.teffs = self._parse(self.path)

    @staticmethod
    def _parse(path: Path) -> Tuple[Dict[Tuple[float, float, int], float], np.ndarray, np.ndarray]:
        data: Dict[Tuple[float, float, int], float] = {}
        in_tau = False
        cur_logg = None
        cur_teffs = []
        with open(path, "r", encoding="utf-8") as f:
            for line in f:
                if "Diffusion time scales" in line:
                    in_tau = True
                    cur_logg = None
                    cur_teffs = []
                elif "Diffusion velocities" in line:
                    in_tau = False
                    cur_logg = None
                    cur_teffs = []
                elif in_tau and "log g =" in line:
                    cur_logg = float(line.split("log g =")[1].split()[0])
                elif in_tau and line.strip().startswith("Z "):
                    cur_teffs = [float(x) for x in line.strip().split()[1:]]
                elif in_tau and cur_logg is not None and cur_teffs:
                    toks = line.strip().split()
                    if toks and toks[0].isdigit() and len(toks) == len(cur_teffs) + 1:
                        z = int(toks[0])
                        for t, v in zip(cur_teffs, toks[1:]):
                            data[(cur_logg, t, z)] = float(v)
        if not data:
            raise ValueError(f"No diffusion timescale entries parsed from {path}")
        loggs = np.array(sorted({k[0] for k in data}), dtype=float)
        teffs = np.array(sorted({k[1] for k in data}), dtype=float)
        return data, loggs, teffs

    def interpolate(self, teff: float, logg: float, elements=None) -> DiffusionResult:
        if elements is None:
            elements = ("O", "Mg", "Si", "Fe", "Ca", "Al", "C")
        in_grid = bool(
            self.teffs[0] <= teff <= self.teffs[-1]
            and self.loggs[0] <= logg <= self.loggs[-1]
        )
        t_clamped = float(np.clip(teff, self.teffs[0], self.teffs[-1]))
        g_clamped = float(np.clip(logg, self.loggs[0], self.loggs[-1]))

        # Find bracketing indices
        it = int(np.searchsorted(self.teffs, t_clamped, side="right")) - 1
        it = max(0, min(it, len(self.teffs) - 2))
        ig = int(np.searchsorted(self.loggs, g_clamped, side="right")) - 1
        ig = max(0, min(ig, len(self.loggs) - 2))

        t0, t1 = float(self.teffs[it]), float(self.teffs[it + 1])
        g0, g1 = float(self.loggs[ig]), float(self.loggs[ig + 1])
        wt = (t_clamped - t0) / (t1 - t0) if t1 > t0 else 0.0
        wg = (g_clamped - g0) / (g1 - g0) if g1 > g0 else 0.0

        out: Dict[str, float] = {}
        for el in elements:
            z = ELEMENT_Z[el]
            v00 = self.table[(g0, t0, z)]
            v01 = self.table[(g0, t1, z)]
            v10 = self.table[(g1, t0, z)]
            v11 = self.table[(g1, t1, z)]
            v0 = v00 * (1.0 - wt) + v01 * wt
            v1 = v10 * (1.0 - wt) + v11 * wt
            out[el] = float(v0 * (1.0 - wg) + v1 * wg)
        return DiffusionResult(log10_tau=out, in_grid=in_grid, source=self.path.name)


class Koester2013DAGrid:
    """Bilinear interpolator for Koester (2013) DA table extending to Teff=25000 K."""

    COLS = ("C", "O", "Na", "Mg", "Al", "Si", "Ca", "Fe")

    def __init__(self, path: Path) -> None:
        self.path = Path(path)
        self.table, self.loggs, self.teffs = self._parse(self.path)

    @classmethod
    def _parse(cls, path: Path) -> Tuple[Dict[Tuple[float, float, str], float], np.ndarray, np.ndarray]:
        data: Dict[Tuple[float, float, str], float] = {}
        with open(path, "r", encoding="utf-8") as f:
            for line in f:
                toks = line.split()
                if len(toks) == 11:
                    try:
                        t = float(toks[0])
                        g = float(toks[1])
                        vals = [float(x) for x in toks[3:]]
                    except ValueError:
                        continue
                    if 4000.0 <= t <= 50000.0 and 6.5 <= g <= 9.5:
                        for el, v in zip(cls.COLS, vals):
                            data[(g, t, el)] = v
        if not data:
            raise ValueError(f"No entries parsed from {path}")
        loggs = np.array(sorted({k[0] for k in data}), dtype=float)
        teffs = np.array(sorted({k[1] for k in data}), dtype=float)
        return data, loggs, teffs

    def interpolate(self, teff: float, logg: float, elements=None) -> DiffusionResult:
        if elements is None:
            elements = ("O", "Mg", "Si", "Fe", "Ca", "Al", "C")
        in_grid = bool(
            self.teffs[0] <= teff <= self.teffs[-1]
            and self.loggs[0] <= logg <= self.loggs[-1]
        )
        t_clamped = float(np.clip(teff, self.teffs[0], self.teffs[-1]))
        g_clamped = float(np.clip(logg, self.loggs[0], self.loggs[-1]))

        it = max(0, min(int(np.searchsorted(self.teffs, t_clamped, side="right")) - 1, len(self.teffs) - 2))
        ig = max(0, min(int(np.searchsorted(self.loggs, g_clamped, side="right")) - 1, len(self.loggs) - 2))

        t0, t1 = float(self.teffs[it]), float(self.teffs[it + 1])
        g0, g1 = float(self.loggs[ig]), float(self.loggs[ig + 1])
        wt = (t_clamped - t0) / (t1 - t0) if t1 > t0 else 0.0
        wg = (g_clamped - g0) / (g1 - g0) if g1 > g0 else 0.0

        out: Dict[str, float] = {}
        for el in elements:
            v00 = self.table[(g0, t0, el)]
            v01 = self.table[(g0, t1, el)]
            v10 = self.table[(g1, t0, el)]
            v11 = self.table[(g1, t1, el)]
            v0 = v00 * (1.0 - wt) + v01 * wt
            v1 = v10 * (1.0 - wt) + v11 * wt
            out[el] = float(v0 * (1.0 - wg) + v1 * wg)
        return DiffusionResult(log10_tau=out, in_grid=in_grid, source=self.path.name)


class DiffusionTimescaleProvider:
    """Unified provider supporting Koester 2020 (ov=1.0 or ov=0.0) + Koester 2013 hot-DA extension."""

    def __init__(self, koester_dir: Path, overshoot: str = "1.0") -> None:
        koester_dir = Path(koester_dir)
        if overshoot not in ("0.0", "1.0"):
            raise ValueError(f"Unsupported overshoot={overshoot}")
        self.overshoot = overshoot
        self.da = Koester2020Grid(koester_dir / f"DA_diff_ov{overshoot}.txt")
        self.db = Koester2020Grid(koester_dir / f"DB_diff_ov{overshoot}.txt")
        da2013_path = koester_dir / "DA_logtaudiff_2013.txt"
        self.da2013 = Koester2013DAGrid(da2013_path) if da2013_path.exists() else None

    def get(self, atmosphere: str, teff: float, logg: float) -> DiffusionResult:
        atm = atmosphere.strip()
        if atm == "H":
            if teff <= 20000.0 or self.da2013 is None:
                return self.da.interpolate(teff, logg)
            # Hot radiative DA (Teff > 20000 K): use Koester 2013 grid up to 25000 K (clamped above)
            return self.da2013.interpolate(teff, logg)
        elif atm == "He":
            return self.db.interpolate(teff, logg)
        else:
            raise ValueError(f"Unknown atmosphere '{atmosphere}'")
