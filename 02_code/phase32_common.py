"""Shared, unit-tested helpers for Phase 32 (and future phases).

Provides retry-aware HTTP-200 receipt resolution (promoted from Phase 31's Stage D
fix so transient HTTP 503 base receipts never shadow valid _r1/_r2 retries),
exact one-sided 95% IID upper bound calculation, Galactic->ICRS conversion,
and multi-radius Gaia DR4 crowding metrics (4", 8", 16", 24", plus 2" neighbor count).
"""

from __future__ import annotations

import json
import math
import pathlib

import phase25_metadata as p


def exact_one_sided_95_ub(n_stars: int, alpha: float = 0.05) -> float:
    """Exact one-sided (1 - alpha) IID upper bound on occurrence rate for 0 detections in n_stars."""
    if n_stars <= 0:
        raise ValueError(f'n_stars must be positive, got {n_stars}')
    return 1.0 - alpha ** (1.0 / float(n_stars))


def resolve_receipt_path(raw_dir: str | pathlib.Path, stem: str, max_retries: int = 5) -> pathlib.Path:
    """Return the winning HTTP 200 receipt path across base and _r1.._rN retry files.

    Prefers the first receipt whose companion `.json` metadata records `http == 200`
    and no error. Falls back to the latest existing receipt if none report HTTP 200.
    """
    base_dir = pathlib.Path(raw_dir)
    candidates = [base_dir / f'{stem}.response'] + [
        base_dir / f'{stem}_r{i}.response' for i in range(1, max_retries + 1)
    ]
    best_existing: pathlib.Path | None = None
    for resp in candidates:
        if not resp.exists():
            continue
        best_existing = resp
        meta = resp.with_suffix('.json')
        if meta.exists():
            info = json.loads(meta.read_text())
            if info.get('http') == 200 and not info.get('error'):
                return resp
    if best_existing is not None:
        return best_existing
    raise FileNotFoundError(f'No receipt found for {base_dir}/{stem}')


def galactic_to_icrs(l_deg: float, b_deg: float) -> tuple[float, float]:
    """Convert Galactic (l, b) in degrees to ICRS (ra, dec) in degrees (IAU/Hipparcos triad)."""
    l_rad = math.radians(l_deg)
    b_rad = math.radians(b_deg)
    xg = math.cos(b_rad) * math.cos(l_rad)
    yg = math.cos(b_rad) * math.sin(l_rad)
    zg = math.sin(b_rad)
    rot = (
        (-0.0548755604, +0.4941094279, -0.8676661490),
        (-0.8734370902, -0.4448296300, -0.1980763734),
        (-0.4838350155, +0.7469822445, +0.4559837762),
    )
    x = rot[0][0] * xg + rot[0][1] * yg + rot[0][2] * zg
    y = rot[1][0] * xg + rot[1][1] * yg + rot[1][2] * zg
    z = rot[2][0] * xg + rot[2][1] * yg + rot[2][2] * zg
    ra = math.degrees(math.atan2(y, x)) % 360.0
    dec = math.degrees(math.asin(max(-1.0, min(1.0, z))))
    return ra, dec


def compute_crowding_multiradius(
    star: dict[str, str | float],
    neighbors: list[dict[str, str | float]],
    radii_as: tuple[float, ...] = (2.0, 4.0, 8.0, 16.0, 24.0),
) -> dict[str, int | float | str]:
    """Compute flux-fraction crowding metrics across multiple radii around a Gaia DR4 star."""
    sid = str(star['gaia_source_id'])
    ra = float(star['gaia_ra'])
    dec = float(star['gaia_dec'])
    g_tgt = float(star['gaia_g_mag'])
    f_tgt = 10.0 ** (-0.4 * g_tgt)

    stats: dict[str, int | float | str] = {}
    for rad_as in radii_as:
        n_nbr = 0
        n_brighter = 0
        n_missing_g = 0
        f_nbr_sum = 0.0
        min_nbr_g = math.nan
        for nb in neighbors:
            if str(nb['source_id']) == sid:
                continue
            d_as = p.ssep(ra, dec, float(nb['ra']), float(nb['dec'])) * 3600.0
            if d_as <= rad_as:
                n_nbr += 1
                try:
                    gm = float(nb['phot_g_mean_mag'])
                except (ValueError, TypeError):
                    gm = math.nan
                if math.isfinite(gm):
                    f_nbr_sum += 10.0 ** (-0.4 * gm)
                    if gm <= g_tgt:
                        n_brighter += 1
                    if not math.isfinite(min_nbr_g) or gm < min_nbr_g:
                        min_nbr_g = gm
                else:
                    n_missing_g += 1
        f_tot = f_tgt + f_nbr_sum
        tag = f'{int(rad_as)}as'
        stats[f'n_nbr_{tag}'] = n_nbr
        stats[f'n_brighter_{tag}'] = n_brighter
        stats[f'n_missing_g_{tag}'] = n_missing_g
        stats[f'min_nbr_g_{tag}'] = f'{min_nbr_g:.6f}' if math.isfinite(min_nbr_g) else ''
        stats[f'f_frac_{tag}'] = f_tgt / f_tot if f_tot > 0.0 else 0.0
        stats[f'f_nbr_ratio_{tag}'] = f_nbr_sum / f_tgt if f_tgt > 0.0 else 0.0
    return stats
