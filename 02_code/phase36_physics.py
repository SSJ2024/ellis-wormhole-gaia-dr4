"""Small, dependency-light physical and clustered-statistics helpers for Phase 36."""

from __future__ import annotations

import hashlib
import math
from collections.abc import Mapping, Sequence

import numpy as np
from scipy.special import betaln

KPC_KM = 3.0856775814913673e16
FIELDS = tuple(f'G{x:03d}p14' for x in range(41, 80, 2))
THROAT_RADII_KM = (1.0e4, 1.0e5, 1.0e6)
RHO_SCENARIOS = (0.0, 0.001, 0.005, 0.01)
EXPECTED_COHORT_SHA256 = '8611c87d933d67bb4de211cb53f349697f260b38c8d3c9b90cd5d3fc8f2ca056'


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def rng_for(namespace: str, tag: str) -> np.random.Generator:
    seed = int.from_bytes(hashlib.sha256(f'{namespace}:{tag}'.encode('ascii')).digest()[:8], 'big')
    return np.random.default_rng(seed)


def physical_geometry(
    throat_radius_km: float,
    source_distance_kpc: float = 2.0,
    lens_distance_kpc: float = 1.0,
    transverse_speed_km_s: float = 50.0,
) -> dict[str, float]:
    """Map an Ellis throat scale to the controlled lens geometry in Abe (2010), Eq. 7."""
    a = float(throat_radius_km)
    ds = float(source_distance_kpc) * KPC_KM
    dl = float(lens_distance_kpc) * KPC_KM
    v = float(transverse_speed_km_s)
    if not (a > 0 and 0 < dl < ds and v > 0):
        raise ValueError('Require a>0, 0<D_L<D_S, and v>0')
    re_km = ((math.pi / 4.0) * a * a * dl * (ds - dl) / ds) ** (1.0 / 3.0)
    theta_e_mas = (re_km / dl) * (180.0 / math.pi) * 3600.0 * 1000.0
    t_e_days = re_km / v / 86400.0
    pi_rel_mas = 1.0 / float(lens_distance_kpc) - 1.0 / float(source_distance_kpc)
    pi_e = pi_rel_mas / theta_e_mas
    return {
        'throat_radius_km': a,
        'source_distance_kpc': float(source_distance_kpc),
        'lens_distance_kpc': float(lens_distance_kpc),
        'transverse_speed_km_s': v,
        'einstein_radius_km': re_km,
        'theta_e_mas': theta_e_mas,
        't_e_days': t_e_days,
        'pi_rel_mas': pi_rel_mas,
        'pi_e': pi_e,
    }


def beta_binomial_zero_upper(
    field_counts: Sequence[int], rho: float, alpha: float = 0.05
) -> float:
    """Solve P(zero flags | p, rho, counts) = alpha under field beta-binomial clusters."""
    counts = [int(n) for n in field_counts]
    if not counts or any(n < 0 for n in counts):
        raise ValueError('field_counts must be nonempty nonnegative counts')
    if not (0.0 < alpha < 1.0) or not (0.0 <= rho < 1.0):
        raise ValueError('Require 0<alpha<1 and 0<=rho<1')
    total = sum(counts)
    if rho == 0.0:
        return 1.0 - alpha ** (1.0 / total)
    k = 1.0 / rho - 1.0
    log_alpha = math.log(alpha)

    def log_p_zero(p: float) -> float:
        aa = p * k
        bb = (1.0 - p) * k
        return sum(float(betaln(aa, bb + n) - betaln(aa, bb)) for n in counts)

    lo, hi = 1.0e-14, min(0.5, 1.0 - 1.0e-12)
    while log_p_zero(hi) > log_alpha and hi < 1.0 - 1.0e-12:
        hi = min(1.0 - 1.0e-12, hi * 2.0)
    for _ in range(160):
        mid = (lo + hi) / 2.0
        if log_p_zero(mid) > log_alpha:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2.0


def field_cluster_bootstrap(
    values_by_field: Mapping[str, Sequence[float]],
    draws: int = 10_000,
    seed: int = 36_100,
    alpha: float = 0.05,
) -> dict[str, float | bool | int]:
    """Resample complete fields, retaining all within-field paired observations."""
    fields = sorted(values_by_field)
    if not fields or any(len(values_by_field[f]) == 0 for f in fields):
        raise ValueError('Every bootstrap field must contain at least one observation')
    arrays = [np.asarray(values_by_field[f], dtype=float) for f in fields]
    estimate = float(np.concatenate(arrays).mean())
    gen = np.random.default_rng(int(seed))
    samples = np.empty(int(draws), dtype=float)
    for i in range(int(draws)):
        chosen = gen.integers(0, len(fields), size=len(fields))
        samples[i] = np.concatenate([arrays[j] for j in chosen]).mean()
    lo, hi = np.quantile(samples, [alpha / 2.0, 1.0 - alpha / 2.0])
    return {
        'estimate': estimate,
        'lo': float(lo),
        'hi': float(hi),
        'collapsed': bool(np.std(samples) == 0.0),
        'draws': int(draws),
        'n_fields': len(fields),
        'n_observations': sum(len(a) for a in arrays),
    }
