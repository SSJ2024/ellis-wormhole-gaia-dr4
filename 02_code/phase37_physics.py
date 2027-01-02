"""Design and clustered-statistics helpers for Phase 37 time coverage."""

from __future__ import annotations

import hashlib
import math
from collections.abc import Mapping, Sequence

import numpy as np
from scipy.stats import binomtest

from phase36_physics import field_cluster_bootstrap

NS = 'ellis-p37-timecoverage-v1'
FIELDS = ('G010m14', 'G010p14', 'G350m14', 'G350p14')
EPOCH_BINS = (
    ('early', 1900.0, 2500.0),
    ('middle', 2500.0, 3050.0),
    ('late', 3050.0, 3500.0),
)
COHORT_SIZE_PER_FIELD = 10
EXPECTED_COHORT_KEY_SHA256 = '9fd17f9e01df43ccd318d1d43abf7fa71fb9b05c88d7bd193cb1b547c40d5265'
EXPECTED_FULL_BANDS = 61
EXPECTED_TRIALS = 840
EXPECTED_JOBS = 1281


def sha256_bytes(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def rng_for(tag: str) -> np.random.Generator:
    seed = int.from_bytes(hashlib.sha256(f'{NS}:{tag}'.encode('ascii')).digest()[:8], 'big')
    return np.random.default_rng(seed)


def selection_rank(field: str, source_id: str) -> str:
    return hashlib.sha256(f'{NS}:{field}:{source_id}'.encode('ascii')).hexdigest()


def cohort_key(rows: Sequence[tuple[str, str]]) -> str:
    payload = ''.join(f'{field},{source_id}\n' for field, source_id in rows).encode('ascii')
    return sha256_bytes(payload)


def epoch_draw(source_id: str, epoch: str) -> float:
    bounds = {name: (lo, hi) for name, lo, hi in EPOCH_BINS}
    if epoch not in bounds:
        raise ValueError(f'unknown epoch: {epoch}')
    lo, hi = bounds[epoch]
    return float(rng_for(f't0:{source_id}:{epoch}').uniform(lo, hi))


def impact_assignments(field_source_ids: Mapping[str, Sequence[str]]) -> dict[str, tuple[str, float]]:
    """Assign five low- and five high-impact sources in each of four fields."""
    result: dict[str, tuple[str, float]] = {}
    for field in FIELDS:
        ids = sorted(str(value) for value in field_source_ids.get(field, ()))
        if len(ids) != COHORT_SIZE_PER_FIELD:
            raise ValueError(f'{field} must contain exactly ten selected sources')
        gen = rng_for(f'impact:{field}')
        permuted = gen.permutation(np.asarray(ids, dtype=object)).tolist()
        for index, source_id in enumerate(permuted):
            if index < 5:
                u0 = float(gen.uniform(0.10, 0.35))
                label = 'low_u0_0p10_0p35'
            else:
                u0 = float(gen.uniform(1.15, 1.85))
                label = 'high_u0_1p15_1p85'
            result[str(source_id)] = (label, u0)
    return result


def paired_mcnemar(early: Sequence[bool], later: Sequence[bool]) -> dict[str, float | int]:
    if len(early) != len(later) or not early:
        raise ValueError('paired inputs must have equal nonzero length')
    e = np.asarray(early, dtype=bool)
    l = np.asarray(later, dtype=bool)
    early_only = int(np.sum(e & ~l))
    later_only = int(np.sum(~e & l))
    discordant = early_only + later_only
    p = float(binomtest(min(early_only, later_only), discordant, 0.5, alternative='two-sided').pvalue) if discordant else 1.0
    return {
        'n_pairs': len(e),
        'early_only': early_only,
        'later_only': later_only,
        'both': int(np.sum(e & l)),
        'neither': int(np.sum(~e & ~l)),
        'mcnemar_p_iid': p,
    }


def holm_adjust(p_values: Sequence[float]) -> list[float]:
    values = [float(p) for p in p_values]
    if any(not math.isfinite(p) or p < 0.0 or p > 1.0 for p in values):
        raise ValueError('p values must be finite and inside [0, 1]')
    order = sorted(range(len(values)), key=values.__getitem__)
    adjusted = [0.0] * len(values)
    running = 0.0
    for rank, index in enumerate(order):
        running = max(running, min(1.0, (len(values) - rank) * values[index]))
        adjusted[index] = running
    return adjusted


def field_ci(values: Mapping[str, Sequence[float]], seed: int) -> dict[str, float | int | bool]:
    return field_cluster_bootstrap(values, draws=10_000, seed=seed)

