"""Locked Phase 12b addendum screening tier nested within Phase 10 (`influence_screened`).

Differs from locked `phase12_detector.py` ONLY by substituting the properly scaled
optimizer `phase12b_competitor.smooth_decoupled_scaled_fit` for the unscaled
`phase12_competitors.smooth_decoupled_fit` (same model family, same BIC >= 0 threshold,
same LOVO/L2VO/scan gates). Frozen BEFORE any F13-F18 Gaia DR4 holdout query or scoring.
"""
import time
import numpy as np
import pandas as pd
import dev_fit as F
import phase12_competitors as P12
import phase12_detector as P12D
import phase12b_competitor as P12B


def screen_from_p12(s, f, w, prev_p10, prev_p12):
    """Evaluate `p12b_screened` reusing LOVO/L2VO/scan outputs from `phase12_detector.screen`."""
    z = dict(
        p12b_screened=False,
        p12b_status='not_p10_flag',
        p12b_smooth_pass=False,
    )
    if not prev_p10.get('influence_screened', False):
        return z
    t0 = time.monotonic()
    try:
        wide_e = float(prev_p10['wide_ellis_chi2'])
        sm = P12B.smooth_decoupled_scaled_fit(
            s, f, w, wide_ellis_chi2=wide_e,
            dip_multipliers=P12D.SMOOTH_DIP_MULTIPLIERS,
        )
        sbic = float(sm['bic_minus_ellis'])
        sdel = float(sm['smooth_minus_ellis'])
        assert np.isfinite(sbic) and np.isfinite(sdel)
        spass = bool(sbic >= P12D.SMOOTH_BIC_MIN)
        uneval = prev_p12.get('p12_status') != 'evaluated'
        status = 'unevaluable' if uneval else 'evaluated'
        p12b = bool(
            (not uneval)
            and prev_p12.get('p12_lovo_pass', False)
            and prev_p12.get('p12_l2vo_pass', False)
            and prev_p12.get('p12_scan_pass', False)
            and spass
        )
        z.update(
            p12b_status=status,
            p12b_smooth_chi2=float(sm['chi2']),
            p12b_smooth_minus_ellis=sdel,
            p12b_smooth_bic_minus_ellis=sbic,
            p12b_smooth_width=float(sm['width']),
            p12b_smooth_rel_delay=float(sm['rel_delay']),
            p12b_smooth_dip_mult=float(sm['dip_mult']),
            p12b_smooth_k=int(sm['k_params']),
            p12b_smooth_pass=spass,
            p12b_screened=p12b,
            p12b_seconds=float(time.monotonic() - t0),
        )
    except Exception as exc:
        z.update(p12b_status='error', p12b_error=repr(exc))
    return z


def screen(s, sid, f, w, c, shift, dat, prev_p10, evidence):
    """Run both locked Phase 12 and Phase 12b addendum tiers without altering Phase 12."""
    p12 = P12D.screen(s, sid, f, w, c, shift, dat, prev_p10, evidence)
    p12b = screen_from_p12(s, f, w, prev_p10, p12)
    return {**p12, **p12b}
