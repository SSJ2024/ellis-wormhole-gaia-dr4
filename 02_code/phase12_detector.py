"""Locked Phase 12 screening tier nested within Phase 10 (`influence_screened`).

Thresholds frozen on 27 December 2026 in `03_validation/phase12/PROTOCOL.md` BEFORE any
Phase 12 prospective Gaia DR4 holdout acquisition or scoring. All Phase 1-11 detector
modules and flags remain unchanged and preserved alongside `p12_screened`.
"""
import time
import numpy as np
import pandas as pd
import dev_fit as F
import phase8_detector as P8
import phase12_competitors as P12

# Locked Phase 12 constants (must match 03_validation/phase12/PROTOCOL.md).
LOVO_MAX_CANDIDATES = 6
L2VO_MAX_VISITS = 4
REFIT_DELTA_MIN = 15.0
REFIT_IMPROVEMENT_MIN = 25.0
SCAN_HARMONICS = (2, 3)
SCAN_BIC_MIN = 0.0
SMOOTH_DIP_MULTIPLIERS = (1.5, 2.0)
SMOOTH_BIC_MIN = 0.0


def evaluate_p12_flags(lovo_res, l2vo_res, scan_results, smooth_res):
    """Apply locked Phase 12 boolean gates to precomputed competitor outputs.

    Unevaluable LOVO or L2VO subsets return `p12_status='unevaluable'` and
    `p12_screened=False` so callers can account for them separately from negatives.
    """
    lovo_ok = lovo_res.get('lovo_status') == 'evaluated' and bool(lovo_res.get('lovo_pass', False))
    l2vo_ok = l2vo_res.get('l2vo_status') == 'evaluated' and bool(l2vo_res.get('l2vo_pass', False))
    scan_bics = [float(r['bic_minus_ellis']) for r in scan_results]
    scan_deltas = [float(r['scan_minus_ellis']) for r in scan_results]
    assert len(scan_bics) == len(SCAN_HARMONICS)
    assert np.isfinite(scan_bics).all() and np.isfinite(scan_deltas).all()
    smooth_bic = float(smooth_res['bic_minus_ellis'])
    smooth_delta = float(smooth_res['smooth_minus_ellis'])
    assert np.isfinite(smooth_bic) and np.isfinite(smooth_delta)

    scan_best_bic = min(scan_bics)
    scan_best_delta = min(scan_deltas)
    scan_pass = bool(scan_best_bic >= SCAN_BIC_MIN)
    smooth_pass = bool(smooth_bic >= SMOOTH_BIC_MIN)

    uneval = (
        lovo_res.get('lovo_status') != 'evaluated'
        or l2vo_res.get('l2vo_status') != 'evaluated'
    )
    status = 'unevaluable' if uneval else 'evaluated'
    p12_screened = bool((not uneval) and lovo_ok and l2vo_ok and scan_pass and smooth_pass)

    return dict(
        p12_status=status,
        p12_lovo_pass=bool(lovo_ok),
        p12_l2vo_pass=bool(l2vo_ok),
        p12_scan_pass=scan_pass,
        p12_smooth_pass=smooth_pass,
        p12_scan_best_minus_ellis=float(scan_best_delta),
        p12_scan_best_bic_minus_ellis=float(scan_best_bic),
        p12_smooth_minus_ellis=float(smooth_delta),
        p12_smooth_bic_minus_ellis=float(smooth_bic),
        p12_screened=p12_screened,
    )


def screen(s, sid, f, w, c, shift, dat, prev, evidence):
    """Run the locked Phase 12 tier on a source/event already scored by Phase 10."""
    z = dict(
        p12_screened=False,
        p12_status='not_p10_flag',
        p12_lovo_pass=False,
        p12_l2vo_pass=False,
        p12_scan_pass=False,
        p12_smooth_pass=False,
    )
    if not prev.get('influence_screened', False):
        return z

    t0 = time.monotonic()
    z['p12_status'] = 'error'
    try:
        cp = pd.read_csv(evidence / 'conditional_predictions.csv', dtype={'transit_id': str})
        ev_path = evidence / 'agis_evidence.csv'
        agis_ev = pd.read_csv(ev_path, dtype={'transit_id': str}) if ev_path.exists() else None
        wide_e = float(prev['wide_ellis_chi2'])

        lovo = P12.lovo_leverage_screen(
            s, sid, f, c, shift, dat, cp, agis_ev=agis_ev,
            max_candidates=LOVO_MAX_CANDIDATES,
            delta_min=REFIT_DELTA_MIN,
            imp_min=REFIT_IMPROVEMENT_MIN,
        )
        lovo_details = lovo.pop('details')

        l2vo = P12.l2vo_leverage_screen(
            s, sid, f, c, shift, dat, cp, agis_ev=agis_ev,
            max_visits=L2VO_MAX_VISITS,
            delta_min=REFIT_DELTA_MIN,
            imp_min=REFIT_IMPROVEMENT_MIN,
        )
        l2vo_details = l2vo.pop('details')

        scan_res = [
            P12.scan_harmonic_fit(s, c, f, w, k_al=k, wide_ellis_chi2=wide_e)
            for k in SCAN_HARMONICS
        ]
        smooth_res = P12.smooth_decoupled_fit(
            s, f, w, wide_ellis_chi2=wide_e, dip_multipliers=SMOOTH_DIP_MULTIPLIERS,
        )

        gate = evaluate_p12_flags(lovo, l2vo, scan_res, smooth_res)
        z.update(lovo)
        z.update(l2vo)
        for r in scan_res:
            k = r['al_harmonic']
            z[f'p12_scan{k}_chi2'] = float(r['chi2'])
            z[f'p12_scan{k}_minus_ellis'] = float(r['scan_minus_ellis'])
            z[f'p12_scan{k}_bic_minus_ellis'] = float(r['bic_minus_ellis'])
        z['p12_smooth_chi2'] = float(smooth_res['chi2'])
        z['p12_smooth_rel_delay'] = float(smooth_res['rel_delay'])
        z['p12_smooth_dip_mult'] = float(smooth_res['dip_mult'])
        z.update(gate)

        if evidence is not None:
            evidence.mkdir(parents=True, exist_ok=True)
            pd.DataFrame(lovo_details).to_csv(evidence / 'p12_lovo_details.csv', index=False)
            pd.DataFrame(l2vo_details).to_csv(evidence / 'p12_l2vo_details.csv', index=False)
        z['p12_seconds'] = float(time.monotonic() - t0)
    except Exception as exc:
        z.update(p12_status='error', p12_error=repr(exc))
    finally:
        F.D = dat
    return z
