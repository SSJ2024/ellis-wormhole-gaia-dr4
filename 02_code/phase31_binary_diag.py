"""Phase 31 offline secondary diagnostic: astrometric-excess / unresolved-binary veto flags.

Does NOT modify frozen Detector v5 (phase30_detector.screen_joint_v5) primary decisions.
Flags curves showing classic unresolved-binary / high-excess-AL behavior identified in
Phase 30 (e.g., G350m14 6721645121283876224: null_chi2_AL=4,055/79, flat ground, tE=5.0 d cap).
Because cached Phase 30 raw_gaia_meta VOTables omit RUWE, this offline diagnostic operates
strictly on detector outputs (null_chi2_AL, n_AL, e_agis_mas, dchi2_AL_null, dchi2_ground_null,
ellis_tE, point_tE).
"""
import math

NULL_RED_CHI2_AL_MAX = 5.0
E_AGIS_EXCESS_MAX_MAS = 0.50
TE_LO_CAP = 5.5
TE_HI_CAP = 2900.0


def classify_astrometric_excess(row):
    """Return dict of binary/astrometric-excess diagnostic flags for one full-band score row."""
    n_al = float(row.get('n_AL', 0) or 0)
    dof = max(n_al - 5.0, 1.0)
    null_chi2_al = float(row.get('null_chi2_AL', math.nan))
    null_red_al = (null_chi2_al / dof) if math.isfinite(null_chi2_al) else math.nan
    e_agis = float(row.get('e_agis_mas', 0.0) or 0.0)
    dchi2_al = float(row.get('dchi2_AL_null', math.nan))
    dchi2_grd = float(row.get('dchi2_ground_null', math.nan))
    ellis_te = float(row.get('ellis_tE', math.nan))
    point_te = float(row.get('point_tE', math.nan))

    flag_high_null_red_al = bool(math.isfinite(null_red_al) and null_red_al > NULL_RED_CHI2_AL_MAX)
    flag_high_e_agis = bool(math.isfinite(e_agis) and e_agis > E_AGIS_EXCESS_MAX_MAS)
    te_cap = bool(
        (math.isfinite(ellis_te) and (ellis_te <= TE_LO_CAP or ellis_te >= TE_HI_CAP))
        or (math.isfinite(point_te) and (point_te <= TE_LO_CAP or point_te >= TE_HI_CAP))
    )
    flag_al_only_te_cap = bool(
        math.isfinite(dchi2_al) and math.isfinite(dchi2_grd)
        and dchi2_al >= 9.0 and dchi2_grd < 9.0 and te_cap
    )
    flag_any_binary_diag = bool(flag_high_null_red_al or flag_high_e_agis or flag_al_only_te_cap)

    reasons = []
    if flag_high_null_red_al:
        reasons.append(f'null_red_chi2_AL>{NULL_RED_CHI2_AL_MAX}')
    if flag_high_e_agis:
        reasons.append(f'e_agis>{E_AGIS_EXCESS_MAX_MAS}mas')
    if flag_al_only_te_cap:
        reasons.append('AL_only_tE_cap')

    return dict(
        null_red_chi2_AL=round(null_red_al, 4) if math.isfinite(null_red_al) else math.nan,
        flag_high_null_red_al=flag_high_null_red_al,
        flag_high_e_agis=flag_high_e_agis,
        flag_al_only_te_cap=flag_al_only_te_cap,
        flag_binary_excess_diag=flag_any_binary_diag,
        binary_diag_reasons=';'.join(reasons) if reasons else 'clean',
    )
