"""Phase 20 Task 4: Independent public-survey follow-up for surviving candidates (if any).

Strictly checks public unauthenticated endpoints (IRSA ZTF light curves,
IRSA NEOWISE-R AllWISE/NEOWISE-R Single Exposure, Gaia DR4 local epoch files,
OGLE-IV + KMTNet local light curves). Does NOT fabricate MOA-II or Rubin RSP
access (records unavailable status honestly if probed).
"""
import argparse
import json
from pathlib import Path
import urllib.parse
import urllib.request
import numpy as np
import pandas as pd

import phase19_blind as B19
import phase20_models as M20
import phase20_detector as D20

ROOT = Path(__file__).resolve().parents[1]


def _http_get_text(url, timeout=25):
    req = urllib.request.Request(url, headers={'User-Agent': 'ellis-wormhole-phase20/1.0'})
    with urllib.request.urlopen(req, timeout=timeout) as r:
        return r.read().decode('utf-8', errors='ignore')


def _check_ztf(ra, dec, radius_arcsec=2.0):
    params = urllib.parse.urlencode(dict(POS=f'CIRCLE {ra:.6f} {dec:.6f} {radius_arcsec/3600.0:.6f}', FORMAT='CSV'))
    url = f'https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves?{params}'
    try:
        txt = _http_get_text(url, timeout=25)
        lines = [ln for ln in txt.splitlines() if ln.strip() and not ln.startswith('#')]
        n_rows = max(0, len(lines) - 1) if lines else 0
        return dict(survey='ZTF_IRSA', status='ok', url=url, n_rows=n_rows, sample=lines[:5])
    except Exception as e:
        return dict(survey='ZTF_IRSA', status='unavailable', url=url, error=repr(e))


def _check_neowise(ra, dec, radius_arcsec=3.0):
    adql = (
        f"SELECT TOP 200 mjd,w1mpro,w1sigmpro,w2mpro,w2sigmpro,qual_frame "
        f"FROM neowiser_p1bs_psd "
        f"WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.6f},{dec:.6f},{radius_arcsec/3600.0:.6f}))=1"
    )
    url = 'https://irsa.ipac.caltech.edu/TAP/sync?' + urllib.parse.urlencode(dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=adql))
    try:
        txt = _http_get_text(url, timeout=30)
        lines = [ln for ln in txt.splitlines() if ln.strip() and not ln.startswith('#')]
        n_rows = max(0, len(lines) - 1) if lines else 0
        return dict(survey='NEOWISE_R_IRSA', status='ok', url=url, n_rows=n_rows, sample=lines[:5])
    except Exception as e:
        return dict(survey='NEOWISE_R_IRSA', status='unavailable', url=url, error=repr(e))


def _dump_candidate_fit_npz(work_dir, rec, out_npz):
    cfg = json.loads((ROOT / '03_validation/phase20/phase20_config.json').read_text())
    jd_raw = B19.load_real_joint(work_dir, rec, include_kmtnet=True)
    jd = M20.calibrate_joint_noise(
        jd_raw,
        use_agis_excess=bool(cfg['use_agis_excess']),
        use_gaia_g_mad=bool(cfg['use_gaia_g_mad']),
        use_gaia_al_mad=bool(cfg['use_gaia_al_mad']),
        k_g_max=float(cfg['k_g_max']),
        k_al_max=float(cfg['k_al_max']),
    )
    e_info, _ = M20.fit_physical_v2(jd, 'ellis', n_grid_seeds=int(cfg['n_grid_seeds']), max_nfev=int(cfg['max_nfev']))
    p_info, _ = M20.fit_physical_v2(jd, 'point', n_grid_seeds=int(cfg['n_grid_seeds']), max_nfev=int(cfg['max_nfev']))
    pr_e = M20.predict_model_arrays(jd, e_info, 'ellis')
    pr_p = M20.predict_model_arrays(jd, p_info, 'point')
    pos_e = np.array([e_info[f'pos{i}'] for i in range(5)], dtype=float)
    pos_p = np.array([p_info[f'pos{i}'] for i in range(5)], dtype=float)
    pack = dict(
        stream_names=np.array([s.name for s in jd.streams]),
        ta=jd.ta, wa=jd.wa, swa=jd.swa, swa_raw=jd_raw.swa,
        ellis_pred_al=jd.X @ pos_e + pr_e['shift_al'],
        point_pred_al=jd.X @ pos_p + pr_p['shift_al'],
        ellis_shift_al=pr_e['shift_al'],
        point_shift_al=pr_p['shift_al'],
        ellis_params=np.array([e_info['t0'], e_info['tE'], e_info['u0'], e_info['phi'], e_info['piE'], e_info['thetaE'], e_info['chi2']]),
        point_params=np.array([p_info['t0'], p_info['tE'], p_info['u0'], p_info['phi'], p_info['piE'], p_info['thetaE'], p_info['chi2']]),
    )
    for s, sr in zip(jd.streams, jd_raw.streams):
        sk = B19._safe_key(s.name)
        pack[f't_{sk}'] = s.t
        pack[f'f_{sk}'] = s.f
        pack[f'sf_{sk}'] = s.sf
        pack[f'sf_raw_{sk}'] = sr.sf
        pack[f'ellis_pred_{sk}'] = pr_e['pred_flux'][s.name]
        pack[f'point_pred_{sk}'] = pr_p['pred_flux'][s.name]
    np.savez_compressed(out_npz, **pack)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_p19_work')
    ap.add_argument('--disc-dir', default='/home/antigravity/ellis_p20_work/discovery')
    ap.add_argument('--out-dir', default='/home/antigravity/ellis_p20_work/followup')
    args = ap.parse_args()

    D = Path(args.disc_dir).resolve()
    O = Path(args.out_dir).resolve()
    O.mkdir(parents=True, exist_ok=True)
    lc_dir = O / 'candidate_fit_arrays'
    lc_dir.mkdir(parents=True, exist_ok=True)

    disc_csv = D / 'discovery_scores.csv'
    if not disc_csv.exists():
        res = dict(status='discovery_not_run', n_survivors=0, targets=[])
        (O / 'followup_summary.json').write_text(json.dumps(res, indent=2) + '\n')
        print(json.dumps(res, indent=2))
        return

    df = pd.read_csv(disc_csv, dtype={'source_id': str}, low_memory=False)
    surv = df[df.candidate.astype(bool)].copy()
    # Always save fit arrays for the top-5 real events / survivors + P19 top-10 near-misses
    export_df = pd.concat([
        surv,
        df[df.p19_top10_nearmiss.astype(bool)] if 'p19_top10_nearmiss' in df.columns else pd.DataFrame(),
        df.sort_values('dchi2_joint_point', ascending=False).head(5),
    ], ignore_index=True).drop_duplicates('source_id')
    print(f'Exporting candidate light-curve/fit NPZ arrays for {len(export_df)} sources ({len(surv)} survivors)...', flush=True)
    for rec in export_df.to_dict('records'):
        sid = rec['source_id']
        _dump_candidate_fit_npz(args.work_dir, rec, lc_dir / f'{sid}_fit_arrays.npz')

    targets = []
    for rec in surv.to_dict('records'):
        ra, dec = float(rec['ra']), float(rec['dec'])
        targets.append(dict(
            source_id=rec['source_id'],
            event=rec['event'],
            ra=ra, dec=dec,
            dchi2_joint_point=float(rec['dchi2_joint_point']),
            p_bonferroni_g185=float(rec.get('p_bonferroni_g185', np.nan)),
            q_bh_fdr_g185=float(rec.get('q_bh_fdr_g185', np.nan)),
            ztf=_check_ztf(ra, dec),
            neowise=_check_neowise(ra, dec),
            moa_status='UNAVAILABLE_EXTERNAL_ENDPOINTS (no credentials)',
            rubin_status='No temporal overlap with Gaia DR4 (2025-2026 alerts); DP1/DP2 requires RSP credentials',
        ))
    res = dict(
        status='complete',
        n_survivors=int(len(surv)),
        n_fit_arrays_exported=int(len(export_df)),
        targets=targets,
    )
    (O / 'followup_summary.json').write_text(json.dumps(res, indent=2) + '\n')
    print(json.dumps(res, indent=2))


if __name__ == '__main__':
    main()
