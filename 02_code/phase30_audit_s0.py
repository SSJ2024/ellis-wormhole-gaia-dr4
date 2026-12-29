"""Phase 30 Stage 0: Audit Detector v5 CCD guard across archived Phase 28 flag metadata
and replay the 3 already-unsealed Phase 29 stars (5 full-band curves) under v5 vs frozen v4.

Zero new cohort stars or sealed Phase 28 witnesses (72/75) have flux/centroid read!
"""
import collections, csv, io, json, os, pathlib, sys, zipfile
import numpy as np
import pandas as pd

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase19_models as M19
import phase22_detector as D22
import phase29_real_search as R29
import phase30_detector as D30
from prepare import arr

P28_RAW_ZIP = pathlib.Path('archives/v0.28.0/Phase28_Raw_StageC_Gaia_Receipts.zip')
P28_COHORT = pathlib.Path('03_validation/phase28/results/cohort_lock.csv')
P29_RAW_ASASSN_ZIP = pathlib.Path('archives/v0.29.0/Phase29_Raw_StageB_ASASSN_Receipts.zip')
P29_RES = pathlib.Path('03_validation/phase29/results')
P22_CFG = pathlib.Path('03_validation/phase22/phase22_config.json')


def run(out_dir=pathlib.Path('03_validation/phase30/results')):
    out_dir = pathlib.Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. Flag-only census across all 75 archived Phase 28 witnesses (usecols excludes centroid/flux!)
    cnt_a = cnt_b = cnt_c = tot = 0
    af_vals = collections.Counter()
    with zipfile.ZipFile(P28_RAW_ZIP) as zf:
        names = sorted(n for n in zf.namelist() if n.endswith('_gaia_al.response'))
        assert len(names) == 75
        for name in names:
            with zf.open(name) as f:
                df = pd.read_csv(
                    f,
                    usecols=['transit_id', 'ccd_proc_flags', 'transit_proc_flags', 'multipeak', 'blended', 'used_by_agis_al'],
                    dtype={'transit_id': str},
                )
            for r in df.itertuples(index=False):
                tf = int(r.transit_proc_flags) & 65535
                if (tf & 32768) or ((tf >> 4) & 7) == 0 or bool(r.multipeak) or bool(r.blended):
                    continue
                tot += 1
                fl = [int(x) & 65535 if np.isfinite(x) else -1 for x in arr(r.ccd_proc_flags)]
                for x in fl[1:]:
                    af_vals[x] += 1
                sa = sum(1 for x in fl[1:] if x >= 0 and (x & 15) in (0, 4, 9) and not (x & (32 | 1024)))
                sb = sum(1 for x in fl[1:] if x >= 0 and (x & 15) in (0, 4, 9) and not (x & (16 | 32 | 64 | 512 | 1024)))
                sc = sum(1 for x in fl[1:] if x in (0, 8192))
                if sa >= 1: cnt_a += 1
                if sb >= 2: cnt_b += 1
                if sc >= 2: cnt_c += 1

    # 2. Replay the exact 3 already-unsealed Phase 29 stars (5 full-band curves) under v4 vs v5
    jq = pd.read_csv(P29_RES / 'joint_qualified_windows.csv', dtype={'gaia_source_id': str, 'asassn_star_id': str})
    qual = jq[jq['f_frac_16as'] >= 0.50].copy()
    pairs = sorted({(str(r.tile), str(r.gaia_source_id), str(r.asassn_star_id), str(r.best_band), float(r.f_frac_16as)) for r in qual.itertuples(index=False)})
    assert len(pairs) == 5
    cohort = pd.read_csv(P28_COHORT, dtype={'gaia_source_id': str}).set_index('gaia_source_id')
    cfg = json.loads(P22_CFG.read_text())

    # Use raw_asassn dir if present, else unpack from archive zip into temp dir
    import tempfile
    tmp_ctx = tempfile.TemporaryDirectory()
    p29_raw_dir = P29_RES / 'raw_asassn'
    if not p29_raw_dir.exists():
        tmp_path = pathlib.Path(tmp_ctx.name)
        with zipfile.ZipFile(P29_RAW_ASASSN_ZIP) as zf:
            zf.extractall(tmp_path)
        p29_raw_dir = tmp_path / 'raw_asassn' if (tmp_path / 'raw_asassn').exists() else tmp_path
    replay_rows = []
    for tile, sid, asid, band, f16 in pairs:
        meta = cohort.loc[sid]
        ra, dec = float(meta['gaia_ra']), float(meta['gaia_dec'])
        od, _ = R29.load_asassn_real_band(p29_raw_dir, tile, sid, band, ra, dec)
        # v4 replay
        ga4, gp4, ccd4, e4, n4 = R29.load_gaia_real(tile, sid, ra, dec)
        jd4 = M19.build_joint_data(sid, f'P29_{tile}_{band}_V4', od, gp4, ga4, floor_f_gaia=0.005, floor_a_gaia=0.15,
                                   meta=dict(agis_source_excess_noise_mas=e4, e_agis_mas=e4, n_agis_ccds=n4))
        jd4.streams[0].survey = 'ASASSN_V3'; jd4.streams[0].band = band; jd4.ccd_df = ccd4
        r4 = D22.screen_joint_v4(jd4, delta_chi2_min=25.0, cfg=cfg)

        # v5 replay
        with zipfile.ZipFile(P28_RAW_ZIP) as zf:
            with zf.open(f'raw_gaia/{tile}_{sid}_gaia_al.response') as f:
                aa = pd.read_csv(f, dtype={'source_id': str, 'transit_id': str})
            with zf.open(f'raw_gaia/{tile}_{sid}_gaia_g.response') as f:
                pp = pd.read_csv(f, dtype={'source_id': str, 'transit_id': str})
        ga5, gp5, ccd5, e5, n5, st5 = D30.load_gaia_real_v5(aa, pp, ra, dec)
        jd5 = M19.build_joint_data(sid, f'P29_{tile}_{band}_V5', od, gp5, ga5, floor_f_gaia=0.005, floor_a_gaia=0.15,
                                   meta=dict(agis_source_excess_noise_mas=e5, e_agis_mas=e5, n_agis_ccds=n5))
        jd5.streams[0].survey = 'ASASSN_V3'; jd5.streams[0].band = band; jd5.ccd_df = ccd5
        r5 = D30.screen_joint_v5(jd5, delta_chi2_min=25.0, cfg=cfg)

        has_art_v4 = '117411436704600158' in set(ga4['transit_id'].astype(str))
        has_art_v5 = '117411436704600158' in set(ga5['transit_id'].astype(str))
        rec = dict(
            tile=tile, gaia_source_id=sid, band=band,
            n_ga_v4=len(ga4), n_ga_v5=len(ga5),
            dropped_v5_transits=len(ga4) - len(ga5),
            has_117411436704600158_v4=has_art_v4, has_117411436704600158_v5=has_art_v5,
            null_chi2_AL_v4=round(float(r4['null_chi2_AL']), 4),
            null_chi2_AL_v5=round(float(r5['null_chi2_AL']), 4),
            dchi2_AL_null_v4=round(float(r4['dchi2_AL_null']), 4),
            dchi2_AL_null_v5=round(float(r5['dchi2_AL_null']), 4),
            dchi2_G_null_v4=round(float(r4['dchi2_G_null']), 4),
            dchi2_G_null_v5=round(float(r5['dchi2_G_null']), 4),
            dchi2_joint_pt_v4=round(float(r4['dchi2_joint_point']), 4),
            dchi2_joint_pt_v5=round(float(r5['dchi2_joint_point']), 4),
            candidate_v4=bool(r4['candidate']), candidate_v5=bool(r5['candidate']),
        )
        replay_rows.append(rec)
        print(f'[S0-REPLAY] {tile} {sid} {band}: n_ga {len(ga4)}->{len(ga5)} '
              f'dchi2_AL {rec["dchi2_AL_null_v4"]}->{rec["dchi2_AL_null_v5"]} '
              f'dchi2_G {rec["dchi2_G_null_v4"]}->{rec["dchi2_G_null_v5"]} '
              f'dchi2_pt {rec["dchi2_joint_pt_v4"]}->{rec["dchi2_joint_pt_v5"]}', flush=True)

    summary = dict(
        p28_flag_census=dict(
            n_stars=75,
            data_domain='FLAGS_ONLY_USECOLS_NO_CENTROID_OR_FLUX_READ_ON_72_SEALED_STARS',
            clean_header_transits=tot,
            filter_a_p29_legacy=cnt_a,
            filter_a_pct=round(100.0 * cnt_a / tot, 2),
            filter_b_no_0x270_nccd2=cnt_b,
            filter_b_pct=round(100.0 * cnt_b / tot, 2),
            filter_c_nss_0_8192_nccd2=cnt_c,
            filter_c_pct=round(100.0 * cnt_c / tot, 2),
            filter_b_equals_filter_c=(cnt_b == cnt_c),
            top_15_af_ccd_proc_flags=[[int(k), int(v)] for k, v in af_vals.most_common(15)],
        ),
        p29_unsealed_3star_replay=replay_rows,
        artifact_117411436704600158_removed_in_v5=all(not r['has_117411436704600158_v5'] for r in replay_rows),
    )
    (out_dir / 'stage0_audit.json').write_text(json.dumps(summary, indent=2) + '\n')
    print('\n=== STAGE 0 COMPLETE ===')
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    run()
