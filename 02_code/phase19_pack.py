"""Package Phase 19 multi-survey inputs, manifests, scores, .npz arrays, fold evidence, reports, and SHA-256 sums."""
import argparse
import csv
import hashlib
import io
import json
import zipfile
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MAX_ZIP_BYTES = 35 * 1024 * 1024  # comfortably below GitHub 50 MB warning threshold


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha_file(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def make_zip(dest, entries):
    entries = sorted(set(entries), key=lambda x: x[0])
    manifest_buf = io.StringIO()
    mw = csv.writer(manifest_buf)
    mw.writerow(['path', 'bytes', 'sha256'])
    with zipfile.ZipFile(dest, 'w', zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for arc, path in entries:
            b = path.read_bytes()
            mw.writerow([arc, len(b), sha_bytes(b)])
            z.writestr(zipfile.ZipInfo(arc, date_time=(2026, 12, 28, 0, 0, 0)), b, compress_type=zipfile.ZIP_DEFLATED, compresslevel=6)
        z.writestr(zipfile.ZipInfo(f'manifests/{dest.stem}.csv', date_time=(2026, 12, 28, 0, 0, 0)), manifest_buf.getvalue(), compress_type=zipfile.ZIP_DEFLATED)
    with zipfile.ZipFile(dest) as z:
        assert z.testzip() is None
    return dict(
        filename=dest.name,
        bytes=int(dest.stat().st_size),
        sha256=sha_file(dest),
        file_count=len(entries),
        npz_count=sum(arc.endswith('.npz') for arc, _ in entries),
    )


def make_split_zips(out_dir, base_name, entries, kind, desc, generator, max_bytes=MAX_ZIP_BYTES):
    entries = sorted(set(entries), key=lambda x: x[0])
    if not entries:
        return []
    groups, cur, cur_est = [], [], 0
    for arc, path in entries:
        sz = path.stat().st_size
        est = sz if arc.endswith(('.npz', '.gz', '.zip', '.png')) else int(sz * 0.35) + 512
        if cur and cur_est + est > max_bytes:
            groups.append(cur)
            cur, cur_est = [], 0
        cur.append((arc, path))
        cur_est += est
    if cur:
        groups.append(cur)
    infos = []
    for idx, grp in enumerate(groups, 1):
        name = f'{base_name}.zip' if len(groups) == 1 else f'{base_name}_part{idx:02d}.zip'
        info = make_zip(out_dir / name, grp)
        info.update(kind=kind, description=desc, generator=generator)
        if info['bytes'] > 90 * 1024 * 1024:
            raise RuntimeError(f'{name} exceeded 90 MB ({info["bytes"]} bytes)')
        infos.append(info)
    return infos


def csv_meta(p):
    full = pd.read_csv(p, low_memory=False)
    meta = dict(filename=p.name, bytes=int(p.stat().st_size), sha256=sha_file(p), rows=int(len(full)), columns=list(full.columns))
    if 'source_id' in full.columns:
        meta['object_count'] = int(full['source_id'].astype(str).nunique())
    return meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_p19_work')
    ap.add_argument('--out-dir', default=str(ROOT / 'archives/v0.19.0'))
    ap.add_argument('--release', default='v0.19.0')
    args = ap.parse_args()

    W = Path(args.work_dir).resolve()
    O = Path(args.out_dir).resolve()
    O.mkdir(parents=True, exist_ok=True)
    D = W / '01_data/phase19'
    A = W / '03_validation/phase19/acquisition'
    V = W / '03_validation/phase19/blind'
    DISC = W / '03_validation/phase19/discovery'
    REP = ROOT / '03_validation/phase19/report'
    artefacts = []

    # 1. KMTNet raw + derived, fresh OCVS raw + derived (OGLE + Gaia), and acquisition receipts/audits
    kmt_entries = []
    for sub in ('raw_kmtnet', 'derived_kmtnet', 'raw_ogle_fresh', 'raw_gaia_fresh'):
        sp = D / sub
        if sp.exists():
            for p in sorted(sp.rglob('*')):
                if p.is_file():
                    kmt_entries.append((str(p.relative_to(W)), p))
    if (D / 'fresh_ocvs_targets.csv').exists():
        kmt_entries.append(('01_data/phase19/fresh_ocvs_targets.csv', D / 'fresh_ocvs_targets.csv'))
    for p in sorted(A.rglob('*')):
        if p.is_file() and p.suffix != '.tmp':
            kmt_entries.append((str(p.relative_to(W)), p))
    artefacts += make_split_zips(
        O, 'Phase19_KMTNet_FreshOCVS_And_Receipts', kmt_entries,
        kind='raw_multisurvey_and_receipts',
        desc='Public KMTNet 2016-2019 pySIS I-band raw/derived curves, newly acquired blind OCVS OGLE+Gaia raw files, and all acquisition/MOA/Rubin/completeness SHA-256 receipts.',
        generator='02_code/phase19_acquire.py',
    )

    # 1b. Derived OGLE + Gaia DR4 tables for newly acquired fresh OCVS controls (offline audit reproducibility)
    fr_aud = A / 'fresh_ocvs_ingest_audit.csv'
    if fr_aud.exists():
        fr_df = pd.read_csv(fr_aud, dtype={'source_id': str})
        fr_ok_sids = fr_df.loc[fr_df.status.eq('ok'), 'source_id'].tolist()
        fr_der_entries = []
        for sid in fr_ok_sids:
            op = D / 'derived_ogle' / f'{sid}.csv'
            if op.exists():
                fr_der_entries.append((str(op.relative_to(W)), op))
            gp_dir = D / 'derived_gaia' / sid
            if gp_dir.exists():
                for f in sorted(gp_dir.glob('*.csv')):
                    fr_der_entries.append((str(f.relative_to(W)), f))
        artefacts += make_split_zips(
            O, 'Phase19_FreshOCVS_Derived', fr_der_entries,
            kind='derived_fresh_ocvs',
            desc='Derived OGLE-IV and Gaia DR4 CCD/transit tables for the 177 newly acquired blind fresh OCVS controls (enables zero-network clean-checkout audit).',
            generator='02_code/phase19_acquire.py --stage fetch-fresh-ocvs',
        )

    # 2. Checksum manifest for all base derived OGLE + Gaia DR4 files (linked to immutable archives/v0.18.0/)
    base_rows = []
    for sub in ('derived_ogle', 'derived_gaia'):
        sp = D / sub
        if sp.exists():
            for p in sorted(sp.rglob('*.csv')):
                base_rows.append(dict(rel_path=str(p.relative_to(W)), bytes=int(p.stat().st_size), sha256=sha_file(p)))
    base_man = O / 'phase19_derived_base_manifest.csv'
    pd.DataFrame(base_rows).to_csv(base_man, index=False)
    cm = csv_meta(base_man)
    cm.update(kind='provenance_manifest', description='SHA-256 manifest of all derived OGLE-IV and Gaia DR4 per-source tables used in Phase 19 (raw upstream archives preserved in archives/v0.18.0/).', generator='02_code/phase19_pack.py')
    artefacts.append(cm)

    # 3. BLIND .npz injection arrays
    inj_entries = [(str(p.relative_to(W)), p) for p in sorted((V / 'injections').glob('*.npz'))]
    artefacts += make_split_zips(
        O, 'Phase19_BLIND_Injection_Arrays', inj_entries,
        kind='arrays',
        desc='Compressed .npz injection/control arrays for every hash-locked BLIND Phase 19 trial (reconstructible to <1e-8).',
        generator='02_code/phase19_blind.py --mode val',
    )

    # 4. Stage-3 CV fold predictions & evidence CSVs
    ev_entries = []
    for base in (V / 'evidence', DISC / 'evidence'):
        if base.exists():
            for p in sorted(base.rglob('*.csv')):
                ev_entries.append((str(p.relative_to(W)), p))
    if ev_entries:
        artefacts += make_split_zips(
            O, 'Phase19_Fold_Predictions_And_Evidence', ev_entries,
            kind='fold_evidence',
            desc='Zero-leakage 5-fold conditional Gaia AL CV predictions (both single-mode and symmetric ±u0 mixture columns), fold parameters, and visit-gap summaries.',
            generator='02_code/phase19_blind.py',
        )

    # 5. DEV calibration summaries & configs (small text/CSV)
    dev_dir = W / '03_validation/phase19/dev'
    if dev_dir.exists():
        dev_entries = [(str(p.relative_to(W)), p) for p in sorted(dev_dir.rglob('*')) if p.is_file() and ('evidence' not in p.parts) and ('shards' not in p.parts)]
        if dev_entries:
            artefacts += make_split_zips(
                O, 'Phase19_DEV_Calibration_Logs', dev_entries,
                kind='dev_calibration',
                desc='Field-disjoint DEV split calibration configs, draws, scores, and summaries executed strictly before BLIND lock.',
                generator='02_code/phase19_blind.py --mode dev',
            )

    # 6. Direct standalone CSVs
    direct_csvs = [
        ('phase19_val_scores.csv', V / 'val_scores.csv', 'val_scores', 'Per-object, per-trial hash-locked BLIND validation scores.'),
        ('phase19_discovery_scores.csv', DISC / 'discovery_scores.csv', 'discovery_scores', 'Per-object real multi-survey discovery search scores (G<=18.5, BWSB G<=18 flagged).'),
        ('phase19_draws.csv', V / 'draws.csv', 'draws_lock', 'Deterministic SHA-256-seeded BLIND draw parameters.'),
        ('phase19_blind_bwsb_cadences.csv', V / 'blind_bwsb_cadences.csv', 'cadences', 'Locked BLIND BWSB microlensing cadences.'),
        ('phase19_blind_ocvs_cadences.csv', V / 'blind_ocvs_cadences.csv', 'cadences', 'Locked BLIND & fresh OCVS variable-star negative controls.'),
        ('phase19_discovery_bwsb_g18_cadences.csv', V / 'discovery_bwsb_g18_cadences.csv', 'cadences', 'Locked primary real discovery search cadences (BWSB G<=18.0).'),
        ('phase19_discovery_bwsb_g185_cadences.csv', V / 'discovery_bwsb_g185_cadences.csv', 'cadences', 'Locked extended real discovery search cadences (BWSB G<=18.5).'),
        ('phase19_completeness_ledger.csv', D / 'completeness_ledger.csv', 'completeness', 'Complete per-source quality cuts, BWSB flags, KMTNet counts, and DEV/BLIND field split ledger.'),
        ('phase19_kmtnet_ogle_xcal.csv', A / 'kmtnet_ogle_xcal.csv', 'cross_calibration', 'Contemporaneous KMTNet vs OGLE-IV flux correlation and p2p_mad error-scale audit.'),
        ('phase19_sensitivity_curves.csv', REP / 'Phase19_sensitivity_curves.csv', 'sensitivity_curves', 'Empirical BLIND recovery efficiency binned by tE, |u0|, thetaE, G_mag, and survey_mode.'),
        ('phase19_summary.csv', REP / 'Phase19_summary.csv', 'summary', 'Aggregated Phase 19 BLIND & discovery metrics with IID and cluster 95% bounds.'),
    ]
    for dst_name, src, kind, desc in direct_csvs:
        if src.is_file():
            dst = O / dst_name
            dst.write_bytes(src.read_bytes())
            c_m = csv_meta(dst)
            c_m.update(kind=kind, description=desc)
            artefacts.append(c_m)

    # 7. Compact machine-readable .npz scores bundle
    if (V / 'val_scores.csv').is_file() and (DISC / 'discovery_scores.csv').is_file():
        vs = pd.read_csv(V / 'val_scores.csv', dtype={'source_id': str, 'event': str, 'trial': str}, low_memory=False)
        ds = pd.read_csv(DISC / 'discovery_scores.csv', dtype={'source_id': str, 'event': str}, low_memory=False)
        npz_out = O / 'phase19_scores_arrays.npz'
        num_v = ['dchi2_ground_null', 'dchi2_G_null', 'dchi2_AL_null', 'dchi2_joint_point', 'dchi2_joint_pt_trend_eq', 'dbic_pt_trend', 'ellis_thetaE', 'ellis_tE', 'ellis_u0', 'true_tE', 'true_u0', 'true_thetaE', 'gaia_g_mag']
        num_d = ['dchi2_ground_null', 'dchi2_G_null', 'dchi2_AL_null', 'dchi2_joint_point', 'dchi2_joint_pt_trend_eq', 'dbic_pt_trend', 'ellis_thetaE', 'ellis_tE', 'ellis_u0', 'gaia_g_mag']
        kw = dict(
            val_source_id=vs.source_id.astype(str).to_numpy(),
            val_trial=vs.trial.astype(str).to_numpy(),
            val_suite=vs.suite.astype(str).to_numpy(),
            val_survey_mode=vs.survey_mode.astype(str).to_numpy(),
            val_candidate=vs.candidate.astype(str).str.lower().eq('true').to_numpy(),
            val_reject_stage=vs.reject_stage.fillna('').astype(str).to_numpy(),
            disc_source_id=ds.source_id.astype(str).to_numpy(),
            disc_event=ds.event.astype(str).to_numpy(),
            disc_bwsb_g18=ds.bwsb_g18.astype(str).str.lower().eq('true').to_numpy() if 'bwsb_g18' in ds.columns else np.zeros(len(ds), dtype=bool),
            disc_candidate=ds.candidate.astype(str).str.lower().eq('true').to_numpy(),
            disc_reject_stage=ds.reject_stage.fillna('').astype(str).to_numpy(),
        )
        for c in num_v:
            if c in vs.columns:
                kw[f'val_{c}'] = pd.to_numeric(vs[c], errors='coerce').to_numpy(dtype=float)
        for c in num_d:
            if c in ds.columns:
                kw[f'disc_{c}'] = pd.to_numeric(ds[c], errors='coerce').to_numpy(dtype=float)
        np.savez_compressed(npz_out, **kw)
        artefacts.append(dict(filename=npz_out.name, bytes=int(npz_out.stat().st_size), sha256=sha_file(npz_out), kind='scores_arrays', description='Compact NumPy .npz bundle of all Phase 19 BLIND and discovery scalar score arrays.'))

    # 8. Standalone JSON, MD, PDF, LOCK, figures
    copies = [
        ('Phase19_LOCK.sha256', V / 'LOCK.sha256', 'lock'),
        ('Phase19_lock_meta.json', V / 'lock_meta.json', 'lock_meta'),
        ('Phase19_AUDIT.json', W / '03_validation/phase19/audit.json', 'audit'),
        ('Phase19_config.json', ROOT / '03_validation/phase19/phase19_config.json', 'config'),
        ('Phase19_PROTOCOL.md', ROOT / '03_validation/phase19/PROTOCOL.md', 'protocol'),
        ('Phase19_moa_access_audit.json', A / 'moa_access_audit.json', 'survey_audit'),
        ('Phase19_rubin_coverage_audit.json', A / 'rubin_coverage_audit.json', 'survey_audit'),
        ('Phase19_completeness_summary.json', A / 'completeness_summary.json', 'completeness_summary'),
        ('Phase19_RESULTS.json', REP / 'Phase19_RESULTS.json', 'results'),
        ('Phase19_REPORT.md', REP / 'Phase19_REPORT.md', 'report_md'),
        ('Phase19_REPORT.pdf', REP / 'Phase19_REPORT.pdf', 'report_pdf'),
    ]
    for dst_name, src, kind in copies:
        if src.is_file():
            dst = O / dst_name
            dst.write_bytes(src.read_bytes())
            artefacts.append(dict(filename=dst.name, bytes=int(dst.stat().st_size), sha256=sha_file(dst), kind=kind))

    fig_dir = REP / 'figures'
    if fig_dir.exists():
        f_entries = [(f'figures/{p.name}', p) for p in sorted(fig_dir.glob('*.png'))]
        if f_entries:
            artefacts += make_split_zips(O, 'Phase19_Figures', f_entries, kind='figures', desc='Publication-quality Phase 19 diagnostic and sensitivity figures.', generator='02_code/phase19_verify_and_report.py')

    # 9. Archive README with exact working CLI commands
    readme = f"""# Phase 19 Release Archive ({args.release})

Multi-survey (`OGLE-IV + KMTNet 2016-2019 pySIS + ESA Gaia DR4`), hash-locked blind validation & real discovery search fixing Phase 18's zero sensitivity.

## Reproducing & Auditing from a Clean Checkout

```bash
# 1. Verify archive integrity
sha256sum -c SHA256SUMS_{args.release}.txt

# 2. Run Phase 19 deterministic unit & regression tests
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 02_code/phase19_tests.py

# 3. Unpack Phase 18 base derived OGLE/Gaia + Phase 19 multi-survey/arrays/evidence into a work dir
WORK=/tmp/ellis_p19_repro
mkdir -p "$WORK/03_validation/phase19/blind" "$WORK/03_validation/phase19/acquisition" "$WORK/01_data/phase19"
for z in archives/v0.18.0/Phase18_OGLE_Raw_Derived_And_Receipts*.zip archives/v0.18.0/Phase18_Gaia_DR4_Raw_And_Derived*.zip; do
  unzip -qo "$z" -d "$WORK"
done
python3 02_code/phase19_acquire.py --stage ingest-base --work-dir "$WORK" --p18-dir "$WORK"
for z in archives/{args.release}/Phase19_*.zip; do
  unzip -qo "$z" -d "$WORK"
done
cp archives/{args.release}/Phase19_LOCK.sha256 "$WORK/03_validation/phase19/blind/LOCK.sha256"
cp archives/{args.release}/Phase19_lock_meta.json "$WORK/03_validation/phase19/blind/lock_meta.json"
cp archives/{args.release}/phase19_draws.csv "$WORK/03_validation/phase19/blind/draws.csv"
cp archives/{args.release}/phase19_blind_bwsb_cadences.csv "$WORK/03_validation/phase19/blind/blind_bwsb_cadences.csv"
cp archives/{args.release}/phase19_blind_ocvs_cadences.csv "$WORK/03_validation/phase19/blind/blind_ocvs_cadences.csv"
cp archives/{args.release}/phase19_discovery_bwsb_g18_cadences.csv "$WORK/03_validation/phase19/blind/discovery_bwsb_g18_cadences.csv"
cp archives/{args.release}/phase19_discovery_bwsb_g185_cadences.csv "$WORK/03_validation/phase19/blind/discovery_bwsb_g185_cadences.csv"
cp archives/{args.release}/phase19_completeness_ledger.csv "$WORK/01_data/phase19/completeness_ledger.csv"
cp archives/{args.release}/phase19_kmtnet_ogle_xcal.csv "$WORK/03_validation/phase19/acquisition/kmtnet_ogle_xcal.csv"
cp archives/{args.release}/Phase19_completeness_summary.json "$WORK/03_validation/phase19/acquisition/completeness_summary.json"
cp archives/{args.release}/Phase19_moa_access_audit.json "$WORK/03_validation/phase19/acquisition/moa_access_audit.json"
cp archives/{args.release}/Phase19_rubin_coverage_audit.json "$WORK/03_validation/phase19/acquisition/rubin_coverage_audit.json"

# 4. Run cryptographic lock + .npz reconstruction (<1e-8) + Stage-3 CV verification audit
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 02_code/phase19_blind.py --mode audit --work-dir "$WORK"
```

Check `Phase19_REPORT.md` and `Phase19_RESULTS.json` for full interpretation, sensitivity curves, and MOA/Rubin access audits.
"""
    (O / 'README.md').write_text(readme)
    artefacts.append(dict(filename='README.md', bytes=int((O / 'README.md').stat().st_size), sha256=sha_file(O / 'README.md'), kind='readme'))

    # Manifest + SHA256SUMS (include every file in O except SHA256SUMS/MANIFEST themselves)
    manifest = dict(release=args.release, phase=19, artefacts=artefacts)
    man_p = O / f'ARTEFACT_MANIFEST_{args.release}.json'
    man_p.write_text(json.dumps(manifest, indent=2) + '\n')
    sum_lines = []
    for p in sorted(O.iterdir()):
        if p.is_file() and p.name != f'SHA256SUMS_{args.release}.txt':
            sum_lines.append(f'{sha_file(p)}  {p.name}\n')
    (O / f'SHA256SUMS_{args.release}.txt').write_text(''.join(sum_lines))
    print(f'PHASE 19 PACKED {len(artefacts)} artefacts into {O}', flush=True)


if __name__ == '__main__':
    main()
