"""Package Phase 18 raw OGLE-IV + Gaia DR4 data, receipts, scores, .npz arrays, fold evidence, manifest, and SHA-256 sums."""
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
MAX_ZIP_BYTES = 55 * 1024 * 1024  # keep every archive comfortably below GitHub push limits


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
    """Split entries into deterministic ZIP parts so every file stays < 55 MB."""
    entries = sorted(set(entries), key=lambda x: x[0])
    if not entries:
        return []
    # Estimate compressed size safely (~0.35 for CSV/text, 1.0 for already-compressed .npz/.gz)
    groups = []
    cur = []
    cur_est = 0
    for arc, path in entries:
        sz = path.stat().st_size
        est = sz if arc.endswith(('.npz', '.gz', '.zip')) else int(sz * 0.35) + 512
        if cur and cur_est + est > max_bytes:
            groups.append(cur)
            cur = []
            cur_est = 0
        cur.append((arc, path))
        cur_est += est
    if cur:
        groups.append(cur)
    infos = []
    for idx, grp in enumerate(groups, 1):
        name = f'{base_name}.zip' if len(groups) == 1 else f'{base_name}_part{idx:02d}.zip'
        info = make_zip(out_dir / name, grp)
        info.update(kind=kind, description=desc, generator=generator)
        if info['bytes'] > 95 * 1024 * 1024:
            raise RuntimeError(f'{name} exceeded 95 MB ({info["bytes"]} bytes); reduce max_bytes')
        infos.append(info)
    return infos


def csv_meta(p):
    full = pd.read_csv(p, low_memory=False)
    meta = dict(
        filename=p.name,
        bytes=int(p.stat().st_size),
        sha256=sha_file(p),
        rows=int(len(full)),
        columns=list(full.columns),
    )
    if 'source_id' in full.columns:
        meta['object_count'] = int(full['source_id'].astype(str).nunique())
    return meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_p18_work')
    ap.add_argument('--out-dir', default=str(ROOT / 'archives/v0.18.0'))
    ap.add_argument('--release', default='v0.18.0')
    args = ap.parse_args()

    W = Path(args.work_dir).resolve()
    O = Path(args.out_dir).resolve()
    O.mkdir(parents=True, exist_ok=True)
    R18 = ROOT / '03_validation/phase18'
    D = W / '01_data/phase18'
    A = W / '03_validation/phase18/acquisition'
    V = W / '03_validation/phase18/blind'
    DISC = W / '03_validation/phase18/discovery'

    artefacts = []

    # 1. OGLE-IV metadata, crossmatch tables, TAP receipts, and raw OGLE light curves
    ogle_entries = []
    for p in sorted((D / 'metadata').glob('*')):
        if p.is_file():
            ogle_entries.append((str(p.relative_to(W)), p))
    for fn in ('ogle_targets.csv', 'gaia_cone_candidates.csv', 'crossmatch_all.csv', 'cohort_selected.csv'):
        p = D / fn
        if p.exists():
            ogle_entries.append((str(p.relative_to(W)), p))
    for p in sorted((D / 'raw_ogle').glob('*.dat')):
        ogle_entries.append((str(p.relative_to(W)), p))
    for p in sorted((D / 'derived_ogle').glob('*.csv')):
        ogle_entries.append((str(p.relative_to(W)), p))
    for p in sorted(A.rglob('*')):
        if p.is_file() and p.suffix != '.tmp':
            ogle_entries.append((str(p.relative_to(W)), p))
    artefacts += make_split_zips(
        O, 'Phase18_OGLE_Raw_Derived_And_Receipts', ogle_entries,
        kind='raw_ogle_and_receipts',
        desc='OGLE-IV metadata (EWS 2014-2019 lenses.par, GD B1/B2, Skowron errcorr), raw & derived I-band curves, crossmatch tables, and TAP/DataLink/OGLE SHA-256 receipts.',
        generator='02_code/phase18_acquire.py',
    )

    # 2. Gaia DR4 raw epoch CSVs & derived CCD/transit tables (per-source; skip duplicate batch copies if huge)
    gaia_raw_entries = []
    for sub in ('raw_gaia', 'derived'):
        sp = D / sub
        if sp.exists():
            for p in sorted(sp.rglob('*.csv')):
                gaia_raw_entries.append((str(p.relative_to(W)), p))
    artefacts += make_split_zips(
        O, 'Phase18_Gaia_DR4_Raw_And_Derived', gaia_raw_entries,
        kind='raw_gaia_dr4',
        desc='ESA Gaia DR4 per-source DataLink epoch_photometry and epoch_astrometry CSVs plus derived CCD/transit tables for all crossmatched OGLE+Gaia targets.',
        generator='02_code/phase18_acquire.py --stage fetch',
    )

    # 3. VAL_SKY .npz injection arrays
    inj_entries = [(str(p.relative_to(W)), p) for p in sorted((V / 'injections').glob('*.npz'))]
    artefacts += make_split_zips(
        O, 'Phase18_VAL_SKY_Injection_Arrays', inj_entries,
        kind='arrays',
        desc='Compressed .npz arrays (ratio_I, ratio_G, al_shift, fi, fg, wa, and backgrounds) for every locked VAL_SKY trial.',
        generator='02_code/phase18_blind.py --mode val',
    )

    # 4. Fold predictions & evidence CSVs
    ev_entries = []
    for base in (V / 'evidence', DISC / 'evidence'):
        if base.exists():
            for p in sorted(base.rglob('*.csv')):
                ev_entries.append((str(p.relative_to(W)), p))
    if ev_entries:
        artefacts += make_split_zips(
            O, 'Phase18_Fold_Predictions_And_Evidence', ev_entries,
            kind='fold_evidence',
            desc='Zero-leakage 5-fold conditional Gaia AL CV prediction tables, fold parameters, and visit-gap summaries.',
            generator='02_code/phase18_blind.py',
        )

    # 5. Direct standalone CSVs
    direct_csvs = [
        ('phase18_val_scores.csv', V / 'val_scores.csv', 'val_scores', 'Per-object, per-trial blind VAL_SKY scores.', '02_code/phase18_blind.py --mode val'),
        ('phase18_discovery_scores.csv', DISC / 'discovery_scores.csv', 'discovery_scores', 'Per-object real OGLE+Gaia DISCOVERY search scores.', '02_code/phase18_blind.py --mode discovery'),
        ('phase18_draws.csv', V / 'draws.csv', 'draws_lock', 'Hash-locked deterministic draw parameters for VAL_SKY.', '02_code/phase18_blind.py --mode lock'),
        ('phase18_coverage.csv', V / 'coverage.csv', 'coverage', 'Complete crossmatch/pairing/ingest coverage ledger.', '02_code/phase18_blind.py --mode lock'),
        ('phase18_val_gd_cadences.csv', V / 'val_gd_cadences.csv', 'cadences', 'Eligible VAL_SKY_GD cadences.', '02_code/phase18_blind.py --mode lock'),
        ('phase18_val_ocvs_cadences.csv', V / 'val_ocvs_cadences.csv', 'cadences', 'Eligible VAL_SKY_OCVS variable controls.', '02_code/phase18_blind.py --mode lock'),
        ('phase18_discovery_cadences.csv', V / 'discovery_cadences.csv', 'cadences', 'Eligible DISCOVERY OGLE+Gaia cadences.', '02_code/phase18_blind.py --mode lock'),
        ('phase18_summary.csv', R18 / 'summary.csv', 'summary', 'Aggregated Phase 18 blind validation and discovery metrics with confidence bounds.', '02_code/phase18_verify_and_report.py'),
    ]
    for dst_name, src, kind, desc, gen in direct_csvs:
        if src.is_file():
            dst = O / dst_name
            dst.write_bytes(src.read_bytes())
            cm = csv_meta(dst)
            cm.update(kind=kind, description=desc, generator=gen)
            artefacts.append(cm)

    # 6. Compact .npz scores bundle
    if (V / 'val_scores.csv').is_file() and (DISC / 'discovery_scores.csv').is_file():
        vs = pd.read_csv(V / 'val_scores.csv', dtype={'source_id': str, 'event': str, 'trial': str}, low_memory=False)
        ds = pd.read_csv(DISC / 'discovery_scores.csv', dtype={'source_id': str, 'event': str}, low_memory=False)
        npz_out = O / 'phase18_scores_arrays.npz'
        np.savez_compressed(
            npz_out,
            val_source_id=vs.source_id.astype(str).to_numpy(),
            val_trial=vs.trial.astype(str).to_numpy(),
            val_truth=vs.truth.astype(str).to_numpy(),
            val_cohort=vs.cohort.astype(str).to_numpy(),
            val_candidate=vs.candidate.astype(str).str.lower().eq('true').to_numpy(),
            val_dchi2_I_null=pd.to_numeric(vs.get('dchi2_I_null'), errors='coerce').to_numpy(float),
            val_dchi2_G_null=pd.to_numeric(vs.get('dchi2_G_null'), errors='coerce').to_numpy(float),
            val_dchi2_AL_null=pd.to_numeric(vs.get('dchi2_AL_null'), errors='coerce').to_numpy(float),
            val_dchi2_joint_point=pd.to_numeric(vs.get('dchi2_joint_point'), errors='coerce').to_numpy(float),
            disc_source_id=ds.source_id.astype(str).to_numpy(),
            disc_event=ds.event.astype(str).to_numpy(),
            disc_cohort=ds.cohort.astype(str).to_numpy(),
            disc_candidate=ds.candidate.astype(str).str.lower().eq('true').to_numpy(),
            disc_near_miss=ds.near_miss.astype(str).str.lower().eq('true').to_numpy(),
            disc_dchi2_I_null=pd.to_numeric(ds.get('dchi2_I_null'), errors='coerce').to_numpy(float),
            disc_dchi2_G_null=pd.to_numeric(ds.get('dchi2_G_null'), errors='coerce').to_numpy(float),
            disc_dchi2_AL_null=pd.to_numeric(ds.get('dchi2_AL_null'), errors='coerce').to_numpy(float),
            disc_dchi2_joint_point=pd.to_numeric(ds.get('dchi2_joint_point'), errors='coerce').to_numpy(float),
        )
        artefacts.append(dict(
            filename=npz_out.name, bytes=int(npz_out.stat().st_size), sha256=sha_file(npz_out),
            kind='summary_arrays', description='Compact NumPy .npz bundle of VAL_SKY and DISCOVERY key scores and flags.',
            generator='02_code/phase18_pack.py',
        ))

    # 7. Protocol, lock, results JSON, audit JSON, PDF report
    for dst_name, src, kind, desc in [
        ('Phase18_PROTOCOL.md', R18 / 'PROTOCOL.md', 'protocol', 'Pre-registered Phase 18 OGLE-IV + Gaia DR4 protocol.'),
        ('Phase18_LOCK.sha256', V / 'LOCK.sha256', 'lock', 'Pre-scoring SHA-256 lock of code, protocol, crossmatch, cadences, and draws.'),
        ('Phase18_RESULTS.json', R18 / 'RESULTS.json', 'results_json', 'Structured Phase 18 validation gates, discovery outcome, sensitivity, and rate bounds.'),
        ('Phase18_AUDIT.json', W / '03_validation/phase18/audit.json', 'audit_json', 'Independent lock, .npz reconstruction, and CV table audit summary.'),
        ('Phase18_post_lock_diagnostics.json', R18 / 'post_lock_diagnostics.json', 'diagnostics_json', 'Read-only post-lock diagnostics (do not alter locked Phase 18 verdict).'),
        ('Phase18_REPORT.md', R18 / 'REPORT.md', 'report_md', 'Markdown Phase 18 OGLE-IV + Gaia DR4 report with post-lock addendum.'),
        ('Phase18_Validation_And_Search_Report.pdf', R18 / 'Phase18_Validation_And_Search_Report.pdf', 'report_pdf', 'Formatted Phase 18 OGLE-IV + Gaia DR4 scientific report PDF.'),
    ]:
        if src.is_file():
            dst = O / dst_name
            dst.write_bytes(src.read_bytes())
            artefacts.append(dict(filename=dst.name, bytes=int(dst.stat().st_size), sha256=sha_file(dst), kind=kind, description=desc, generator='02_code/phase18_verify_and_report.py'))

    manifest = dict(
        release=args.release,
        data_credits=[
            'ESA/Gaia/DPAC (https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/)',
            'OGLE-IV EWS (Udalski et al. 2015, Acta Astron. 65, 1), Galactic Disk Microlensing (Mroz et al. 2020, ApJS 249, 16), Errorbars (Skowron et al. 2016, Acta Astron. 66, 1), and OCVS (Soszynski et al.)',
        ],
        artefacts=artefacts,
    )
    m_path = O / f'ARTEFACT_MANIFEST_{args.release}.json'
    m_path.write_text(json.dumps(manifest, indent=2) + '\n')
    (R18 / f'ARTEFACT_MANIFEST_{args.release}.json').write_text(json.dumps(manifest, indent=2) + '\n')

    sums_lines = [f"{a['sha256']}  {a['filename']}\n" for a in artefacts]
    sums_lines.append(f"{sha_file(m_path)}  {m_path.name}\n")
    (O / f'SHA256SUMS_{args.release}.txt').write_text(''.join(sums_lines))
    (R18 / f'SHA256SUMS_{args.release}.txt').write_text(''.join(sums_lines))
    print(f'PACKED {len(artefacts)} artefacts into {O} ({sum(a["bytes"] for a in artefacts)/1e6:.2f} MB)', flush=True)


if __name__ == '__main__':
    main()
