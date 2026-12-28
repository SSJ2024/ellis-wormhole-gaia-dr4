"""Package Phase 17 raw Gaia DR4 data, scores, .npz arrays, fold evidence, and manifest."""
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


def sha_bytes(b):
    return hashlib.sha256(b).hexdigest()


def sha_file(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda: f.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def make_zip(dest, entries):
    """entries: list of (arcname, Path). Fixed timestamp for deterministic packs."""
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


def csv_meta(p):
    full = pd.read_csv(p, low_memory=False)
    sample = full.head(5)
    meta = dict(
        filename=p.name,
        bytes=int(p.stat().st_size),
        sha256=sha_file(p),
        rows=int(len(full)),
        columns=list(full.columns),
        dtypes={k: str(v) for k, v in sample.dtypes.items()},
    )
    if 'source_id' in full.columns:
        meta['object_count'] = int(full['source_id'].astype(str).nunique())
    return meta


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--work-dir', default='/home/antigravity/ellis_work_p17')
    ap.add_argument('--p16-root', default='/home/antigravity/ellis_work')
    ap.add_argument('--out-dir', default='/home/antigravity/release_v0.17.0')
    args = ap.parse_args()

    W = Path(args.work_dir).resolve()
    W16 = Path(args.p16_root).resolve()
    O = Path(args.out_dir).resolve()
    O.mkdir(parents=True, exist_ok=True)
    R17 = ROOT / '03_validation/phase17'

    artefacts = []

    # 1. Raw + derived Gaia DR4 Q01-Q06 data + acquisition logs
    d17 = W / '01_data/phase17_fresh'
    acq17 = W / '03_validation/phase17/acquisition'
    raw_entries = [(str(p.relative_to(W)), p) for p in sorted(d17.rglob('*')) if p.is_file() and p.suffix != '.tmp']
    raw_entries += [(str(p.relative_to(W)), p) for p in sorted(acq17.rglob('*')) if p.is_file() and p.suffix != '.tmp']
    info = make_zip(O / 'Phase17_Gaia_DR4_Q01_Q06_Raw_And_Derived.zip', raw_entries)
    info.update(
        kind='raw_data',
        description='ESA Gaia DR4 catalogue selections, DataLink raw epoch CSVs, derived CCD/transit tables, and TAP/DataLink SHA-256 receipts for sky-disjoint cones Q01-Q06.',
        generator='02_code/phase17_acquire.py --work-dir <work>',
        object_count=int(len(pd.read_csv(d17 / 'sample.csv'))),
    )
    artefacts.append(info)

    # 2. Completed R03/R04 addendum (the 10 sources previously missing astrometry in v0.16.0)
    add_dir = W16 / '01_data/phase16_fresh_addendum'
    if add_dir.exists():
        add_entries = [(str(p.relative_to(W16)), p) for p in sorted(add_dir.rglob('*')) if p.is_file() and p.suffix != '.tmp']
        info = make_zip(O / 'Phase16_Fresh_R03_R04_Addendum_Raw_And_Derived.zip', add_entries)
        info.update(
            kind='raw_data_addendum',
            description='The 10 Phase 16 fresh R03/R04 stable sources whose epoch_astrometry previously timed out in v0.16.0, now retrieved with SHA-256 receipts and ingested.',
            generator='02_code/phase17_acquire.py --ingest-r03-r04',
            object_count=10,
        )
        artefacts.append(info)

    # 3. Injection & observed .npz arrays for Q01-Q06
    inj_dir = W / '03_validation/phase17/blind/injections'
    inj_entries = [(str(p.relative_to(W)), p) for p in sorted(inj_dir.glob('*.npz'))]
    info = make_zip(O / 'Phase17_Q01_Q06_Injection_Arrays.zip', inj_entries)
    sample_npz = sorted(inj_dir.glob('*.npz'))[0]
    with np.load(sample_npz, allow_pickle=False) as z:
        npz_schema = {k: str(z[k].dtype) for k in z.files}
    info.update(
        kind='arrays',
        description='Exact per-trial compressed .npz arrays (ratio, ccd_shift, G_flux, AL, al_shift) for every locked Q01-Q06 blind trial (including uninjected observed trials).',
        generator='02_code/phase17_blind.py --work-dir <work>',
        array_schema=npz_schema,
    )
    artefacts.append(info)

    # 4. Per-object fold evidence (P13b, P15R, P16, P17 CSVs)
    ev_dir = W / '03_validation/phase17/blind/evidence'
    ev_entries = [(str(p.relative_to(W)), p) for p in sorted(ev_dir.rglob('*')) if p.is_file() and p.suffix != '.tmp']
    rep_ev = W / '03_validation/phase17/replay/evidence'
    if rep_ev.exists():
        ev_entries += [(str(p.relative_to(W)), p) for p in sorted(rep_ev.rglob('*')) if p.is_file() and p.suffix != '.tmp']
    info = make_zip(O / 'Phase17_Fold_Predictions_And_Evidence.zip', ev_entries)
    info.update(
        kind='fold_evidence',
        description='Per-visit/transit CV predictions, fold parameters, P15R competitor G/AL fits, and P17 point_trend visit-gap evidence tables for Q01-Q06 blind and retrospective replays.',
        generator='02_code/phase17_blind.py and 02_code/phase17_replay.py',
    )
    artefacts.append(info)

    # 5. Standalone CSVs for immediate direct inspection (scores, draws, cadences, summary)
    direct_csvs = [
        ('phase17_blind_scores.csv', W / '03_validation/phase17/blind/scores.csv', 'scores', 'Per-object, per-trial blind validation scores across P13b, P15R, P16, and P17 on Q01-Q06.', '02_code/phase17_blind.py'),
        ('phase17_blind_draws.csv', W / '03_validation/phase17/blind/draws.csv', 'draws_lock', 'Hash-locked deterministic draw parameters for every Q01-Q06 trial.', '02_code/phase17_blind.py --draw-only'),
        ('phase17_blind_cadences.csv', W / '03_validation/phase17/blind/cadences.csv', 'cadences', 'Selected eligible Gaia DR4 cadence list for Q01-Q06.', '02_code/phase17_blind.py --draw-only'),
        ('phase17_blind_coverage.csv', W / '03_validation/phase17/blind/coverage.csv', 'coverage', 'Complete selection/pairing/ingest coverage ledger for all selected Q01-Q06 targets.', '02_code/phase17_blind.py --draw-only'),
        ('phase17_replay_scores.csv', W / '03_validation/phase17/replay/replay_scores.csv', 'replay_scores', 'Retrospective Phase 17 replay scores across Phase 16 archive (3,600), R06 (210), and R01-R05 (910).', '02_code/phase17_replay.py'),
        ('phase17_p16_fresh_real_scores.csv', W / '03_validation/phase17/replay/p16_fresh_real_scores.csv', 'real_scores', 'Uninjected real Gaia DR4 scores for phase16_fresh (80) + completed R03/R04 addendum (10).', '02_code/phase17_replay.py'),
        ('phase17_summary.csv', R17 / 'summary.csv', 'summary', 'Aggregated blind Q01-Q06 metrics, sensitivity, false-flag counts, and one-sided 95% bounds.', '02_code/phase17_verify_and_report.py'),
    ]
    for dst_name, src_path, kind, desc, gen in direct_csvs:
        if src_path.is_file():
            dst = O / dst_name
            dst.write_bytes(src_path.read_bytes())
            cm = csv_meta(dst)
            cm.update(kind=kind, description=desc, generator=gen)
            artefacts.append(cm)

    # 6. Summary compact .npz array bundle for instant Python loading of scores/margins
    bs = pd.read_csv(W / '03_validation/phase17/blind/scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    npz_out = O / 'phase17_scores_arrays.npz'
    np.savez_compressed(
        npz_out,
        source_id=bs['source_id'].astype(str).to_numpy(),
        trial=bs['trial'].astype(str).to_numpy(),
        truth=bs['truth'].astype(str).to_numpy(),
        group=bs['group'].astype(str).to_numpy(),
        p13b_strict_screened=bs['p13b_strict_screened'].astype(str).str.lower().eq('true').to_numpy(),
        p15r_strict_screened=bs['p15r_strict_screened'].astype(str).str.lower().eq('true').to_numpy(),
        p16_screened=bs['p16_screened'].astype(str).str.lower().eq('true').to_numpy(),
        p17_screened=bs['p17_screened'].astype(str).str.lower().eq('true').to_numpy(),
        p13b_uw_delta=pd.to_numeric(bs.get('p13b_uw_delta'), errors='coerce').to_numpy(float),
        p15r_bic_gap=pd.to_numeric(bs.get('p15r_bic_gap'), errors='coerce').to_numpy(float),
        p16_point_visit_gap=pd.to_numeric(bs.get('p16_point_visit_gap'), errors='coerce').to_numpy(float),
        p16_tied_visit_gap=pd.to_numeric(bs.get('p16_tied_visit_gap'), errors='coerce').to_numpy(float),
        p17_point_trend_visit_gap=pd.to_numeric(bs.get('p17_point_trend_visit_gap'), errors='coerce').to_numpy(float),
        p17_point_trend_delete_best_gap=pd.to_numeric(bs.get('p17_point_trend_delete_best_gap'), errors='coerce').to_numpy(float),
    )
    with np.load(npz_out, allow_pickle=True) as z:
        s_schema = {k: f'{z[k].dtype} shape={z[k].shape}' for k in z.files}
    artefacts.append(dict(
        filename=npz_out.name,
        bytes=int(npz_out.stat().st_size),
        sha256=sha_file(npz_out),
        rows=int(len(bs)),
        kind='summary_arrays',
        description='Compact NumPy .npz array bundle containing Q01-Q06 IDs, detector boolean flags, and predictive gap vectors.',
        generator='02_code/phase17_pack.py',
        array_schema=s_schema,
    ))

    # 7. PDF report & LOCK.sha256 & RESULTS.json
    for dst_name, src_path, kind, desc in [
        ('Phase17_Validation_Report.pdf', R17 / 'Phase17_Validation_Report.pdf', 'report_pdf', 'Formatted Phase 17 validation report PDF.'),
        ('Phase17_LOCK.sha256', W / '03_validation/phase17/blind/LOCK.sha256', 'lock', 'Pre-scoring SHA-256 lock of code, protocol, cadences, coverage, and draws.'),
        ('Phase17_RESULTS.json', R17 / 'RESULTS.json', 'results_json', 'Structured Phase 17 gate outcomes, metrics, audit counts, and witness checks.'),
    ]:
        if src_path.is_file():
            dst = O / dst_name
            dst.write_bytes(src_path.read_bytes())
            artefacts.append(dict(filename=dst.name, bytes=int(dst.stat().st_size), sha256=sha_file(dst), kind=kind, description=desc, generator='02_code/phase17_verify_and_report.py'))

    manifest = dict(
        release='v0.17.0',
        data_credit='ESA/Gaia/DPAC (https://gea.esac.esa.int/archive/documentation/GDR4/Miscellaneous/sec_credit_and_citation_instructions/)',
        artefacts=artefacts,
    )
    m_path = O / 'ARTEFACT_MANIFEST_v0.17.0.json'
    m_path.write_text(json.dumps(manifest, indent=2) + '\n')
    (R17 / 'ARTEFACT_MANIFEST_v0.17.0.json').write_text(json.dumps(manifest, indent=2) + '\n')

    sums_lines = [f"{a['sha256']}  {a['filename']}\n" for a in artefacts]
    sums_lines.append(f"{sha_file(m_path)}  {m_path.name}\n")
    (O / 'SHA256SUMS_v0.17.0.txt').write_text(''.join(sums_lines))
    (R17 / 'SHA256SUMS_v0.17.0.txt').write_text(''.join(sums_lines))

    print('PACKED', len(artefacts), 'artefacts into', O, 'total bytes:', sum(a['bytes'] for a in artefacts), flush=True)


if __name__ == '__main__':
    main()
