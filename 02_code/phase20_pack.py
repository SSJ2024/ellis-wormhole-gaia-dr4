"""Phase 20 release artefact packer & SHA-256 manifest generator.

Packages ALL raw outputs, score tables (CSV + Parquet), injection/null NPZ arrays,
candidate light-curve/fit NPZ arrays, Stage-3 CV evidence, DEV logs, Task 1 audit,
figures, reports, and lock files into <=42 MB zip archives + flat tables, writing
`SHA256SUMS_v0.20.0.txt` and `ARTEFACT_MANIFEST_v0.20.0.json`.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import zipfile
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
MAX_ZIP_BYTES = 40 * 1024 * 1024


def sha256_file(p):
    h = hashlib.sha256()
    with Path(p).open('rb') as f:
        for ch in iter(lambda: f.read(1 << 20), b''):
            h.update(ch)
    return h.hexdigest()


def pack_dir_split(files, base_dir, out_dir, prefix, max_bytes=MAX_ZIP_BYTES):
    """Zip files preserving relative path to `base_dir`, splitting into <=max_bytes parts."""
    files = sorted(Path(p) for p in files if Path(p).is_file())
    if not files:
        return []
    parts = []
    cur = []
    cur_sz = 0
    for fp in files:
        sz = fp.stat().st_size
        if cur and cur_sz + sz > max_bytes * 1.4:
            parts.append(cur)
            cur = []
            cur_sz = 0
        cur.append(fp)
        cur_sz += sz
    if cur:
        parts.append(cur)
    written = []
    for i, chunk in enumerate(parts, 1):
        name = f'{prefix}.zip' if len(parts) == 1 else f'{prefix}_part{i:02d}.zip'
        zp = Path(out_dir) / name
        with zipfile.ZipFile(zp, 'w', compression=zipfile.ZIP_DEFLATED, compresslevel=6) as zf:
            for fp in chunk:
                zf.write(fp, arcname=str(fp.relative_to(base_dir)))
        written.append(zp)
    return written


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--lock-dir', default='/home/antigravity/ellis_p20_work/blind')
    ap.add_argument('--disc-dir', default='/home/antigravity/ellis_p20_work/discovery')
    ap.add_argument('--followup-dir', default='/home/antigravity/ellis_p20_work/followup')
    ap.add_argument('--out-dir', default='/home/antigravity/ellis_p20_release')
    ap.add_argument('--repo-archive-dir', default=str(ROOT / 'archives/v0.20.0'))
    args = ap.parse_args()

    V = Path(args.lock_dir).resolve()
    D = Path(args.disc_dir).resolve()
    F = Path(args.followup_dir).resolve()
    O = Path(args.out_dir).resolve()
    R = Path(args.repo_archive_dir).resolve()
    for d in (O, R):
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True, exist_ok=True)

    rep_dir = ROOT / '03_validation/phase20/report'
    aud_dir = ROOT / '03_validation/phase20/audit'

    # 1. Flat core tables, metadata, lock, reports (copy to release dir)
    copies = [
        (ROOT / '03_validation/phase20/PREREGISTRATION.md', 'Phase20_PREREGISTRATION.md'),
        (ROOT / '03_validation/phase20/phase20_config.json', 'Phase20_config.json'),
        (V / 'LOCK.sha256', 'Phase20_LOCK.sha256'),
        (V / 'lock_meta.json', 'Phase20_lock_meta.json'),
        (V / 'audit.json', 'Phase20_AUDIT.json'),
        (V / 'validation_gate.json', 'Phase20_validation_gate.json'),
        (V / 'draws.csv', 'phase20_draws.csv'),
        (V / 'fresh_blind_cadences.csv', 'phase20_fresh_blind_cadences.csv'),
        (V / 'val_scores.csv', 'phase20_val_scores.csv'),
        (rep_dir / 'Phase20_REPORT.md', 'Phase20_REPORT.md'),
        (rep_dir / 'Phase20_REPORT.pdf', 'Phase20_REPORT.pdf'),
        (rep_dir / 'Phase20_RESULTS.json', 'Phase20_RESULTS.json'),
        (rep_dir / 'phase20_summary.csv', 'phase20_summary.csv'),
        (rep_dir / 'phase20_sensitivity_curves.csv', 'phase20_sensitivity_curves.csv'),
        (aud_dir / 'audit_summary.json', 'Phase20_audit_summary.json'),
        (aud_dir / 'phase19_benchmark_56_misses.csv', 'phase20_audit_benchmark_56_misses.csv'),
        (aud_dir / 'phase19_benchmark_64_audit.csv', 'phase20_audit_benchmark_64.csv'),
        (aud_dir / 'phase19_all_ellis_audit.csv', 'phase20_audit_all_808_ellis.csv'),
        (aud_dir / 'phase19_discovery_noise_diagnostics.csv', 'phase20_discovery_noise_diagnostics.csv'),
        (F / 'followup_summary.json', 'Phase20_followup_summary.json'),
    ]
    if (D / 'discovery_scores.csv').exists():
        copies.append((D / 'discovery_scores.csv', 'phase20_discovery_scores.csv'))

    for src, dst_name in copies:
        if src.exists():
            shutil.copy2(src, O / dst_name)

    # 2. Parquet exports of all major score tables (CSV + Parquet!)
    for csv_name in (
        'phase20_val_scores.csv',
        'phase20_discovery_scores.csv',
        'phase20_draws.csv',
        'phase20_audit_benchmark_64.csv',
        'phase20_audit_benchmark_56_misses.csv',
        'phase20_audit_all_808_ellis.csv',
    ):
        cp = O / csv_name
        if cp.exists():
            df = pd.read_csv(cp, dtype={'source_id': str, 'event': str, 'trial': str}, low_memory=False)
            df.to_parquet(O / csv_name.replace('.csv', '.parquet'), index=False)

    # 3. Consolidated numeric score arrays NPZ
    val_df = pd.read_csv(O / 'phase20_val_scores.csv', dtype={'source_id': str, 'trial': str}, low_memory=False)
    arr_pack = {}
    for col in val_df.columns:
        if pd.api.types.is_bool_dtype(val_df[col]):
            arr_pack[f'val_{col}'] = val_df[col].to_numpy(dtype=bool)
        elif pd.api.types.is_numeric_dtype(val_df[col]):
            arr_pack[f'val_{col}'] = val_df[col].to_numpy(dtype=float)
    if (O / 'phase20_discovery_scores.csv').exists():
        ddf = pd.read_csv(O / 'phase20_discovery_scores.csv', dtype={'source_id': str}, low_memory=False)
        for col in ddf.columns:
            if pd.api.types.is_bool_dtype(ddf[col]):
                arr_pack[f'disc_{col}'] = ddf[col].to_numpy(dtype=bool)
            elif pd.api.types.is_numeric_dtype(ddf[col]):
                arr_pack[f'disc_{col}'] = ddf[col].to_numpy(dtype=float)
    np.savez_compressed(O / 'phase20_scores_arrays.npz', **arr_pack)

    # 4. Zipped raw arrays, shards, CV evidence, DEV logs, candidate fit arrays, and figures
    inj_files = list((V / 'injections').glob('*.npz')) if (V / 'injections').exists() else []
    pack_dir_split(inj_files, V.parent, O, 'Phase20_BLIND_And_Null_Injection_Arrays')

    ev_files = []
    if (V / 'evidence').exists():
        ev_files += list((V / 'evidence').rglob('*'))
    if (D / 'evidence').exists():
        ev_files += list((D / 'evidence').rglob('*'))
    if ev_files:
        pack_dir_split([p for p in ev_files if p.is_file()], V.parent, O, 'Phase20_CV_Evidence_And_Fold_Predictions')

    shard_files = []
    if (V / 'shards').exists():
        shard_files += list((V / 'shards').glob('*.csv'))
    if (D / 'shards').exists():
        shard_files += list((D / 'shards').glob('*.csv'))
    if shard_files:
        pack_dir_split(shard_files, V.parent, O, 'Phase20_Raw_PerSource_Shards')

    cand_npzs = list((F / 'candidate_fit_arrays').glob('*.npz')) if (F / 'candidate_fit_arrays').exists() else []
    if cand_npzs:
        pack_dir_split(cand_npzs, F.parent, O, 'Phase20_Candidate_LightCurve_Fit_Arrays')

    fig_files = list((rep_dir / 'figures').glob('*.png')) if (rep_dir / 'figures').exists() else []
    if fig_files:
        pack_dir_split(fig_files, rep_dir, O, 'Phase20_Figures')

    dev_files = [p for p in (ROOT / '03_validation/phase20/dev').rglob('*') if p.is_file()]
    if dev_files:
        pack_dir_split(dev_files, ROOT / '03_validation/phase20', O, 'Phase20_DEV_Logs_And_Shards')

    # 5. Manifest + SHA256SUMS
    assets = []
    sum_lines = []
    for fp in sorted(O.iterdir()):
        if not fp.is_file() or fp.name in ('SHA256SUMS_v0.20.0.txt', 'ARTEFACT_MANIFEST_v0.20.0.json'):
            continue
        h = sha256_file(fp)
        sz = int(fp.stat().st_size)
        assets.append(dict(name=fp.name, bytes=sz, sha256=h))
        sum_lines.append(f'{h}  {fp.name}\n')
    manifest = dict(release='v0.20.0', phase=20, n_assets=len(assets), total_bytes=int(sum(a['bytes'] for a in assets)), assets=assets)
    (O / 'ARTEFACT_MANIFEST_v0.20.0.json').write_text(json.dumps(manifest, indent=2) + '\n')
    mh = sha256_file(O / 'ARTEFACT_MANIFEST_v0.20.0.json')
    sum_lines.append(f'{mh}  ARTEFACT_MANIFEST_v0.20.0.json\n')
    (O / 'SHA256SUMS_v0.20.0.txt').write_text(''.join(sorted(sum_lines, key=lambda s: s.split()[1])))

    # Copy lightweight non-array manifests/reports/scores into repo archives/v0.20.0/ (keep huge NPZ zips on GitHub Release!)
    for fp in sorted(O.iterdir()):
        if fp.is_file() and fp.stat().st_size <= 25 * 1024 * 1024:
            shutil.copy2(fp, R / fp.name)

    print(f"PACKED {len(assets)} assets (+ manifest + SHA256SUMS), total {manifest['total_bytes']/1e6:.2f} MB into {O}")
    for a in assets:
        print(f"  {a['name']:58s} {a['bytes']:10d} bytes")


if __name__ == '__main__':
    main()
