"""Phase 21 release artefact packer & SHA-256 manifest generator.

Packages ALL raw outputs, score tables (CSV + Parquet), injection/null NPZ arrays,
Stage-3 CV evidence, DEV logs, Phase 20 blind-miss audit, figures, reports,
pre-registration, config, and lock files into <=40 MB zip archives + flat tables,
writing `SHA256SUMS_v0.21.0.txt` and `ARTEFACT_MANIFEST_v0.21.0.json` and copying
byte-identically to `archives/v0.21.0/` with 100% size and SHA-256 verification.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import zipfile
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
    files = sorted(Path(p) for p in files if Path(p).is_file())
    if not files:
        return []
    parts, cur, cur_sz = [], [], 0
    for fp in files:
        sz = fp.stat().st_size
        if cur and cur_sz + sz > max_bytes * 1.4:
            parts.append(cur)
            cur, cur_sz = [], 0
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
    ap.add_argument('--lock-dir', default='/home/antigravity/ellis_p21_work/blind')
    ap.add_argument('--disc-dir', default='/home/antigravity/ellis_p21_work/discovery')
    ap.add_argument('--out-dir', default='/home/antigravity/ellis_p21_release')
    ap.add_argument('--repo-archive-dir', default=str(ROOT / 'archives/v0.21.0'))
    args = ap.parse_args()

    V = Path(args.lock_dir).resolve()
    D = Path(args.disc_dir).resolve()
    O = Path(args.out_dir).resolve()
    R = Path(args.repo_archive_dir).resolve()
    for d in (O, R):
        if d.exists():
            shutil.rmtree(d)
        d.mkdir(parents=True, exist_ok=True)

    rep_dir = ROOT / '03_validation/phase21/report'
    aud_dir = ROOT / '03_validation/phase21/audit'

    copies = [
        (ROOT / '03_validation/phase21/PREREGISTRATION.md', 'Phase21_PREREGISTRATION.md'),
        (ROOT / '03_validation/phase21/phase21_config.json', 'Phase21_config.json'),
        (V / 'LOCK.sha256', 'Phase21_LOCK.sha256'),
        (V / 'lock_meta.json', 'Phase21_lock_meta.json'),
        (V / 'draws.csv', 'phase21_draws.csv'),
        (V / 'fresh_blind_cadences.csv', 'phase21_fresh_blind_cadences.csv'),
        (V / 'val_scores.csv', 'phase21_val_scores.csv'),
        (V / 'validation_gate.json', 'Phase21_validation_gate.json'),
        (V / 'audit.json', 'Phase21_AUDIT.json'),
        (rep_dir / 'Phase21_REPORT.md', 'Phase21_REPORT.md'),
        (rep_dir / 'Phase21_REPORT.pdf', 'Phase21_REPORT.pdf'),
        (rep_dir / 'Phase21_RESULTS.json', 'Phase21_RESULTS.json'),
        (rep_dir / 'phase21_summary.csv', 'phase21_summary.csv'),
        (rep_dir / 'phase21_sensitivity_curves.csv', 'phase21_sensitivity_curves.csv'),
        (rep_dir / 'phase21_discovery_funnel.csv', 'phase21_discovery_funnel.csv'),
        (aud_dir / 'phase20_all_448_ellis_audit.csv', 'phase21_audit_p20_all_448_ellis.csv'),
        (aud_dir / 'phase20_all_448_ellis_audit.parquet', 'phase21_audit_p20_all_448_ellis.parquet'),
        (aud_dir / 'phase20_audit_summary.json', 'Phase21_audit_p20_summary.json'),
        (aud_dir / 'phase20_cv_fold_stability_audit.csv', 'phase21_audit_p20_cv_stability.csv'),
        (aud_dir / 'phase20_explicit_null_795_summary.csv', 'phase21_audit_p20_explicit_null_795.csv'),
        (aud_dir / 'phase20_real_discovery_noise_diag.csv', 'phase21_audit_p20_real_discovery_noise.csv'),
    ]
    if (D / 'discovery_scores.csv').exists():
        copies.append((D / 'discovery_scores.csv', 'phase21_discovery_scores.csv'))

    for src, dst_name in copies:
        if src.exists():
            shutil.copy2(src, O / dst_name)

    # Parquet mirrors of core score tables
    for csv_name in ('phase21_draws.csv', 'phase21_val_scores.csv', 'phase21_discovery_scores.csv'):
        cp = O / csv_name
        if cp.exists():
            df = pd.read_csv(cp, dtype={'source_id': str, 'trial': str, 'event': str}, low_memory=False)
            df.to_parquet(O / csv_name.replace('.csv', '.parquet'), index=False)

    # Zip groups
    if (rep_dir / 'figures').exists():
        pack_dir_split(list((rep_dir / 'figures').glob('*.png')), rep_dir, O, 'Phase21_Figures')
    if (V / 'injections').exists():
        pack_dir_split(list((V / 'injections').glob('*.npz')), V.parent, O, 'Phase21_BLIND_And_Null_Injection_Arrays')
    ev_files = []
    if (V / 'evidence').exists():
        ev_files += list((V / 'evidence').rglob('*.csv'))
    if (D / 'evidence').exists():
        ev_files += list((D / 'evidence').rglob('*.csv'))
    if ev_files:
        pack_dir_split(ev_files, V.parent, O, 'Phase21_CV_Evidence_And_Fold_Predictions')
    shard_files = []
    if (V / 'shards').exists():
        shard_files += list((V / 'shards').glob('*.csv'))
    if (D / 'shards').exists():
        shard_files += list((D / 'shards').glob('*.csv'))
    if shard_files:
        pack_dir_split(shard_files, V.parent, O, 'Phase21_Raw_PerSource_Shards')
    dev_dir = ROOT / '03_validation/phase21/dev'
    if dev_dir.exists():
        dev_files = [p for p in dev_dir.rglob('*') if p.is_file()]
        if dev_files:
            pack_dir_split(dev_files, ROOT / '03_validation/phase21', O, 'Phase21_DEV_Logs_And_Shards')

    # Write manifest & SHA256SUMS
    entries = []
    sha_lines = []
    for fp in sorted(p for p in O.iterdir() if p.is_file()):
        if fp.name in ('SHA256SUMS_v0.21.0.txt', 'ARTEFACT_MANIFEST_v0.21.0.json'):
            continue
        h = sha256_file(fp)
        entries.append(dict(name=fp.name, bytes=int(fp.stat().st_size), sha256=h))
        sha_lines.append(f'{h}  {fp.name}\n')
    manifest = dict(release='v0.21.0', phase=21, file_count=len(entries), total_bytes=sum(e['bytes'] for e in entries), files=entries)
    (O / 'ARTEFACT_MANIFEST_v0.21.0.json').write_text(json.dumps(manifest, indent=2) + '\n')
    sha_lines.append(f"{sha256_file(O / 'ARTEFACT_MANIFEST_v0.21.0.json')}  ARTEFACT_MANIFEST_v0.21.0.json\n")
    (O / 'SHA256SUMS_v0.21.0.txt').write_text(''.join(sorted(sha_lines, key=lambda s: s.split()[1])))

    # Copy byte-identically into archives/v0.21.0/ and verify 100%
    for fp in sorted(O.iterdir()):
        dst = R / fp.name
        shutil.copy2(fp, dst)
        assert dst.stat().st_size == fp.stat().st_size, f'Size mismatch: {fp.name}'
        assert sha256_file(dst) == sha256_file(fp), f'SHA mismatch: {fp.name}'
    print(f'PACKED & VERIFIED {len(list(R.iterdir()))} files ({manifest["total_bytes"]/1e6:.2f} MB) -> {R}')


if __name__ == '__main__':
    main()
