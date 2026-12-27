"""Run `phase11_verify.py` identically in resumable parts to stay inside 10-min command caps."""
import argparse
import concurrent.futures as cf
import json
import sys
import zipfile
import zlib
from pathlib import Path
import pandas as pd

ROOT = Path('/home/antigravity/ellis_work/Ellis_Wormhole')
sys.path.insert(0, str(ROOT / '02_code'))
import phase11_simulate as S
import phase11_verify as PV

CACHE = Path('/home/antigravity/ellis_work/verify_cache.json')


def load_cache():
    return json.loads(CACHE.read_text()) if CACHE.exists() else {}


def save_cache(c):
    tmp = CACHE.with_suffix('.tmp')
    tmp.write_text(json.dumps(c))
    tmp.replace(CACHE)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--workers', type=int, default=4)
    ap.add_argument('--cohort', choices=['calibration', 'transfer', 'finalize'], required=True)
    args = ap.parse_args()
    V = S.V

    if args.cohort in ('calibration', 'transfer'):
        dest = V / args.cohort
        manifest = json.loads((dest / 'draws_manifest.json').read_text())
        for n, h in manifest.items():
            assert PV.sha(dest / n) == h
        d = PV.read(dest / 'draws.csv')
        s = PV.read(dest / 'injection_scores.csv')
        assert not s.duplicated(['source_id', 'trial']).any()
        assert set(zip(s.source_id, s.trial)) <= set(zip(d.source_id, d.trial))
        jobs = [
            (sid, args.cohort, d[d.source_id.eq(sid)].to_dict('records'), g.to_dict('records'))
            for sid, g in s.groupby('source_id')
        ]
        cache = load_cache()
        todo = [j for j in jobs if f'{args.cohort}:{j[0]}' not in cache]
        print(f'VERIFY_PART {args.cohort} total={len(jobs)} todo={len(todo)}', flush=True)
        with cf.ProcessPoolExecutor(max_workers=args.workers) as pool:
            for fut in cf.as_completed([pool.submit(PV.work, j) for j in todo]):
                res = fut.result()
                cache[f"{res['cohort']}:{res['source_id']}"] = res
                save_cache(cache)
                print('AUDIT', res['cohort'], res['source_id'], res['n'], res['conditional_evidence'], flush=True)
        print(f'VERIFY_PART_DONE {args.cohort} cached={len(cache)}', flush=True)
        return

    # Finalize: exact remaining checks from phase11_verify.py:main()
    frozen = json.loads((V / 'frozen_code.json').read_text())
    for name, h in frozen.items():
        assert PV.sha(ROOT / '02_code' / name) == h, name
    for cm in ['initial_code_sha256.txt', 'real_code_sha256.txt', 'real_stream_code_sha256.txt']:
        mp = V / cm
        if mp.exists():
            for line in mp.read_text().splitlines():
                h, rel = line.split(maxsplit=1)
                assert PV.sha(ROOT / rel.strip()) == h, rel
    proto = (V / 'protocol_sha256.txt').read_text().split()[0]
    assert PV.sha(V / 'PROTOCOL.md') == proto
    chk = ROOT.parent / 'Ellis_Wormhole_Week10_Predictive_Influence_Checkpoint.zip'
    p10_manifest = json.loads((ROOT / 'PHASE10_ARCHIVE_MANIFEST.json').read_text())
    assert PV.sha(chk) == p10_manifest['sha256']
    inherited = 0
    with zipfile.ZipFile(chk) as z:
        for info in z.infolist():
            if info.is_dir():
                continue
            rel = Path(info.filename).relative_to('Ellis_Wormhole')
            if str(rel) == 'README.md':
                continue
            p = ROOT / rel
            assert p.exists() and p.stat().st_size == info.file_size and zlib.crc32(p.read_bytes()) == info.CRC, str(rel)
            inherited += 1
    print(f'BASELINE {inherited} unchanged files; frozen {len(frozen)} modules', flush=True)

    status = {}
    expected_keys = set()
    for which in ['calibration', 'transfer']:
        dest = V / which
        d = PV.read(dest / 'draws.csv')
        s = PV.read(dest / 'injection_scores.csv')
        assert not s.duplicated(['source_id', 'trial']).any()
        assert set(zip(s.source_id, s.trial)) <= set(zip(d.source_id, d.trial))
        status[which] = dict(
            planned=len(d), scored=len(s), source_clusters=int(s.source_id.nunique()),
            status='complete' if len(s) == len(d) else 'incomplete',
        )
        for sid in s.source_id.unique():
            expected_keys.add(f'{which}:{sid}')

    cache = load_cache()
    missing = expected_keys - set(cache)
    assert not missing, f'Missing cached audit entries: {sorted(missing)[:5]}'
    done = [cache[k] for k in sorted(expected_keys)]

    real = 0
    revid = 0
    if (V / 'real/scores.csv').exists():
        r = PV.read(V / 'real/scores.csv')
        a = PV.read(V / 'real/audit.csv')
        assert r.source_id.is_unique and set(r.source_id) == set(a.loc[a.scored.eq(True), 'source_id'])
        for row in r.to_dict('records'):
            revid += PV.validate_gates(row, V / 'real' / row['source_id'])
            real += 1
        assert (a.loc[a.scored.eq(True), 'ingested'] == True).all()
        assert (a.loc[a.ingested.eq(True), 'has_phot'] == True).all() and (a.loc[a.ingested.eq(True), 'has_ast'] == True).all()

    if (ROOT / '01_data/phase11/sample.csv').exists():
        sample = PV.read(ROOT / '01_data/phase11/sample.csv')
        prior = {'4511290951726598656'}
        for pp in (ROOT / '01_data').glob('*/sample.csv'):
            if pp.parent.name != 'phase11':
                prior.update(PV.read(pp).source_id)
        assert sample.source_id.is_unique and set(sample.loc[sample.previously_seen.eq(False), 'source_id']).isdisjoint(prior)
        expected = {'stable': 16, 'classified': 9, 'unclassified': 24}
        if len(sample):
            assert sample.groupby(['field', 'group']).size().le(
                pd.Series({k: expected[k[1]] for k in sample.groupby(['field', 'group']).size().index})
            ).all()
            assert sample.phot_g_mean_mag.between(15, 19).all()
            stable = sample.group.eq('stable')
            assert (sample.loc[stable, 'ruwe'] < 1.4).all() and (sample.loc[stable, 'astrometric_matched_transits'] >= 45).all()
            assert (sample.loc[~stable, 'ruwe'] < 2).all() and (sample.loc[~stable, 'astrometric_matched_transits'] >= 30).all()
        if (V / 'real/batch_manifest.json').exists():
            received = {}
            for rec in json.loads((V / 'real/batch_manifest.json').read_text()):
                if rec.get('status') == 'ok':
                    assert PV.sha(ROOT / rec['file']) == rec['sha256']
                    for x in rec['received']:
                        received[(x['source_id'], rec['product'])] = x
            for x in received.values():
                assert PV.sha(ROOT / x['file']) == x['sha256']
            acq = PV.read(V / 'real/acquisition_audit.csv')
            assert len(acq) == len(sample) and set(acq.source_id) == set(sample.source_id)
            assert all(
                bool(x.has_phot) == ((x.source_id, 'epoch_photometry') in received)
                and bool(x.has_ast) == ((x.source_id, 'epoch_astrometry') in received)
                for x in acq.itertuples()
            )

    files = [f for r in done for f in r['files']]
    pd.DataFrame(files).sort_values('path').to_csv(V / 'injection_file_manifest.csv', index=False)
    fs = []
    for directory in [ROOT / '01_data/phase11', V / 'evidence', V / 'real']:
        for p in sorted(directory.rglob('*')):
            if p.is_file() and not p.name.endswith('.tmp'):
                fs.append(dict(path=str(p.relative_to(ROOT)), sha256=PV.sha(p), bytes=p.stat().st_size))
    pd.DataFrame(fs, columns=['path', 'sha256', 'bytes']).to_csv(V / 'acquisition_evidence_manifest.csv', index=False)
    verified = dict(
        status='passed',
        protocol_sha256=proto,
        inherited_files_verified=inherited,
        frozen_modules_verified=len(frozen),
        simulation_events_verified=sum(r['n'] for r in done),
        injection_arrays_verified=len(files),
        conditional_sim_evidence=sum(r['conditional_evidence'] for r in done),
        real_sources_checked=real,
        conditional_real_evidence=revid,
        acquisition_evidence_files_hashed=len(fs),
        cohorts=status,
        scope='recreated every completed synthetic input and verified score membership, nested boolean rules, saved conditional residuals and influence arithmetic; not a full independent refit',
    )
    S.dump(V / 'verification.json', verified)
    print(json.dumps(verified, indent=2), flush=True)


if __name__ == '__main__':
    main()
