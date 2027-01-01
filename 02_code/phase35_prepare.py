"""Phase 35 Part A: Extract immutable Phase 33 archives, run unchanged fixture parity check,
inject paired Ellis/point signals into separate raw working copies (no extra noise for B/C),
generate Trial A synthetic reference, and write separated blind_inputs/ and truth/ locks.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
import math
import os
import pathlib
import platform
import shutil
import sys
import zipfile

os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
os.environ.setdefault('OMP_NUM_THREADS', '1')

import numpy as np
import pandas as pd
import scipy

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import dev_fit as F
import phase19_ephem as E19
import phase32_common as C32
import phase32_real_search as R32
import phase34_prepare as P34
from prepare import DAY_NS

NS = 'ellis-p35-transfer-sim-v1'
COHORT_RANK_NS = 'ellis-p35-transfer-v1'
COHORT_KEY_SHA256 = '6b058afecff5d201562bf31cc430e69194ce9f621f87ab33c15e4c9635b08323'
P35_DIR = pathlib.Path('03_validation/phase35')
P34_BATCH_SOURCES = pathlib.Path('03_validation/phase34/BATCH_SOURCES.json')
P22_CFG = P34.P22_CFG
ZTF_SAFE = P34.ZTF_SAFE

TRIAL_KINDS = ('A_synth_ellis', 'B_real_ellis', 'C_real_point')
FORBIDDEN_BLIND_KEYS = P34.FORBIDDEN_BLIND_KEYS | frozenset({'payload_tag', 'injection_model'})


def rng_for(tag: str) -> np.random.Generator:
    seed = int.from_bytes(hashlib.sha256(f'{NS}:{tag}'.encode('ascii')).digest()[:8], 'big')
    return np.random.default_rng(seed)


def make_opaque_trial_id(sid: str, trial_kind: str) -> str:
    dig = hashlib.sha256(f'{NS}:opaque:{sid}:{trial_kind}'.encode('ascii')).hexdigest()[:16]
    return f'T_{dig}'


def _parse_gaia_tokens(s: str) -> tuple[list[str], list[float]]:
    raw = s.strip()
    if raw.startswith('(') and raw.endswith(')'):
        inner = raw[1:-1]
    elif raw.startswith('[') and raw.endswith(']'):
        inner = raw[1:-1]
    else:
        inner = raw
    toks = [x.strip() for x in inner.split(',')]
    if len(toks) != 10:
        raise ValueError(f'Expected 10 Gaia CCD tokens, got {len(toks)}: {s}')
    vals = []
    for tok in toks:
        if tok.lower() in ('', 'null', 'none', 'nan'):
            vals.append(math.nan)
        else:
            vals.append(float(tok))
    return toks, vals


def inject_gaia_al_csv(
    raw_bytes: bytes,
    ra: float,
    dec: float,
    par: np.ndarray | None,
    sign: float = 1.0,
    thetaE: float = 4.0,
    model_key: str = 'ellis',
    constant_offset_mas: float = 0.0,
) -> tuple[bytes, dict]:
    """Inject projected AL lensing shift (mas) onto each AF CCD slot i=1..9 in raw CSV copy.

    Preserves all flags, errors, v0, null entries, and transit metadata verbatim.
    Zero extra noise is added.
    """
    text = raw_bytes.decode('utf-8-sig')
    lines = [ln for ln in text.splitlines() if ln and not ln.startswith('#')]
    reader = csv.DictReader(lines)
    fieldnames = list(reader.fieldnames or [])
    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=fieldnames, lineterminator='\n')
    writer.writeheader()

    n_rows = 0
    n_ccds_shifted = 0
    max_abs_shift = 0.0
    zero_mode = (constant_offset_mas == 0.0) and (par is None or thetaE == 0.0)
    for row in reader:
        n_rows += 1
        w_toks, w_vals = _parse_gaia_tokens(row['centroid_pos_al'])
        if not zero_mode:
            _, t_vals = _parse_gaia_tokens(row['obs_time_tcb'])
            _, phi_deg = _parse_gaia_tokens(row['scan_pos_angle'])
            try:
                corr = float(row['obs_time_bary_corr'])
            except (ValueError, TypeError):
                corr = math.nan
            for i in range(1, 10):
                if not math.isfinite(w_vals[i]):
                    continue
                if constant_offset_mas != 0.0:
                    shift = float(constant_offset_mas)
                else:
                    if not (math.isfinite(t_vals[i]) and math.isfinite(phi_deg[i]) and math.isfinite(corr)):
                        continue
                    t_bary = t_vals[i] / DAY_NS + corr / DAY_NS
                    pe, pn = E19.earth_parallax_en(np.asarray([t_bary]), ra, dec, observer_au_scale=1.01)
                    ue, un, u = F.track(np.asarray([t_bary]), pe, pn, par, sign)
                    _, sc = F.MODELS[model_key](u)
                    ang = math.radians(phi_deg[i])
                    shift = float(thetaE * sc[0] * (ue[0] * math.sin(ang) + un[0] * math.cos(ang)))
                if math.isfinite(shift):
                    w_toks[i] = repr(float(w_vals[i] + shift))
                    n_ccds_shifted += 1
                    max_abs_shift = max(max_abs_shift, abs(shift))
            row['centroid_pos_al'] = '(' + ','.join(w_toks) + ')'
        writer.writerow(row)
    return buf.getvalue().encode('utf-8'), {
        'n_rows': n_rows,
        'n_ccds_shifted': n_ccds_shifted,
        'max_abs_shift_mas': max_abs_shift,
    }


def inject_gaia_g_csv(
    raw_bytes: bytes,
    ra: float,
    dec: float,
    par: np.ndarray | None,
    sign: float = 1.0,
    model_key: str = 'ellis',
    constant_frac_excess: float = 0.0,
) -> tuple[bytes, dict]:
    """Inject linear Gaia G flux excess F0_G * (mu - 1) using fixed robust median baseline."""
    text = raw_bytes.decode('utf-8-sig')
    lines = [ln for ln in text.splitlines() if ln and not ln.startswith('#')]
    rows = list(csv.DictReader(lines))
    fieldnames = list(rows[0].keys()) if rows else []

    base_fluxes = []
    for row in rows:
        try:
            gt = float(row['g_obs_time'])
            gf = float(row['g_flux'])
            ge = float(row['g_flux_error'])
            gn = float(row['g_n_obs'])
        except (ValueError, TypeError):
            continue
        if math.isfinite(gt) and math.isfinite(gf) and math.isfinite(ge) and gf > 0.0 and ge > 0.0 and gn > 0.0:
            base_fluxes.append(gf)
    if not base_fluxes:
        raise ValueError('No finite positive Gaia G baseline rows')
    f0_g = float(np.median(base_fluxes))

    buf = io.StringIO()
    writer = csv.DictWriter(buf, fieldnames=fieldnames, lineterminator='\n')
    writer.writeheader()
    n_shifted = 0
    n_nonpos = 0
    zero_mode = (constant_frac_excess == 0.0) and (par is None)
    for row in rows:
        if not zero_mode:
            try:
                gt = float(row['g_obs_time'])
                gf = float(row['g_flux'])
            except (ValueError, TypeError):
                writer.writerow(row)
                continue
            if math.isfinite(gt) and math.isfinite(gf) and gf > 0.0:
                if constant_frac_excess != 0.0:
                    exc = f0_g * float(constant_frac_excess)
                else:
                    pe, pn = E19.earth_parallax_en(np.asarray([gt]), ra, dec, observer_au_scale=1.01)
                    _, _, u = F.track(np.asarray([gt]), pe, pn, par, sign)
                    mu, _ = F.MODELS[model_key](u)
                    exc = f0_g * float(mu[0] - 1.0)
                f_new = gf + exc
                if f_new <= 0.0:
                    n_nonpos += 1
                row['g_flux'] = repr(float(f_new))
                n_shifted += 1
        writer.writerow(row)
    return buf.getvalue().encode('utf-8'), {
        'n_rows': len(rows),
        'f0_g': f0_g,
        'n_shifted': n_shifted,
        'n_nonpos_after_inject': n_nonpos,
    }


def inject_ztf_csv(
    raw_bytes: bytes,
    ra: float,
    dec: float,
    target_oid_bands: list[tuple[str, str]],
    par: np.ndarray | None,
    sign: float = 1.0,
    fs_ground: float = 1.0,
    model_key: str = 'ellis',
    constant_frac_excess: float = 0.0,
) -> tuple[bytes, dict]:
    """Inject linear ZTF flux excess fs_ground * (mu - 1) per locked (oid, band) using median baseline."""
    text = raw_bytes.decode('utf-8-sig')
    comments = [ln for ln in text.splitlines() if ln.startswith('#')]
    body = [ln for ln in text.splitlines() if ln and not ln.startswith('#')]
    rows = list(csv.DictReader(body))
    fieldnames = list(rows[0].keys()) if rows else []

    targets = {(str(o).strip(), str(b).strip()) for o, b in target_oid_bands}
    mags_by_key: dict[tuple[str, str], list[float]] = {k: [] for k in targets}
    for row in rows:
        key = (row['oid'].strip(), row['filtercode'].strip())
        if key not in targets:
            continue
        try:
            cf = int(float(row['catflags']))
            mjd = float(row['mjd'])
            mag = float(row['mag'])
            me = float(row['magerr'])
        except (ValueError, TypeError):
            continue
        if cf == 0 and math.isfinite(mjd) and math.isfinite(mag) and math.isfinite(me) and 0.0 < me < 1.0:
            mags_by_key[key].append(mag)

    mag_base = {}
    for k, ms in mags_by_key.items():
        if len(ms) < 20:
            raise ValueError(f'Too few clean ZTF rows for baseline {k}: {len(ms)}')
        mag_base[k] = float(np.median(ms))

    buf = io.StringIO()
    for c in comments:
        buf.write(c + '\n')
    writer = csv.DictWriter(buf, fieldnames=fieldnames, lineterminator='\n')
    writer.writeheader()
    n_shifted = 0
    n_nonpos_kept = 0
    zero_mode = (constant_frac_excess == 0.0) and (par is None)
    for row in rows:
        key = (row['oid'].strip(), row['filtercode'].strip())
        if (not zero_mode) and (key in targets):
            try:
                mjd = float(row['mjd'])
                mag = float(row['mag'])
            except (ValueError, TypeError):
                writer.writerow(row)
                continue
            if math.isfinite(mjd) and math.isfinite(mag):
                mb = mag_base[key]
                f_orig = 10.0 ** (-0.4 * (mag - mb))
                if constant_frac_excess != 0.0:
                    exc = float(constant_frac_excess)
                else:
                    t_z = mjd - 55197.0
                    pe, pn = E19.earth_parallax_en(np.asarray([t_z]), ra, dec, observer_au_scale=1.0)
                    _, _, u = F.track(np.asarray([t_z]), pe, pn, par, sign)
                    mu, _ = F.MODELS[model_key](u)
                    exc = float(fs_ground * (mu[0] - 1.0))
                f_new = f_orig + exc
                if f_new > 0.0:
                    row['mag'] = repr(float(mb - 2.5 * math.log10(f_new)))
                    n_shifted += 1
                else:
                    n_nonpos_kept += 1
        writer.writerow(row)
    return buf.getvalue().encode('utf-8'), {
        'n_rows': len(rows),
        'mag_base': {f'{o}_{b}': v for (o, b), v in sorted(mag_base.items())},
        'n_shifted': n_shifted,
        'n_nonpos_kept': n_nonpos_kept,
    }


def _write_receipt_pair(path: pathlib.Path, data: bytes, extra: dict | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_bytes(data)
    meta = {
        'http': 200,
        'bytes': len(data),
        'sha256': P34.sha256_bytes(data),
    }
    if extra:
        meta.update(extra)
    path.with_suffix('.json').write_text(json.dumps(meta, indent=2) + '\n')


def verify_cohort_and_locks(p35_dir: pathlib.Path = P35_DIR) -> tuple[pd.DataFrame, pd.DataFrame, list[dict]]:
    key_bytes = (p35_dir / 'cohort_40_key.csv').read_bytes()
    actual_sha = P34.sha256_bytes(key_bytes)
    if actual_sha != COHORT_KEY_SHA256:
        raise RuntimeError(f'cohort_40_key.csv SHA mismatch: {actual_sha} != {COHORT_KEY_SHA256}')
    cohort = pd.read_csv(p35_dir / 'cohort_40.csv', dtype={'gaia_source_id': str})
    jobs = pd.read_csv(
        p35_dir / 'job_lock.csv',
        dtype={'gaia_source_id': str, 'ztf_oid': str, 't0_tcb': str, 'tE_days': str},
    )
    batches = json.loads(P34_BATCH_SOURCES.read_text())
    rebuilt = ''.join(f'{r.field},{r.gaia_source_id}\n' for r in cohort.itertuples(index=False)).encode('ascii')
    if P34.sha256_bytes(rebuilt) != COHORT_KEY_SHA256:
        raise RuntimeError('cohort_40.csv order/keys do not match locked SHA-256')
    assert len(cohort) == 40 and cohort['gaia_source_id'].is_unique
    full = jobs[jobs['mode'].eq('FULL_BAND_CURVE')]
    win = jobs[jobs['mode'].eq('WINDOW_3TE')]
    assert len(full) == 90 and full['band'].value_counts().to_dict() == {'zr': 40, 'zg': 39, 'zi': 11}
    assert len(win) == 750
    assert len(jobs) == 840
    return cohort, jobs, batches


def _extract_batch_originals(
    bs: dict,
    selected_rows: pd.DataFrame,
    dest_dir: pathlib.Path,
    artifact_root: pathlib.Path | None,
) -> dict[str, dict]:
    batch_name = bs['batch']
    if bs['full_archive_committed']:
        tmp_zip = dest_dir / '_tmp_arc.zip'
        with tmp_zip.open('wb') as out_f:
            for part in bs['full_archive_parts']:
                with open(part, 'rb') as in_f:
                    shutil.copyfileobj(in_f, out_f, 1 << 20)
        got_sha = P34.sha256_file(tmp_zip)
        if got_sha != bs['full_archive_sha256']:
            raise RuntimeError(f'Archive SHA mismatch for {batch_name}')
        with zipfile.ZipFile(tmp_zip) as zf:
            names = set(zf.namelist())
            res = _copy_verified_originals(
                bs, selected_rows, dest_dir, names,
                zf.read('STAGE_A_LOCK.sha256'), zf.read('STAGE_B_LOCK.sha256'),
                zf.read('RAW_RECEIPTS.sha256'), zf.read,
            )
        tmp_zip.unlink()
        return res

    if artifact_root is None:
        raise FileNotFoundError(f'Batch {batch_name} requires --artifact-root')
    bdir = artifact_root / f"wave{bs['wave']}_{bs['batch_name']}"
    names = {str(p.relative_to(bdir)) for p in bdir.rglob('*') if p.is_file()}
    return _copy_verified_originals(
        bs, selected_rows, dest_dir, names,
        (bdir / 'STAGE_A_LOCK.sha256').read_bytes(), (bdir / 'STAGE_B_LOCK.sha256').read_bytes(),
        (bdir / 'RAW_RECEIPTS.sha256').read_bytes(), lambda n: (bdir / n).read_bytes(),
    )


def _copy_verified_originals(
    bs: dict,
    selected_rows: pd.DataFrame,
    dest_dir: pathlib.Path,
    names: set[str],
    sa_bytes: bytes,
    sb_bytes: bytes,
    raw_bytes: bytes,
    reader,
) -> dict[str, dict]:
    batch_name = bs['batch']
    assert P34.sha256_bytes(sa_bytes) == bs['stage_a_lock_sha256'], f'STAGE_A_LOCK mismatch in {batch_name}'
    assert P34.sha256_bytes(sb_bytes) == bs['stage_b_lock_sha256'], f'STAGE_B_LOCK mismatch in {batch_name}'
    sb_map = {}
    for ln in sb_bytes.decode().splitlines():
        if ln.strip():
            d, n = ln.split(None, 1)
            sb_map[n.strip().lstrip('./')] = d.strip()
    assert P34.sha256_bytes(raw_bytes) == sb_map['RAW_RECEIPTS.sha256'], f'RAW_RECEIPTS mismatch in {batch_name}'
    raw_map = {}
    for ln in raw_bytes.decode().splitlines():
        if ln.strip():
            d, n = ln.split(None, 1)
            raw_map[n.strip().lstrip('./')] = d.strip()

    zt_bytes = reader('ztf_times.csv')
    assert P34.sha256_bytes(zt_bytes) == sb_map['ztf_times.csv'], f'ztf_times.csv SHA mismatch in {batch_name}'
    zt_header = [h.strip() for h in zt_bytes.splitlines()[0].decode('utf-8-sig').split(',')]
    assert 'mag' not in zt_header and 'flux' not in zt_header
    sel_sids = set(selected_rows['gaia_source_id'].astype(str))
    zt_dir = dest_dir / 'ztf_times'
    zt_dir.mkdir(parents=True, exist_ok=True)
    zt_out = zt_dir / f"wave{bs['wave']}_{bs['batch_name']}.csv"
    idx = {c: zt_header.index(c) for c in ZTF_SAFE}
    with zt_out.open('w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(ZTF_SAFE)
        for line in zt_bytes.decode('utf-8-sig').splitlines()[1:]:
            if not line:
                continue
            vals = next(csv.reader([line]))
            if vals[idx['gaia_source_id']].strip() in sel_sids:
                w.writerow([vals[idx[c]].strip() for c in ZTF_SAFE])

    out_meta: dict[str, dict] = {}
    rg_dir = dest_dir / 'raw_gaia'
    rz_dir = dest_dir / 'raw_ztf'
    rg_dir.mkdir(parents=True, exist_ok=True)
    rz_dir.mkdir(parents=True, exist_ok=True)
    for r in selected_rows.itertuples(index=False):
        field = str(r.field)
        sid = str(r.gaia_source_id)
        for sub_dir, folder, tag in (
            (rg_dir, 'raw_gaia', 'gaia_al'),
            (rg_dir, 'raw_gaia', 'gaia_g'),
            (rz_dir, 'raw_ztf', 'ztf'),
        ):
            stem = f'{field}_{sid}_{tag}'
            for resp_rel in [f'{folder}/{stem}.response'] + [f'{folder}/{stem}_r{i}.response' for i in range(1, 6)]:
                if resp_rel not in names:
                    continue
                meta_rel = resp_rel[:-len('.response')] + '.json'
                rb = reader(resp_rel)
                mb = reader(meta_rel)
                assert P34.sha256_bytes(rb) == raw_map[resp_rel], f'SHA mismatch for {resp_rel}'
                assert P34.sha256_bytes(mb) == raw_map[meta_rel], f'SHA mismatch for {meta_rel}'
                info = json.loads(mb.decode())
                assert info.get('sha256') == P34.sha256_bytes(rb) and info.get('bytes') == len(rb)
                if info.get('derived_from_bulk') and folder == 'raw_gaia':
                    parent_rel = f"raw_gaia_bulk/{info['derived_from_bulk']}.response"
                    if parent_rel in names:
                        assert P34.sha256_bytes(reader(parent_rel)) == info['parent_sha256']
                if info.get('derived_from_bulk') and folder == 'raw_ztf':
                    for pstem, psha in info.get('parents', []):
                        parent_rel = f'raw_ztf_bulk/{pstem}.response'
                        if parent_rel in names:
                            assert P34.sha256_bytes(reader(parent_rel)) == psha
                (sub_dir / pathlib.Path(resp_rel).name).write_bytes(rb)
                (sub_dir / pathlib.Path(meta_rel).name).write_bytes(mb)
        out_meta[sid] = {
            'aa_path': C32.resolve_receipt_path(rg_dir, f'{field}_{sid}_gaia_al'),
            'pp_path': C32.resolve_receipt_path(rg_dir, f'{field}_{sid}_gaia_g'),
            'ztf_path': C32.resolve_receipt_path(rz_dir, f'{field}_{sid}_ztf'),
            'ztf_csv': zt_out,
            'batch': batch_name,
        }
    return out_meta


def run_unchanged_parity_fixture(
    raw_orig_dir: pathlib.Path,
    star_row,
    full_jobs: pd.DataFrame,
    out_dir: pathlib.Path,
) -> dict:
    """Compare unmodified Phase 33 archived star reprocessing directly against published scores.csv."""
    sid = str(star_row.gaia_source_id)
    field = str(star_row.field)
    batch_path = pathlib.Path(str(star_row.batch))
    pub_df = pd.read_csv(batch_path / 'real_search' / 'scores.csv', dtype={'gaia_source_id': str, 'ztf_oid': str})
    pub_sub = pub_df[pub_df['gaia_source_id'].eq(sid) & pub_df['mode'].eq('FULL_BAND_CURVE')]
    pub_by_band = {str(r.band): r for r in pub_sub.itertuples(index=False)}

    checks = []
    all_ok = True
    tmp_out = out_dir / '_parity_tmp'
    (tmp_out / 'fits').mkdir(parents=True, exist_ok=True)
    for jr in full_jobs.itertuples(index=False):
        band = str(jr.band)
        pub = pub_by_band[band]
        nss = str(star_row.nss_multiplicity_flag).lower() in ('true', '1')
        args = (
            str(raw_orig_dir), str(tmp_out), 'FULL_BAND_CURVE', field, sid, str(jr.ztf_oid), band,
            float(star_row.f_frac_16as), float(star_row.gaia_ra), float(star_row.gaia_dec),
            float(star_row.gaia_g_mag), float(star_row.gaia_ruwe), float(star_row.gaia_aen_mas),
            nss, None, None,
        )
        got = R32.score_curve_task_p32(args)
        d_dchi = abs(float(got['dchi2_joint_point']) - float(pub.dchi2_joint_point))
        d_null_al = abs(float(got['null_chi2_AL']) - float(pub.null_chi2_AL))
        ok = (
            got['status'] == pub.status
            and bool(got['candidate']) == (str(pub.candidate).lower() in ('true', '1'))
            and int(got['n_ground_used']) == int(pub.n_ground_used)
            and int(got['n_G']) == int(pub.n_G)
            and int(got['n_AL']) == int(pub.n_AL)
            and str(got['reject_stage']) == str(pub.reject_stage)
            and d_dchi <= 1e-4
            and d_null_al <= 1e-4
        )
        if not ok:
            all_ok = False
        checks.append({
            'field': field, 'gaia_source_id': sid, 'band': band, 'ok': ok,
            'status_match': got['status'] == pub.status,
            'n_ground_used_got': int(got['n_ground_used']), 'n_ground_used_pub': int(pub.n_ground_used),
            'n_G_got': int(got['n_G']), 'n_G_pub': int(pub.n_G),
            'n_AL_got': int(got['n_AL']), 'n_AL_pub': int(pub.n_AL),
            'abs_diff_null_chi2_AL': d_null_al,
            'abs_diff_dchi2_joint_point': d_dchi,
            'reject_got': str(got['reject_stage']), 'reject_pub': str(pub.reject_stage),
        })
    shutil.rmtree(tmp_out, ignore_errors=True)
    report = {'fixture_source_id': sid, 'fixture_field': field, 'fixture_batch': str(batch_path), 'parity_ok': all_ok, 'checks': checks}
    return report


def prepare(
    out_root: str | pathlib.Path,
    p35_dir: str | pathlib.Path = P35_DIR,
    artifact_root: str | pathlib.Path | None = None,
) -> dict:
    out_root = pathlib.Path(out_root)
    p35_dir = pathlib.Path(p35_dir)
    art_root = pathlib.Path(artifact_root) if artifact_root else None
    cohort, base_jobs, batches = verify_cohort_and_locks(p35_dir)

    blind_dir = out_root / 'blind_inputs'
    truth_dir = out_root / 'truth'
    raw_orig_dir = out_root / '_raw_orig'
    for d in (blind_dir / 'stars', blind_dir / 'arrays', blind_dir / 'raw_trials', truth_dir, raw_orig_dir):
        d.mkdir(parents=True, exist_ok=True)

    batch_map = {b['batch']: b for b in batches}
    source_files: dict[str, dict] = {}
    for batch_name, grp in cohort.groupby('batch', sort=True):
        print(f'[PREP-35A] Extracting immutable originals from {batch_name} ({len(grp)} stars)...', flush=True)
        got = _extract_batch_originals(batch_map[batch_name], grp, raw_orig_dir, art_root)
        source_files.update(got)
    assert set(source_files) == set(cohort['gaia_source_id'])

    # Unchanged fixture parity check BEFORE any injection!
    jobs_by_sid = {sid: grp.copy() for sid, grp in base_jobs.groupby('gaia_source_id')}
    fix_star = cohort.sort_values(['field', 'field_rank']).iloc[0]
    parity = run_unchanged_parity_fixture(
        raw_orig_dir, fix_star,
        jobs_by_sid[str(fix_star.gaia_source_id)][jobs_by_sid[str(fix_star.gaia_source_id)]['mode'].eq('FULL_BAND_CURVE')],
        out_root,
    )
    print('[PREP-35A] Unchanged fixture parity check:', json.dumps(parity, indent=2), flush=True)
    if not parity['parity_ok']:
        raise RuntimeError(f'Unchanged fixture parity FAILED: {parity}')

    # Load signal-blind ZTF times for Trial A only
    zt_cache: dict[pathlib.Path, pd.DataFrame] = {}
    for p in {v['ztf_csv'] for v in source_files.values()}:
        zt_cache[p] = pd.read_csv(p, usecols=list(ZTF_SAFE), dtype={'gaia_source_id': str, 'oid': str})

    blind_job_rows = []
    truth_rows = []
    injection_stats = []
    seen_opaque = set()
    payload_files: list[str] = []

    for r in cohort.itertuples(index=False):
        sid = str(r.gaia_source_id)
        field = str(r.field)
        ra = float(r.gaia_ra)
        dec = float(r.gaia_dec)
        gmag = float(r.gaia_g_mag)
        f16 = float(r.f_frac_16as)
        ruwe = float(r.gaia_ruwe) if pd.notna(r.gaia_ruwe) and str(r.gaia_ruwe) != '' else float('nan')
        aen = float(r.gaia_aen_mas) if pd.notna(r.gaia_aen_mas) and str(r.gaia_aen_mas) != '' else float('nan')
        nss = str(r.nss_multiplicity_flag).lower() in ('true', '1')

        sf = source_files[sid]
        sjobs = jobs_by_sid[sid]
        full_jobs = sjobs[sjobs['mode'].eq('FULL_BAND_CURVE')]
        win_jobs = sjobs[sjobs['mode'].eq('WINDOW_3TE')]
        target_oid_bands = [(str(jr.ztf_oid), str(jr.band)) for jr in full_jobs.itertuples(index=False)]

        # Independent reproducible event geometry & Trial A synthetic noise
        u_geo = rng_for(f'geo:{sid}')
        u_noise = rng_for(f'noise:{sid}')
        t0 = float(u_geo.uniform(3050.0, 3500.0))
        tE = 120.0
        u0 = float(u_geo.uniform(0.10, 0.35))
        phi = float(u_geo.uniform(0.0, 2.0 * math.pi))
        piE = float(u_geo.uniform(0.05, 0.35))
        sgn = float(u_geo.choice([1.0, -1.0]))
        par = np.array([t0, math.log(tE), math.log(u0), phi, piE], dtype=float)

        # Trial A synthetic base (exact Phase 34 path)
        ga, gp, e_agis, _ = P34.load_gaia_timing_v5(sf['aa_path'], sf['pp_path'], ra, dec, gmag)
        zt_df = zt_cache[sf['ztf_csv']]
        ztf_raw = {}
        ztf_raw_lens = {}
        ztf_bin_lens = {}
        for jr in full_jobs.itertuples(index=False):
            band = str(jr.band)
            oid = str(jr.ztf_oid)
            sub = zt_df[zt_df['gaia_source_id'].eq(sid) & zt_df['band'].eq(band) & zt_df['oid'].eq(oid)]
            mjd_r, fe_r = P34.build_ztf_clean_timing(sub)
            pe_r, pn_r = E19.earth_parallax_en(mjd_r - 55197.0, ra, dec, observer_au_scale=1.0)
            ztf_raw[band] = (mjd_r, fe_r, pe_r, pn_r)
            ztf_raw_lens[band] = len(mjd_r)
            mjd_b, _, _ = P34.bin_ztf_raw(mjd_r, np.ones_like(mjd_r), fe_r)
            ztf_bin_lens[band] = len(mjd_b)
        ga_tid_arr = np.asarray([str(x) for x in ga['transit_id']], dtype=str)
        star_payload = dict(
            ta=ga['t'].to_numpy(float),
            ga_t_native=ga['t_native'].to_numpy(float),
            ga_sigma=ga['sigma'].to_numpy(float),
            ga_sin=ga['sin'].to_numpy(float),
            ga_cos=ga['cos'].to_numpy(float),
            ga_pf_al=ga['parallax_factor_al'].to_numpy(float),
            ga_pf_ac=ga['parallax_factor_ac'].to_numpy(float),
            ga_pe=ga['p_e'].to_numpy(float),
            ga_pn=ga['p_n'].to_numpy(float),
            ga_tid=ga_tid_arr,
            e_agis=np.asarray([e_agis], dtype=float),
            gp_t=gp['g_obs_time'].to_numpy(float),
            gp_fe=gp['g_flux_error'].to_numpy(float),
            gp_pe=gp['p_e'].to_numpy(float),
            gp_pn=gp['p_n'].to_numpy(float),
        )
        assert all(v.dtype.kind != 'O' for v in star_payload.values())
        star_rel = f'stars/{sid}.npz'
        np.savez_compressed(blind_dir / star_rel, **star_payload)
        payload_files.append(star_rel)

        noise_a = {
            'z_al': u_noise.standard_normal(len(ga)),
            'z_g': u_noise.standard_normal(len(gp)),
            'z_ztf_raw': {b: u_noise.standard_normal(ztf_raw_lens[b]) for b in sorted(ztf_raw_lens)},
            'z_ztf_floor': {b: u_noise.standard_normal(ztf_bin_lens[b]) for b in sorted(ztf_bin_lens)},
        }

        # Read immutable original bytes once for B & C working copies
        orig_al_bytes = sf['aa_path'].read_bytes()
        orig_g_bytes = sf['pp_path'].read_bytes()
        orig_ztf_bytes = sf['ztf_path'].read_bytes()

        for tk in TRIAL_KINDS:
            oid_opaque = make_opaque_trial_id(sid, tk)
            assert oid_opaque not in seen_opaque
            seen_opaque.add(oid_opaque)
            mkey = 'point' if tk == 'C_real_point' else 'ellis'
            trow = {
                'opaque_trial_id': oid_opaque,
                'field': field,
                'gaia_source_id': sid,
                'trial_kind': tk,
                'true_t0': t0,
                'true_tE': tE,
                'true_u0': u0,
                'true_phi': phi,
                'true_piE': piE,
                'true_thetaE': 4.0,
                'sign': sgn,
                'fs_ground': 1.0,
            }
            truth_rows.append(trow)

            if tk == 'A_synth_ellis':
                payload_kind = 'synth_ref'
                syn_trow = {**trow, 'trial_kind': 'bright_late_120'}
                syn = P34.synthesize_coherent_trial(ga, gp, e_agis, ztf_raw, noise_a, syn_trow)
                arr_payload = {'wa': syn['wa'], 'gp_f': syn['gp_f']}
                for band, (mjd_b, f_b, fe_b) in sorted(syn['ztf_binned'].items()):
                    arr_payload[f'ztf_{band}_mjd'] = mjd_b
                    arr_payload[f'ztf_{band}_f'] = f_b
                    arr_payload[f'ztf_{band}_fe'] = fe_b
                assert all(np.asarray(v).dtype.kind != 'O' for v in arr_payload.values())
                arr_rel = f'arrays/{oid_opaque}.npz'
                np.savez_compressed(blind_dir / arr_rel, **arr_payload)
                payload_files.append(arr_rel)
            else:
                payload_kind = 'raw_csv'
                al_new, st_al = inject_gaia_al_csv(orig_al_bytes, ra, dec, par, sign=sgn, thetaE=4.0, model_key=mkey)
                g_new, st_g = inject_gaia_g_csv(orig_g_bytes, ra, dec, par, sign=sgn, model_key=mkey)
                z_new, st_z = inject_ztf_csv(orig_ztf_bytes, ra, dec, target_oid_bands, par, sign=sgn, fs_ground=1.0, model_key=mkey)
                t_root = blind_dir / 'raw_trials' / oid_opaque
                for sub_p, data in (
                    (f'raw_gaia/{field}_{sid}_gaia_al.response', al_new),
                    (f'raw_gaia/{field}_{sid}_gaia_g.response', g_new),
                    (f'raw_ztf/{field}_{sid}_ztf.response', z_new),
                ):
                    _write_receipt_pair(t_root / sub_p, data)
                    rel = f'raw_trials/{oid_opaque}/{sub_p}'
                    payload_files.append(rel)
                    payload_files.append(rel[:-len('.response')] + '.json')
                injection_stats.append({
                    'field': field, 'gaia_source_id': sid, 'opaque_trial_id': oid_opaque, 'trial_kind': tk,
                    'al_ccds_shifted': st_al['n_ccds_shifted'], 'al_max_abs_shift_mas': round(st_al['max_abs_shift_mas'], 5),
                    'g_f0': st_g['f0_g'], 'g_shifted': st_g['n_shifted'], 'g_nonpos': st_g['n_nonpos_after_inject'],
                    'ztf_shifted': st_z['n_shifted'], 'ztf_nonpos_kept': st_z['n_nonpos_kept'],
                })

            for jr in sjobs.itertuples(index=False):
                blind_job_rows.append({
                    'job_key': f'{oid_opaque}_{jr.base_job_key}',
                    'base_job_key': str(jr.base_job_key),
                    'opaque_trial_id': oid_opaque,
                    'payload_kind': payload_kind,
                    'field': field,
                    'gaia_source_id': sid,
                    'ztf_oid': str(jr.ztf_oid),
                    'band': str(jr.band),
                    'mode': str(jr.mode),
                    't0_tcb': '' if pd.isna(jr.t0_tcb) or str(jr.t0_tcb) == '' else int(float(jr.t0_tcb)),
                    'tE_days': '' if pd.isna(jr.tE_days) or str(jr.tE_days) == '' else int(float(jr.tE_days)),
                    'f_frac_16as': f16,
                    'gaia_ra': ra,
                    'gaia_dec': dec,
                    'gaia_g_mag': gmag,
                    'gaia_ruwe': ruwe,
                    'gaia_aen_mas': aen,
                    'nss_multiplicity_flag': nss,
                })

    # Clean immutable raw staging immediately after generating working copies
    shutil.rmtree(raw_orig_dir, ignore_errors=True)

    blind_df = pd.DataFrame(blind_job_rows).sort_values(
        ['field', 'opaque_trial_id', 'band', 'mode', 't0_tcb', 'tE_days'],
        key=lambda col: col.astype(str),
    ).reset_index(drop=True)
    assert len(blind_df) == 2520
    assert blind_df['job_key'].is_unique
    assert not (set(blind_df.columns) & FORBIDDEN_BLIND_KEYS)
    blind_df.to_csv(blind_dir / 'blind_jobs.csv', index=False)
    (blind_dir / 'parity_fixture.json').write_text(json.dumps(parity, indent=2) + '\n')

    manifest = {
        'namespace': NS,
        'cohort_rank_namespace': COHORT_RANK_NS,
        'cohort_key_sha256': COHORT_KEY_SHA256,
        'detector_config_sha256': P34.sha256_file(P22_CFG),
        'detector_code_sha256': P34.sha256_file(pathlib.Path(__file__).with_name('phase30_detector.py')),
        'detector_v4_code_sha256': P34.sha256_file(pathlib.Path(__file__).with_name('phase22_detector.py')),
        'prepare_code_sha256': P34.sha256_file(__file__),
        'n_stars': len(cohort),
        'n_trials': len(truth_rows),
        'n_jobs': len(blind_df),
        'n_full_jobs': int(blind_df['mode'].eq('FULL_BAND_CURVE').sum()),
        'n_win_jobs': int(blind_df['mode'].eq('WINDOW_3TE').sum()),
        'parity_ok': parity['parity_ok'],
        'environment': {
            'python': platform.python_version(),
            'platform': platform.platform(),
            'numpy': np.__version__,
            'pandas': pd.__version__,
            'scipy': scipy.__version__,
            'openblas_num_threads': os.environ.get('OPENBLAS_NUM_THREADS', ''),
            'omp_num_threads': os.environ.get('OMP_NUM_THREADS', ''),
        },
    }
    (blind_dir / 'blind_manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')

    blind_lock_files = sorted(set(payload_files)) + ['blind_jobs.csv', 'blind_manifest.json', 'parity_fixture.json']
    (blind_dir / 'BLIND_INPUT_LOCK.sha256').write_text(
        ''.join(f'{P34.sha256_file(blind_dir / f)}  {f}\n' for f in blind_lock_files)
    )
    blind_lock_sha = P34.sha256_file(blind_dir / 'BLIND_INPUT_LOCK.sha256')

    truth_df = pd.DataFrame(truth_rows).sort_values(['field', 'gaia_source_id', 'trial_kind']).reset_index(drop=True)
    assert len(truth_df) == 120
    assert set(truth_df['opaque_trial_id']) == set(blind_df['opaque_trial_id'])
    truth_df.to_csv(truth_dir / 'truth_hidden.csv', index=False)
    pd.DataFrame(injection_stats).to_csv(truth_dir / 'injection_stats.csv', index=False)
    truth_manifest = {
        'namespace': NS,
        'blind_input_lock_sha256': blind_lock_sha,
        'n_trials': len(truth_df),
        'trial_counts': truth_df['trial_kind'].value_counts().sort_index().to_dict(),
    }
    (truth_dir / 'truth_manifest.json').write_text(json.dumps(truth_manifest, indent=2) + '\n')
    (truth_dir / 'TRUTH_LOCK.sha256').write_text(
        ''.join(f'{P34.sha256_file(truth_dir / f)}  {f}\n' for f in ('truth_hidden.csv', 'injection_stats.csv', 'truth_manifest.json'))
    )
    print(f'[PREP-35A] DONE: locked 40 stars, 120 opaque trials, 2520 jobs | BLIND_INPUT_LOCK={blind_lock_sha}', flush=True)
    return manifest


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--out', required=True, type=pathlib.Path)
    ap.add_argument('--p35-dir', default=P35_DIR, type=pathlib.Path)
    ap.add_argument('--artifact-root', default=None, type=pathlib.Path)
    args = ap.parse_args()
    prepare(args.out, p35_dir=args.p35_dir, artifact_root=args.artifact_root)
