"""Offline byte-identical verification of Phase 30 Stage A and Stage B from raw receipts + SHA-256 locks."""
import pathlib, sys, tempfile
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase28_stage_b as B28
import phase30_stage_a as A30
import phase30_stage_b as B30


def main():
    res = pathlib.Path('03_validation/phase30/results')
    for lock in ('STAGE_A_LOCK.sha256', 'STAGE_B_LOCK.sha256'):
        B28.verify_sha_lock(res, lock)
        print(f'[OK] {lock}')

    with tempfile.TemporaryDirectory() as td:
        out = pathlib.Path(td)
        for sub in ('raw_gaia_meta', 'raw_gaia', 'raw_asassn'):
            (out / sub).symlink_to((res / sub).resolve())
        A30.run(out, offline=True)
        B30.run(out, offline=True, gaia_workers=2, asassn_pace_s=0.0)
        checked = [
            'historical_exclusions_gaia.csv', 'cohort_lock.csv', 'crowding_gaia_24as.csv',
            'cohort_windows_lock.csv', 'stage_a_summary.json',
            'gaia_transits.csv', 'asassn_sources.csv', 'asassn_times.csv',
            'asassn_windows.csv', 'joint_windows.csv', 'joint_qualified_windows.csv', 'stage_b_summary.json',
        ]
        for fn in checked:
            b1 = (res / fn).read_bytes()
            b2 = (out / fn).read_bytes()
            assert b1 == b2, f'Offline replay mismatch on {fn}'
            print(f'[BYTE-IDENTICAL] {fn} ({len(b1)} bytes)')
    print(f'ALL {len(checked)} PHASE 30 STAGE A/B OUTPUTS REPRODUCED BYTE-IDENTICALLY OFFLINE.')


if __name__ == '__main__':
    main()
