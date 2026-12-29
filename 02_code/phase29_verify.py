"""Offline verification of Phase 29 Stage 0, Stage A, and Stage B from raw receipts + SHA256 locks."""
import pathlib, sys, tempfile
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase28_stage_b as B28
import phase29_stage_a as A29
import phase29_stage_b as B29


def main():
    res = pathlib.Path('03_validation/phase29/results')
    for lock in ('STAGE_A_LOCK.sha256', 'STAGE_B_LOCK.sha256'):
        B28.verify_sha_lock(res, lock)
        print(f'[OK] {lock}')

    with tempfile.TemporaryDirectory() as td:
        out = pathlib.Path(td)
        for sub in ('raw_gaia_crowd', 'raw_asassn'):
            (out / sub).symlink_to((res / sub).resolve())
        A29.run(out, offline=True)
        B29.run(out, offline=True, workers=2)
        checked = [
            'cohort_windows_lock.csv', 'crowding_gaia_24as.csv', 'stage_a_summary.json',
            'asassn_sources.csv', 'asassn_times.csv', 'asassn_windows.csv',
            'joint_windows.csv', 'joint_qualified_windows.csv', 'stage_b_summary.json',
        ]
        for fn in checked:
            b1 = (res / fn).read_bytes()
            b2 = (out / fn).read_bytes()
            assert b1 == b2, f'Offline replay mismatch on {fn}'
            print(f'[BYTE-IDENTICAL] {fn} ({len(b1)} bytes)')
    print('ALL 9 PHASE 29 STAGE A/B OUTPUTS REPRODUCED BYTE-IDENTICALLY OFFLINE.')


if __name__ == '__main__':
    main()
