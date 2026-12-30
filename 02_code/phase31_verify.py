"""Offline byte-identical verification of Phase 31 Stage B from cached Phase 30 locks + SHA-256 verification."""
import pathlib, sys, tempfile
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase28_stage_b as B28
import phase31_stage_b as B31


def main():
    p30 = pathlib.Path('03_validation/phase30/results')
    p31 = pathlib.Path('03_validation/phase31/results')
    B28.verify_sha_lock(p30, 'STAGE_A_LOCK.sha256')
    B28.verify_sha_lock(p30, 'STAGE_B_LOCK.sha256')
    B28.verify_sha_lock(p31, 'STAGE_B_LOCK.sha256')
    print('[OK] Phase 30 STAGE_A/B locks and Phase 31 STAGE_B_LOCK verified.')

    with tempfile.TemporaryDirectory() as td:
        out = pathlib.Path(td)
        B31.run(p30, out)
        checked = [
            'windows_99_lock.csv', 'source_coverage.csv', 'joint_windows.csv',
            'joint_qualified_windows.csv', 'joint_qualified_window_bands.csv',
            'qualified_star_bands.csv', 'stage_b_summary.json',
        ]
        for fn in checked:
            b1 = (p31 / fn).read_bytes()
            b2 = (out / fn).read_bytes()
            assert b1 == b2, f'Offline replay mismatch on {fn}'
            print(f'[BYTE-IDENTICAL] {fn} ({len(b1)} bytes)')
    print(f'ALL {len(checked)} PHASE 31 STAGE B OUTPUTS REPRODUCED BYTE-IDENTICALLY OFFLINE.')


if __name__ == '__main__':
    main()
