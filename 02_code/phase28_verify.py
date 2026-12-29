"""Offline byte-identical verification of Phase 28 Stages A, B, and C from raw receipts + SHA256 locks."""
import pathlib, tempfile, sys
import phase28_stage_a as A
import phase28_stage_b as B
import phase28_stage_c as C

def main():
    res = pathlib.Path('03_validation/phase28/results')
    for lock in ('ENROLLMENT_LOCK.sha256', 'IR_LOCK.sha256', 'JOINT_COVERAGE_LOCK.sha256'):
        B.verify_sha_lock(res, lock)
        print(f'[OK] {lock}')

    with tempfile.TemporaryDirectory() as td:
        out = pathlib.Path(td)
        # Symlink raw receipt directories for strict offline replay
        for sub in ('raw', 'raw_ir', 'raw_gaia'):
            (out / sub).symlink_to((res / sub).resolve())
        A.run(out, offline=True)
        B.run(out, offline=True, workers=2)
        C.run(out, offline=True, workers=2)

        checked = [
            'cohort_lock.csv', 'selection_ledger.csv', 'reserve_metadata.csv',
            'tile_obs_metadata.csv', 'pawprint_geometry.csv',
            'historical_exclusions_gaia.csv', 'historical_exclusions_virac.csv',
            'stage_a_summary.json',
            'ir_sources.csv', 'ir_windows.csv', 'ir_times.csv', 'ir_qualified_lock.csv',
            'stage_b_summary.json',
            'gaia_sources.csv', 'gaia_transits.csv', 'joint_windows.csv',
            'joint_qualified_windows.csv', 'stage_c_summary.json',
        ]
        for fn in checked:
            b1 = (res / fn).read_bytes()
            b2 = (out / fn).read_bytes()
            assert b1 == b2, f'Offline replay mismatch on {fn}'
            print(f'[BYTE-IDENTICAL] {fn} ({len(b1)} bytes)')
    print('ALL 18 PHASE 28 STAGE A/B/C OUTPUTS REPRODUCED BYTE-IDENTICALLY OFFLINE.')

if __name__ == '__main__':
    main()
