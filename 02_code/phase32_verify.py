"""Offline byte-identical verification of Phase 32 Stage A and Stage B from raw receipts + SHA-256 locks."""

from __future__ import annotations

import pathlib
import sys
import tempfile

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import phase28_stage_b as B28
import phase32_stage_a as A32
import phase32_stage_b as B32


def main() -> None:
    res = pathlib.Path('03_validation/phase32/results')
    for lock in ('STAGE_A_LOCK.sha256', 'STAGE_B_LOCK.sha256'):
        B28.verify_sha_lock(res, lock)
        print(f'[OK] {lock}')

    with tempfile.TemporaryDirectory() as td:
        out = pathlib.Path(td)
        for sub in ('raw_gaia_meta', 'raw_gaia', 'raw_ztf'):
            (out / sub).symlink_to((res / sub).resolve())
        A32.run(out, offline=True)
        B32.run(out, offline=True, gaia_workers=2, ztf_workers=2)
        checked = [
            'historical_exclusions_gaia.csv', 'cohort_lock.csv', 'crowding_gaia_24as.csv',
            'cohort_windows_lock.csv', 'stage_a_summary.json',
            'gaia_transits.csv', 'ztf_sources.csv', 'ztf_times.csv',
            'joint_windows.csv', 'joint_qualified_windows.csv',
            'joint_qualified_window_bands.csv', 'qualified_star_bands.csv', 'stage_b_summary.json',
        ]
        for fn in checked:
            b1 = (res / fn).read_bytes()
            b2 = (out / fn).read_bytes()
            assert b1 == b2, f'Offline replay mismatch on {fn}'
            print(f'[BYTE-IDENTICAL] {fn} ({len(b1)} bytes)')
    print(f'ALL {len(checked)} PHASE 32 STAGE A/B OUTPUTS REPRODUCED BYTE-IDENTICALLY OFFLINE.')


if __name__ == '__main__':
    main()
