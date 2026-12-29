"""Deterministic unit tests for Phase 28 geometry, exclusions, sealing, and cadence rules."""
import csv, hashlib, json, pathlib, sys, tempfile, unittest
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / '02_code'))
import phase28_stage_a as A
import phase28_stage_b as B
import phase25_cadence as c

class Phase28Tests(unittest.TestCase):
    def test_fixed_tiles_and_no_mag_in_stage_b(self):
        self.assertEqual(set(A.TILES.keys()), {'b310', 'b295', 'b296'})
        self.assertEqual(A.ENROLL_PER_TILE, 25)
        self.assertNotIn('mag', B.LC_INFO_COLS)
        self.assertNotIn('ra', B.LC_INFO_COLS)
        self.assertNotIn('de', B.LC_INFO_COLS)
        self.assertNotIn('x', B.LC_INFO_COLS)
        self.assertNotIn('y', B.LC_INFO_COLS)

    def test_historical_exclusions_exact(self):
        g_excl, v_excl, counts = A.load_exclusions()
        self.assertEqual(counts['gaia_p25_historical'], 3487)
        self.assertEqual(counts['gaia_p25_enrolled'], 100)
        self.assertEqual(counts['gaia_p26_provisional'], 27)
        self.assertEqual(counts['gaia_union'], 3614)
        self.assertEqual(len(g_excl), 3614)
        self.assertGreaterEqual(len(v_excl), 50)

    def test_deterministic_order_hash(self):
        h1 = A.order_hash('b310', '4062361080225598720')
        h2 = A.order_hash('b310', '4062361080225598720')
        h3 = A.order_hash('b295', '4062361080225598720')
        self.assertEqual(h1, h2)
        self.assertNotEqual(h1, h3)
        self.assertEqual(len(h1), 64)

    def test_verify_sha_lock(self):
        with tempfile.TemporaryDirectory() as td:
            d = pathlib.Path(td)
            (d / 'a.txt').write_text('hello')
            digest = hashlib.sha256(b'hello').hexdigest()
            (d / 'LOCK.sha256').write_text(f'{digest}  a.txt\n')
            B.verify_sha_lock(d, 'LOCK.sha256')
            (d / 'a.txt').write_text('tampered')
            with self.assertRaises(ValueError):
                B.verify_sha_lock(d, 'LOCK.sha256')

    def test_ir_and_gaia_window_rules_unchanged(self):
        # Verify 12/3/3/10 IR rule boundaries for t0=2040, tE=30 (mid=57237, lo=57207, hi=57267)
        mid = 55197 + 2040
        before = [mid - 20 + i for i in range(3)]   # 3 nights < mid-1
        after = [mid + 10 + i for i in range(9)]    # 9 nights > mid+1 (total inside = 12)
        outside = [mid - 50 + i for i in range(10)] # 10 nights < lo
        w = c.independent_window(before + after + outside, 2040, 30)
        self.assertTrue(w['independent_rich'])
        w_fail = c.independent_window(before + after + outside[:9], 2040, 30)
        self.assertFalse(w_fail['independent_rich'])

        # Verify Gaia 6/2/2/10 + scan>=30 + sigma<=1 rule
        rows = []
        for idx, t in enumerate([2020, 2025, 2030, 2050, 2055, 2060]):
            rows.append(dict(al_tcb_day=t, g_tcb_day=t, scan_axial_deg=10.0 if idx < 3 else 50.0, al_sigma_mas=0.5))
        for idx in range(10):
            rows.append(dict(al_tcb_day=1800 + idx * 5, g_tcb_day=1800 + idx * 5, scan_axial_deg=20.0, al_sigma_mas=0.5))
        gw = c.g_window(rows, 2040, 30)
        self.assertTrue(gw['gaia_rich'])
        rows_bad = [dict(r, al_sigma_mas=1.01) for r in rows]
        self.assertFalse(c.g_window(rows_bad, 2040, 30)['gaia_rich'])

if __name__ == '__main__':
    unittest.main(verbosity=2)
