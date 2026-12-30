"""Stage 33 transport/gate regression tests; only synthetic and sealed metadata inputs."""
import csv
import hashlib
import io
import json
import pathlib
import sys
import tempfile
import unittest
import zipfile

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / '02_code'))
import phase33_stage_a as A
import phase33_transport as T
import phase33_ztf_bulk as Z
import phase33_sim_gate as S
import phase33_real_search as R
import phase33_receipts as V
import phase33_resume_transport as U


class Phase33Tests(unittest.TestCase):
    def test_field_grid_and_historical_seal(self):
        self.assertEqual(len(A.FIELDS),20)
        self.assertEqual(len(A.WINDOWS),99)
        self.assertEqual(len(A.exclusions()),3969)
        self.assertTrue(all(d>10 and 40<=l<=80 and b==14 for _,d,l,b in A.FIELDS.values()))
    def test_gaia_exact_identifier_zip(self):
        ids=['4497033760549956736','4497033760549956737']
        h=b'source_id,transit_id,value\n'
        b=io.BytesIO()
        with zipfile.ZipFile(b,'w') as z:
            for i,s in enumerate(ids):z.writestr(f'{s}.csv',h+f'{s},{100+i},opaque\n'.encode())
        parts=T.split_payload(b.getvalue(),ids,['source_id','transit_id'])
        self.assertEqual(set(parts),set(ids))
        self.assertIn(ids[1].encode(),parts[ids[1]])
        self.assertNotIn(ids[0].encode(),parts[ids[1]])
    def test_gaia_missing_foreign_and_duplicate_rejected(self):
        h=b'source_id,transit_id\n'
        for b in (b'1,11\n',b'1,11\n3,22\n',b'1,11\n1,11\n2,22\n'):
            with self.assertRaises(ValueError):T.split_payload(h+b,['1','2'],['source_id','transit_id'])
    def test_ztf_exact_oid_split(self):
        cols=[*Z.B.SAFE_ZTF_COLS,'mag']
        header=','.join(cols).encode()
        def row(oid):return ','.join(oid if c=='oid' else 'opaque' for c in cols).encode()
        h,parts=Z.split(header+b'\n'+row('123')+b'\n'+row('456'),['123','456'])
        self.assertEqual(h,header);self.assertEqual(parts['456'],[row('456')])
        with self.assertRaises(ValueError):Z.split(header+b'\n'+row('123'),['123','456'])
        with self.assertRaises(ValueError):Z.split(header+b'\n'+row('999'),['123'])
    def test_receipt_integrity_and_append_only(self):
        with tempfile.TemporaryDirectory() as d:
            root=pathlib.Path(d);raw=root/'raw_gaia';raw.mkdir()
            b=b'failure';p=raw/'F_1_gaia_al.response';p.write_bytes(b)
            p.with_suffix('.json').write_text(json.dumps(dict(http=503,sha256=hashlib.sha256(b).hexdigest(),bytes=len(b))))
            U.put_view(root,'raw_gaia','F_1_gaia_al',b'second',{})
            self.assertEqual(p.read_bytes(),b)
            self.assertTrue((raw/'F_1_gaia_al_r1.response').exists())
            self.assertEqual(V.lock_raw(root),2);V.verify_raw(root)
            p.write_bytes(b'corrupted')
            with self.assertRaises(ValueError):V.verify_raw(root)
    def test_gate_denominators_and_refusal(self):
        w=[dict(field=f'F{i}',source_id=str(100+j*4+i),t0_tcb=3000,tE_days=120,f_frac_16as=.9,role='x',band=b) for j,b in enumerate(S.BANDS) for i in range(4)]
        d=S.S32.build_draws(w);self.assertEqual(len(d),260)
        self.assertEqual(int(d.suite.isin(S.NEG).sum()),112)
        d['status']='evaluated';d['candidate']=~d.suite.isin(S.NEG)
        self.assertEqual(S.gate_summary(d)['gate'],'PASS')
        d.loc[d.suite.eq('alt_compound').idxmax(),'candidate']=True
        self.assertEqual(S.gate_summary(d)['gate'],'FAIL')
        d['candidate']=False
        self.assertEqual(S.gate_summary(d)['gate'],'FAIL')
        with tempfile.TemporaryDirectory() as t:
            with self.assertRaises((FileNotFoundError,ValueError,RuntimeError)):R.authorize(pathlib.Path(t),pathlib.Path(t))
    def test_stage_a_checkpoint(self):
        z=pathlib.Path('03_validation/phase33/checkpoint/stage_a_raw_and_tables.zip')
        with zipfile.ZipFile(z) as f:
            rows=list(csv.DictReader(io.TextIOWrapper(f.open('cohort_lock.csv'))))
            self.assertEqual(len(rows),100)
            self.assertEqual(len({r['gaia_source_id'] for r in rows}),100)
            self.assertFalse({r['gaia_source_id'] for r in rows}&A.exclusions())
            self.assertTrue(all(float(r['f_frac_16as'])>=.8 and r['n_nbr_2as']=='0' and r['n_brighter_16as']=='0' for r in rows))
            self.assertEqual(sum(float(r['gaia_ruwe'] or 'nan')>1.4 for r in rows),4)
            self.assertEqual(sum(r['nss_multiplicity_flag'].lower()=='true' for r in rows),5)

if __name__=='__main__':
    unittest.main()
