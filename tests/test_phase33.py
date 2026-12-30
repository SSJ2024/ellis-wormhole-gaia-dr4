"""Stage 33 transport/gate regression tests; only synthetic and sealed metadata inputs."""
import csv
import hashlib
import importlib.util
import io
import json
import pathlib
import sys
import tempfile
import unittest
import zipfile
from unittest.mock import patch

import pandas as pd

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[1] / '02_code'))
import phase33_stage_a as A
import phase33_transport as T
import phase33_ztf_bulk as Z
import phase33_hats as H
import phase33_sim_gate as S
import phase33_real_search as R
import phase33_receipts as V
import phase33_resume_transport as U
import phase33_checkpoint as C


class Phase33Tests(unittest.TestCase):
    def test_checkpoint_restore_preserves_v1_and_reopens_only_working_copy(self):
        with tempfile.TemporaryDirectory() as d:
            base=pathlib.Path(d);checkpoint=base/'checkpoint';prior=base/'prior';root=base/'working'
            checkpoint.mkdir();prior.mkdir()
            lock=b'locked stage A cohort\n';(prior/'STAGE_A_LOCK.sha256').write_text(f'{hashlib.sha256(lock).hexdigest()}  stage_a.marker\n');(prior/'stage_a.marker').write_bytes(lock)
            (prior/'stage_b_summary.json').write_text('{"version":"v1"}\n')
            (prior/'STAGE_B_LOCK.sha256').write_text('v1 lock\n')
            files=sorted(p for p in prior.iterdir() if p.name!='CHECKPOINT_SHA256.txt')
            (prior/'CHECKPOINT_SHA256.txt').write_text(''.join(f'{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n' for p in files))
            (checkpoint/'metadata.txt').write_text('fixture\n')
            (checkpoint/'SHA256SUMS.txt').write_text(f'{hashlib.sha256((checkpoint/"metadata.txt").read_bytes()).hexdigest()}  metadata.txt\n')
            C.restore(checkpoint,root,prior)
            self.assertTrue((root/'STAGE_A_LOCK.sha256').is_file())
            self.assertFalse((root/'stage_b_summary.json').exists())
            self.assertFalse((root/'STAGE_B_LOCK.sha256').exists())
            self.assertTrue((prior/'stage_b_summary.json').is_file())

    def test_checkpoint_archive_and_pointer_are_checksummed(self):
        with tempfile.TemporaryDirectory() as d:
            base=pathlib.Path(d);checkpoint=base/'checkpoint';prior=base/'prior';root=base/'working'
            checkpoint.mkdir();prior.mkdir();root.mkdir()
            (prior/'payload.bin').write_bytes(b'prior artifact')
            (prior/'CHECKPOINT_SHA256.txt').write_text(f'{hashlib.sha256(b"prior artifact").hexdigest()}  payload.bin\n')
            (root/'stage_b_summary.json').write_text('{"band_windows":{"zi":0}}\n')
            C.archive_run(checkpoint,root,prior,'123','1','abc123')
            C.verify_manifest(checkpoint,'SHA256SUMS.txt')
            pointer=json.loads((checkpoint/'CURRENT_COMMISSIONING.json').read_text())
            self.assertEqual(pointer['run_id'],123)
            self.assertTrue((checkpoint/'commissioning_run_123_1.zip').is_file())
            self.assertTrue((checkpoint/C.PRIOR_ARCHIVE).is_file())
            meta=json.loads((checkpoint/'commissioning_run_123_1.json').read_text())
            self.assertEqual(meta['stage_summaries']['stage_b_summary.json']['band_windows']['zi'],0)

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
    def test_hats_oid_materialization_preserves_all_fields_and_exact_epoch(self):
        data={'123':dict(objectid='123',objra=10.,objdec=-2.,lightcurve=[dict(hmjd=59000.25,mag=15.2,magerr=.03,catflags=0),dict(hmjd=59001.25,mag=15.3,magerr=.04,catflags=32768)])}
        meta={'123':dict(oid='123',filtercode='zg',ra=10.,dec=-2.)}
        raw,n=H.materialize_source(data,meta,converter=lambda hmjd,ra,dec:hmjd-.001)
        self.assertEqual(n,2)
        rows=list(csv.DictReader(io.StringIO(raw.decode())))
        self.assertEqual([r['mjd'] for r in rows],['59000.2490000000','59001.2490000000'])
        self.assertEqual([r['catflags'] for r in rows],['0','32768'])
        self.assertEqual([r['filtercode'] for r in rows],['zg','zg'])
        self.assertEqual(rows[0]['hjd'],'2459000.75000000')
        self.assertEqual(rows[0]['mag'],'15.2')
    @unittest.skipUnless(importlib.util.find_spec('astropy'), 'optional Astropy installed by Phase33 CI')
    def test_hmjd_inverse_returns_utc_mjd(self):
        from astropy import units as u
        from astropy.coordinates import EarthLocation, SkyCoord
        from astropy.time import Time
        pos=SkyCoord(ra=154.1*u.deg,dec=13.3*u.deg,frame='icrs')
        loc=EarthLocation.from_geocentric(0*u.m,0*u.m,0*u.m)
        for utc in (55000.2,57000.2,59060.3415741):
            t=Time(utc+2400000.5,format='jd',scale='utc',location=loc)
            hmjd=utc+t.light_travel_time(pos,kind='heliocentric').to_value(u.day)
            recovered=H.hmjd_to_mjd(hmjd,154.1,13.3)
            self.assertLess(abs(recovered-utc)*86400,.05)

    def test_hats_parent_child_hash_chain(self):
        with tempfile.TemporaryDirectory() as d:
            root=pathlib.Path(d);bulk=root/'raw_ztf_bulk';child=root/'raw_ztf';bulk.mkdir();child.mkdir()
            parent=b'raw HATS rows'
            pp=bulk/'hats_000.response';pp.write_bytes(parent)
            pp.with_suffix('.json').write_text(json.dumps(dict(http=200,bytes=len(parent),sha256=hashlib.sha256(parent).hexdigest())))
            data=b'oid,mag\n123,15\n';cp=child/'F_123_ztf.response';cp.write_bytes(data)
            cp.with_suffix('.json').write_text(json.dumps(dict(http=200,bytes=len(data),sha256=hashlib.sha256(data).hexdigest(),derived_from_bulk='hats_000',parents=[['hats_000',hashlib.sha256(parent).hexdigest()]])))
            self.assertEqual(V.lock_raw(root),2);V.verify_raw(root)
            pp.write_bytes(b'corrupt')
            with self.assertRaises(ValueError):V.verify_raw(root)

    def test_hats_exact_ids_and_raw_provenance(self):
        record={'123':dict(objectid='123',objra=10.,objdec=-2.,lightcurve=[dict(hmjd=float('nan'),mag=None,magerr=float('inf'),catflags=0)])}
        self.assertIn(b'objectid',H.raw_payload(record,['123']))
        self.assertIn(b'"hmjd":null',H.raw_payload(record,['123']))
        ids,numbers=H.exact_query_ids(['4497033760549956736','4497033760549956737'])
        self.assertEqual(ids,['4497033760549956736','4497033760549956737'])
        self.assertEqual(numbers,[4497033760549956736,4497033760549956737])
        self.assertGreater(numbers[0],2**53)
        with self.assertRaises(ValueError):H.raw_payload({'999':record['123']},['123'])
        self.assertIn(b'456',H.raw_payload({'123':record['123']},['123','456']))
    def test_resume_uses_bulk_response_header_for_complete_oid(self):
        with tempfile.TemporaryDirectory() as d:
            root=pathlib.Path(d)
            meta=dict(field='N1',gaia_source_id='42',gaia_ra='10',gaia_dec='2')
            objects=[dict(oid='123',ra='10',dec='2',filtercode='zg')]
            header=b'oid,ra,dec,filtercode,mag'
            line=b'123,10,2,zg,15.2'
            with patch.object(U.Z,'existing',return_value=None), \
                 patch.object(U,'object_one',return_value=(['123'],objects)), \
                 patch.object(U.Z,'bulk_fetch',return_value=(header,{'123':[line]},'parent_0',{'sha256':'a'*64})):
                mapping=U.retry_ztf(root,'test_round',[meta])
            result=root/'raw_ztf'/'N1_42_ztf.response'
            self.assertTrue(result.is_file())
            self.assertEqual(result.read_bytes(),header+b'\n'+line+b'\n')
            self.assertEqual(mapping,[dict(source_id='42',oid='123',parent='test_round_object_42')])

    def test_resume_hats_cone_works_without_tap(self):
        with tempfile.TemporaryDirectory() as d:
            root=pathlib.Path(d);meta=dict(field='N1',gaia_source_id='42',gaia_ra='10',gaia_dec='2')
            objects=[dict(oid='123',ra=10.,dec=2.,filtercode='zg')]
            records={'123':dict(objectid='123',objra=10.,objdec=2.,filterid=1,nepochs=0,lightcurve=[])}
            with patch.object(U.Z,'existing',return_value=None), \
                 patch.object(U,'object_one',side_effect=TimeoutError('TAP unavailable')), \
                 patch.object(U.H,'objects_in_cone',return_value=objects), \
                 patch.object(U.H,'object_payload',return_value=b'object parent'), \
                 patch.object(U.H,'fetch_in_cone',return_value=records), \
                 patch.object(U.H,'materialize_source',return_value=(b'opaque source bytes',0)):
                mapping=U.retry_ztf(root,'test_round',[meta])
            self.assertEqual(mapping,[dict(source_id='42',oid='123',parent='test_round_object_42_hats_cone')])
            child=root/'raw_ztf'/'N1_42_ztf.json'
            parents=json.loads(child.read_text())['parents']
            self.assertEqual(len(parents),2)
            self.assertEqual(V.lock_raw(root),3)

    def test_hats_filter_and_count_mismatch_rejected(self):
        row=dict(objectid='123',objra=10.,objdec=2.,filterid=1,nepochs=2,lightcurve=[])
        with self.assertRaises(ValueError):H.checked_record(row,['123'])
        row['nepochs']=0
        rec=H.checked_record(row,['123'])
        with self.assertRaises(ValueError):H.materialize_source({'123':rec},{'123':dict(ra=10.,dec=2.,filtercode='zi')})
    def test_witness_gate_refuses_missing_zi_band(self):
        with tempfile.TemporaryDirectory() as d:
            root=pathlib.Path(d);wb=[];cohort=[]
            for band in ('zg','zr'):
                for i in range(4):
                    sid=f'{band}_{i}'
                    wb.append(dict(field='G041p14',gaia_source_id=sid,ztf_oid=f'oid_{sid}',band=band,f_frac_16as=.9,tE_days=120,al_outside=20,gaia_g_mag=15,t0_tcb=3200))
                    cohort.append(dict(gaia_source_id=sid,gaia_ra=10+i*.01,gaia_dec=12,gaia_g_mag=15))
            pd.DataFrame(wb).to_csv(root/'joint_qualified_window_bands.csv',index=False)
            pd.DataFrame(cohort).to_csv(root/'cohort_lock.csv',index=False)
            with self.assertRaisesRegex(ValueError,'insufficient distinct zi witnesses: 0/4'):
                S.witnesses(root)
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

    def test_expansion_eligibility_and_aggregate_checks(self):
        with tempfile.TemporaryDirectory() as d:
            base=pathlib.Path(d);gate=base/'gate';exp=base/'exp';gate.mkdir();exp.mkdir()
            valid=dict(field='G041p14',gaia_source_id='9000000000000000001',gaia_g_mag=14.5,gaia_l=41.0,gaia_b=14.0,gaia_dec=13.5,f_frac_16as=0.90,n_brighter_16as=0,n_nbr_2as=0)
            pd.DataFrame([dict(gaia_source_id='9000000000000000002')]).to_csv(gate/'cohort_lock.csv',index=False)
            cohort=pd.DataFrame([valid]).set_index('gaia_source_id')
            cohort.index=cohort.index.astype(str)
            pairs=pd.DataFrame([dict(gaia_source_id='9000000000000000001',ztf_oid='123',band='zg')])
            wb=pd.DataFrame([dict(gaia_source_id='9000000000000000001',ztf_oid='123',band='zg')])
            R.validate_batch_eligibility(cohort,pairs,wb,exp,gate)
            with self.assertRaisesRegex(RuntimeError,'unsupported band'):
                R.validate_batch_eligibility(cohort,pairs.assign(band='zx'),wb.assign(band='zx'),exp,gate)
            with self.assertRaisesRegex(RuntimeError,'fails frozen Phase 33 eligibility'):
                bad=cohort.copy();bad['f_frac_16as']=0.79
                R.validate_batch_eligibility(bad,pairs,wb,exp,gate)
            with self.assertRaisesRegex(RuntimeError,'overlaps commissioning cohort'):
                ov=pd.DataFrame([dict(valid,gaia_source_id='9000000000000000002')]).set_index('gaia_source_id')
                ov.index=ov.index.astype(str)
                ov_p=pairs.assign(gaia_source_id='9000000000000000002')
                R.validate_batch_eligibility(ov,ov_p,ov_p,exp,gate)
            with self.assertRaisesRegex(RuntimeError,'window-band OID/band missing'):
                R.validate_batch_eligibility(cohort,pairs,wb.assign(ztf_oid='999'),exp,gate)

    def test_prefetch_hats_batch_and_vectorized_materialize(self):
        with tempfile.TemporaryDirectory() as d:
            root=pathlib.Path(d)
            selected=[dict(field='N1',gaia_source_id='42',gaia_ra='10',gaia_dec='12'),dict(field='N1',gaia_source_id='43',gaia_ra='10.1',gaia_dec='12.1')]
            objs={'42':[dict(oid='123',ra=10.,dec=12.,filtercode='zg')]}
            recs={'42':{'123':dict(objectid='123',objra=10.,objdec=12.,filterid=1,nepochs=2,lightcurve=[dict(hmjd=59000.5,mag=15.0,magerr=0.02,catflags=0),dict(hmjd=59001.5,mag=15.1,magerr=0.03,catflags=0)])}}
            with patch.object(U.H,'objects_in_cones',return_value=(objs,{'43':TimeoutError('miss')})), \
                 patch.object(U.H,'object_payload',return_value=b'object batch parent'), \
                 patch.object(U.H,'fetch_in_cones',return_value=(recs,{})), \
                 patch.object(U.H,'hmjd_to_mjd_array',return_value=[59000.499,59001.499]) as vec_mock:
                mapping=U.prefetch_hats_batch(root,'rnd1',selected)
            vec_mock.assert_called_once()
            self.assertEqual(mapping,[dict(source_id='42',oid='123',parent='rnd1_object_42_hats_batch')])
            self.assertTrue((root/'raw_ztf'/'N1_42_ztf.response').is_file())
            self.assertFalse((root/'raw_ztf'/'N1_43_ztf.response').exists())
            self.assertEqual(V.lock_raw(root),3)

if __name__=='__main__':
    unittest.main()

