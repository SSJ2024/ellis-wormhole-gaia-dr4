"""Offline exact recreation of all Phase 27 observation schedule metadata results."""
import csv,hashlib,json,pathlib,tempfile,zipfile
import phase27_footprints as p

def main():
    r=pathlib.Path('03_validation/phase27/results')
    with tempfile.TemporaryDirectory() as td:
        t=pathlib.Path(td);names=set()
        for f in sorted(r.glob('raw_part*.zip')):
            with zipfile.ZipFile(f) as z:
                assert z.testzip() is None
                for n in z.namelist():
                    pn=pathlib.PurePosixPath(n)
                    assert len(pn.parts)==2 and pn.parts[0]=='raw' and pn.suffix in ('.json','.response') and n not in names
                    names.add(n)
                z.extractall(t)
        recs=sorted((t/'raw').glob('*.json'))
        assert len(recs)==26 and len(names)==52
        status=[]
        for rec in recs:
            j=json.loads(rec.read_text());b=rec.with_suffix('.response').read_bytes()
            assert len(b)==j['bytes'] and hashlib.sha256(b).hexdigest()==j['sha256'],rec
            status.append(j['http'])
        assert status.count(200)==22 and status.count(400)==4
        p.run(t,offline=True)
        for n in ('summary.json','tiles.csv','nominated_windows.csv'):
            assert (r/n).read_bytes()==(t/n).read_bytes(),n
        with zipfile.ZipFile(r/'windows.zip') as z:assert z.read('windows.csv')==(t/'windows.csv').read_bytes()
        b=b''
        for i in (1,2):
            with zipfile.ZipFile(r/f'tile_nights_part{i:02d}.zip') as z:b+=z.read(f'tile_nights.csv.part{i:02d}')
        assert b==(t/'tile_nights.csv').read_bytes()
        s=json.loads((t/'summary.json').read_text())
        assert s['parent_complete'] and s['all_ks_records']==s['unique_observation_ids']==174340
        assert (s['complete_tiles'],s['unknown_tiles'],s['tile_nights'],s['evaluated_windows'],s['eligible_tiles'],s['eligible_windows'])==(348,0,25160,84564,8,108)
        assert s['nominated_tiles']==['b310','b295','b296']
        assert len(list(csv.DictReader((t/'nominated_windows.csv').open())))==42
        assert s['real_scoring']==s['source_identity_and_gaia_coverage']=='NOT_RUN'
        print('PASS: 26 byte-verified public HTTP receipts; all 5 output tables/summary byte-identical, 174340 exact unique obs IDs, no stellar signal requests.')
if __name__=='__main__':main()
