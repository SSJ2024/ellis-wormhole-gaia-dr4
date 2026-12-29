"""Reconstruct the Phase 26 observational coverage tables from archived bytes, offline."""
import csv, hashlib, json, pathlib, tempfile, zipfile
import phase26_archive_first as a

def main():
    base=pathlib.Path('03_validation/phase26/results')
    p25=pathlib.Path('03_validation/phase25/results')
    with tempfile.TemporaryDirectory() as td:
        t=pathlib.Path(td)
        names=set()
        for part in sorted(base.glob('raw_part*.zip')):
            with zipfile.ZipFile(part) as z:
                assert z.testzip() is None
                for n in z.namelist():
                    pn=pathlib.PurePosixPath(n)
                    assert len(pn.parts)==2 and pn.parts[0]=='raw' and pn.suffix in ('.response','.json') and n not in names
                    names.add(n)
                z.extractall(t)
        raw=t/'raw'
        receipts=sorted(raw.glob('*.json'))
        assert len(receipts)==22 and len(names)==44
        for f in receipts:
            j=json.loads(f.read_text())
            b=f.with_suffix('.response').read_bytes()
            assert len(b)==j['bytes'] and hashlib.sha256(b).hexdigest()==j['sha256'] and j['http']==200,f
            assert f.stem in ('virac_parent','virac_count') or f.stem.endswith('_virac_lc')
        a.run_pre(p25,t,offline=True)
        for name in ('virac_parent_selection.csv','ir_sources.csv','ir_windows.csv','ir_times.csv','gaia_proposed_lock.csv','pre_summary.json'):
            assert (base/name).read_bytes()==(t/name).read_bytes(),name
        s=json.loads((t/'pre_summary.json').read_text())
        assert (s['parent_count'],s['ir_witnesses'],s['ir_access_complete'],s['ir_tested_windows'],s['ir_rich_sources'],s['ir_rich_windows'],s['proposed_gaia_windows'])==(12022,20,20,480,0,0,0)
        assert s['gaia_epoch_access']=='NOT_RUN_UNTIL_GITHUB_LOCK'
        assert not list(csv.DictReader((t/'gaia_proposed_lock.csv').open()))
        print('PASS: 22 original HTTP receipts, 6 tables/summary byte-identical; no Gaia epoch access or signal scoring.')
if __name__=='__main__': main()
