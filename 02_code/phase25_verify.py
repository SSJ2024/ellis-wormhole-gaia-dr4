"""Offline reconstruction of Phase 25 metadata lock, and cadence if available."""
import csv,hashlib,json,pathlib,subprocess,sys,tempfile,zipfile
import phase25_enroll as e
import phase25_cadence as c
def extract(path,dest):
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        for n in z.namelist():
            assert not pathlib.PurePosixPath(n).is_absolute() and '..' not in pathlib.PurePosixPath(n).parts
        z.extractall(dest)
def verify_receipts(root):
    n=0
    for f in root.rglob('*.json'):
        rec=json.loads(f.read_text())
        if not isinstance(rec,dict) or 'sha256' not in rec or 'request_data' not in rec:continue
        b=f.with_suffix('.response').read_bytes()
        assert len(b)==rec['bytes'] and hashlib.sha256(b).hexdigest()==rec['sha256'],f
        n+=1
    return n
def main():
    r=pathlib.Path('03_validation/phase25/results')
    with tempfile.TemporaryDirectory() as td:
        t=pathlib.Path(td);extract(r/'metadata_raw_responses.zip',t);extract(r/'metadata_tables.zip',t/'tables')
        n=verify_receipts(t)
        expected={x['source_id'] for x in csv.DictReader((r/'historical_ids.csv').open())}
        m=json.loads((t/'tables'/'exclusion_membership.json').read_text())
        assert set().union(*(set(v) for v in m.values()))==expected
        # Addition of extra historical files could be a future exclusion expansion, never an outcome filter.
        assert len(expected)==3487
        e.run(t/'enrollment',t/'primary',t/'uws',r,offline=True)
        for name in ('enrolled.csv','enrollment_summary.json','missing_flag_validation.csv'):
            assert (t/'enrollment'/name).read_bytes()==(r/name).read_bytes(),name
        assert (t/'enrollment'/'parent_all.csv').read_bytes()==(t/'tables'/'parent_all.csv').read_bytes()
        rows=list(csv.DictReader((r/'enrolled.csv').open()))
        assert len(rows)==100 and len({x['source_id'] for x in rows})==100 and not expected.intersection(x['source_id'] for x in rows)
        assert sum(x['pilot_role']=='CADENCE_WITNESS' for x in rows)==20
        print(f'Metadata: {n} byte receipts; 100 new IDs and parent tables byte-identical')
        parts=sorted(r.glob('cadence_raw_part*.zip'))
        if parts:
            dest=t/'cadence';dest.mkdir()
            for z in parts:extract(z,dest)
            n=verify_receipts(dest);c.run(r/'enrolled.csv',dest,offline=True)
            for name in ('cadence_sources','gaia_transits','windows','independent_sources','independent_windows','independent_times'):
                assert (r/(name+'.csv')).read_bytes()==(dest/(name+'.csv')).read_bytes(),name
            print(f'Cadence: {n} byte receipts; six tables byte-identical')
if __name__=='__main__':main()
