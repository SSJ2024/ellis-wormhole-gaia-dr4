"""Verify archived byte receipts and exact offline coverage reproduction."""
import hashlib,json,pathlib,subprocess,sys,tempfile,zipfile
p=pathlib.Path('03_validation/phase24/results')
with tempfile.TemporaryDirectory() as td:
    out=pathlib.Path(td)
    with zipfile.ZipFile(p/'raw_public_responses.zip') as z:
        assert z.testzip() is None
        for n in z.namelist():
            assert n.startswith('raw/') and '..' not in pathlib.PurePosixPath(n).parts
        z.extractall(out)
    raw=out/'raw'; recs=0
    for f in raw.glob('*.json'):
        rec=json.loads(f.read_text())
        if 'sha256' not in rec:continue
        matches=[x for x in (f.with_suffix('.csv'),f.with_suffix('.dat')) if x.exists()]
        assert len(matches)==1,f
        b=matches[0].read_bytes();assert len(b)==rec['bytes'] and hashlib.sha256(b).hexdigest()==rec['sha256'],f
        recs+=1
    assert recs>=96,recs
    subprocess.run([sys.executable,'02_code/phase24_independent.py','--out',str(out),'--offline'],check=True)
    for name in ['coverage_sources.csv','coverage_bands.csv']:
        assert (p/name).read_bytes()==(out/name).read_bytes(),name
    print(f'{recs} individual raw HTTP receipts verified, both coverage tables byte-identical')
