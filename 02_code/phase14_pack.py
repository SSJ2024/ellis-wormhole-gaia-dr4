"""Build self-contained Phase 14 delta archives, with per-file SHA-256 manifests.
Extract on top of reconstructed v0.13.0 + v0.13.1. Parent version stays immutable.
"""
from pathlib import Path
import zipfile,hashlib,csv,json,io,argparse
ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase14';A=ROOT/'archives/v0.14.0';A.mkdir(parents=True,exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def files(path):
    return sorted(p for p in path.rglob('*') if p.is_file() and not p.name.endswith('.tmp'))
def pack(name,paths):
    paths=sorted(set(paths))
    # Compress individual file to estimate pack size conservatively. Store file in a normal ZIP with original path.
    import zlib
    parts=[];group=[];size=0
    for p in paths:
        payload=p.read_bytes();est=len(zlib.compress(payload,6))+2*len(str(p.relative_to(ROOT)))+512
        if group and size+est>2_700_000:parts.append(group);group=[];size=0
        group.append(p);size+=est
    if group:parts.append(group)
    for j,group in enumerate(parts,1):
        dest=A/f'Phase14_{name}_{j:02d}.zip';buf=io.StringIO();w=csv.writer(buf);w.writerow(['path','bytes','sha256'])
        with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
            for p in group:
                rel=str(p.relative_to(ROOT));b=p.read_bytes();w.writerow([rel,len(b),hashlib.sha256(b).hexdigest()]);z.writestr(rel,b)
            z.writestr(f'archives/v0.14.0/manifests/{dest.stem}.csv',buf.getvalue())
        with zipfile.ZipFile(dest) as z:
            assert z.testzip() is None
            for row in csv.DictReader(buf.getvalue().splitlines()):
                b=z.read(row['path']);assert len(b)==int(row['bytes']) and hashlib.sha256(b).hexdigest()==row['sha256']
        print(dest.name,len(group),dest.stat().st_size,sha(dest),flush=True)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--acquisition-only',action='store_true');a=ap.parse_args()
    F=ROOT/'03_validation/phase13b_fresh'
    if a.acquisition_only:
        pack('Gaia_Acquisition',files(ROOT/'01_data/phase13b_fresh')+[F/'real'/x for x in ['batch_manifest.json','acquisition_audit.csv','ingest.csv']]+[V/'acquire.log',V/'prior_batch_manifest.json',V/'baseline_hashes.txt'])
    else:
        pack('Prospective_Validation',files(F/'sim')+files(F/'real/p13b_evidence')+[F/'real/p13b_real_scores.csv'])
        pack('Nuisance_Calibration',files(V))
    zs=sorted(A.glob('*.zip'));(A/'SHA256SUMS.txt').write_text(''.join(f'{sha(p)}  archives/v0.14.0/{p.name}\n' for p in zs))
if __name__=='__main__':main()
