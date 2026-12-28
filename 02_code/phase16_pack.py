"""Reproducibility delta; deterministic content-addressed archival blocks."""
from pathlib import Path
import csv,io,zipfile,hashlib,zlib,argparse,json
import pandas as pd
ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase16';B=V/'blind';A=ROOT/'archives/v0.16.0'
A.mkdir(parents=True,exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def files(p):return sorted(x for x in p.rglob('*') if x.is_file() and x.suffix!='.tmp')
def pack(name,paths):
 paths=sorted(set(paths));parts=[];group=[];size=0
 for p in paths:
  b=p.read_bytes();est=len(zlib.compress(b,6))+2*len(str(p.relative_to(ROOT)))+512
  if group and size+est>2_400_000:parts.append(group);group=[];size=0
  group.append(p);size+=est
 if group:parts.append(group)
 for j,g in enumerate(parts,1):
  dest=A/f'Phase16_{name}_{j:02d}.zip';buf=io.StringIO();w=csv.writer(buf);w.writerow(['path','bytes','sha256'])
  # Fixed member metadata makes byte-identical independent re-packs.
  with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
   for p in g:
    rel=str(p.relative_to(ROOT));b=p.read_bytes();w.writerow([rel,len(b),hashlib.sha256(b).hexdigest()]);z.writestr(zipfile.ZipInfo(rel,date_time=(2026,12,28,0,0,0)),b,compress_type=zipfile.ZIP_DEFLATED,compresslevel=6)
   z.writestr(zipfile.ZipInfo(f'archives/v0.16.0/manifests/{dest.stem}.csv',date_time=(2026,12,28,0,0,0)),buf.getvalue(),compress_type=zipfile.ZIP_DEFLATED)
  with zipfile.ZipFile(dest) as z:
   assert z.testzip() is None
   for row in csv.DictReader(buf.getvalue().splitlines()):
    data=z.read(row['path']);assert len(data)==int(row['bytes']) and hashlib.sha256(data).hexdigest()==row['sha256']
  print(dest.name,len(g),dest.stat().st_size,sha(dest),flush=True)
def main():
 ap=argparse.ArgumentParser();ap.add_argument('--raw-only',action='store_true');ap.add_argument('--incremental',action='store_true');ap.add_argument('--fresh-acq-only',action='store_true');ap.add_argument('--fresh-r06-only',action='store_true');a=ap.parse_args()
 cad=pd.read_csv(B/'cadences.csv',dtype={'source_id':str});sids=cad.source_id.tolist()
 if not list(A.glob('Phase16_Gaia_Cadences_*.zip')):
  raw=[p for r in cad.to_dict('records') for sub in ('raw','derived') for p in files(ROOT/r['data_dir']/sub/r['source_id'])]
  assert len(raw)==len(cad)*5
  pack('Gaia_Cadences',raw+[B/'cadences.csv'])
 if a.fresh_acq_only:
  pack('Acquisition',files(V/'acquisition')+files(ROOT/'01_data/phase16_fresh'))
 if a.fresh_r06_only:
  pack('Fresh_R06',files(V/'fresh/R06'))
 if not (a.raw_only or a.fresh_acq_only or a.fresh_r06_only):
  packaged=set()
  for j in range(0,len(sids),10):
   group=sids[j:j+10];name=f'Block{j//10+1:02d}'
   if not all((B/'shards'/f'{sid}.csv').is_file() and len(pd.read_csv(B/'shards'/f'{sid}.csv',usecols=['trial']))==30 for sid in group):continue
   if not list(A.glob(f'Phase16_{name}_*.zip')):
    ps=[]
    for sid in group:
     ps += [B/'shards'/f'{sid}.csv']+sorted((B/'injections').glob(f'{sid}_*.npz'))
     for ep in (B/'evidence').glob(f'{sid}_*'):ps+=files(ep)
    pack(name,ps)
   packaged.update(group)
  if not a.incremental:
   ps=[]
   for sid in set(sids)-packaged:
    p=B/'shards'/f'{sid}.csv'
    if p.is_file():ps.append(p)
    ps+=sorted((B/'injections').glob(f'{sid}_*.npz'))
    for ep in (B/'evidence').glob(f'{sid}_*'):ps+=files(ep)
   if ps:pack('Partial',ps)
   pack('Development',files(V/'development'))
   pack('Diagnostics',files(V/'diagnostics'))
   pack('BoundaryDevelopment',files(V/'boundary_development'))
   pack('Audit',files(V/'audit_shards'))
   pack('Acquisition',files(V/'acquisition')+files(ROOT/'01_data/phase16_fresh'))
   for name in ('R06','R01_R05'):
    pack('Fresh_'+name,files(V/'fresh'/name))
   pack('Fresh_Summary',[p for p in (V/'fresh').glob('*') if p.is_file()])
   pack('Summary',[p for p in V.glob('*') if p.is_file()]+[p for p in B.glob('*') if p.is_file()])
 (A/'SHA256SUMS.txt').write_text(''.join(f'{sha(p)}  {p.relative_to(ROOT)}\n' for p in sorted(A.glob('*.zip'))))
 idx=[];seen={}
 for p in sorted(A.glob('*.zip')):
  with zipfile.ZipFile(p) as z:
   m=f'archives/v0.16.0/manifests/{p.stem}.csv';records=list(csv.DictReader(z.read(m).decode().splitlines()))
   for r in records:
    name=r['path'];h=r['sha256'];assert name not in seen or seen[name]==h,name;seen[name]=h
   idx.append(dict(path=str(p.relative_to(ROOT)),sha256=sha(p),bytes=p.stat().st_size,files=len(records),npz=sum(r['path'].endswith('.npz') for r in records)))
 (A/'ARCHIVE_INDEX.json').write_text(json.dumps(dict(archives=idx,n_archives=len(idx),n_unique_files=len(seen),n_npz=sum(x.endswith('.npz') for x in seen)),indent=2)+'\n')
if __name__=='__main__':main()
