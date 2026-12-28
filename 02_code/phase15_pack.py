"""Pack precisely the selected raw cadences, locked draws, scored arrays and evidence."""
from pathlib import Path
import csv,io,zipfile,hashlib,zlib,argparse,json
import pandas as pd
ROOT=Path(__file__).resolve().parents[1]
V=ROOT/'03_validation/phase15';A=ROOT/'archives/v0.15.0-r';A.mkdir(parents=True,exist_ok=True)
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def files(p):return sorted(x for x in p.rglob('*') if x.is_file() and x.suffix!='.tmp')
def pack(name,paths):
    paths=sorted(set(paths));parts=[];group=[];size=0
    for p in paths:
        b=p.read_bytes();est=len(zlib.compress(b,6))+2*len(str(p.relative_to(ROOT)))+512
        if group and size+est>2_500_000:parts.append(group);group=[];size=0
        group.append(p);size+=est
    if group:parts.append(group)
    for dest in A.glob(f'Phase15R_{name}_*.zip'):dest.unlink()
    for j,group in enumerate(parts,1):
        dest=A/f'Phase15R_{name}_{j:02d}.zip';buf=io.StringIO();w=csv.writer(buf);w.writerow(['path','bytes','sha256'])
        with zipfile.ZipFile(dest,'w',zipfile.ZIP_DEFLATED,compresslevel=6) as z:
            for p in group:
                rel=str(p.relative_to(ROOT));b=p.read_bytes();w.writerow([rel,len(b),hashlib.sha256(b).hexdigest()]);z.writestr(rel,b)
            z.writestr(f'archives/v0.15.0-r/manifests/{dest.stem}.csv',buf.getvalue())
        with zipfile.ZipFile(dest) as z:
            assert z.testzip() is None
            for row in csv.DictReader(buf.getvalue().splitlines()):
                b=z.read(row['path']);assert len(b)==int(row['bytes']) and hashlib.sha256(b).hexdigest()==row['sha256']
        print(dest.name,len(group),dest.stat().st_size,sha(dest),flush=True)
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--raw-only',action='store_true');ap.add_argument('--results-only',action='store_true');ap.add_argument('--incremental',action='store_true');a=ap.parse_args()
    if not a.results_only and not a.incremental:
        sids=pd.read_csv(V/'cadences.csv',dtype={'source_id':str}).source_id;data=ROOT/'01_data/phase13_hunt'
        raw=[p for sid in sids for sub in ('raw','derived') for p in files(data/sub/sid)]
        assert len(raw)==len(sids)*5,(len(raw),len(sids))
        pack('Gaia_Cadences',raw+[V/'cadences.csv'])
    if not a.raw_only:
        # Completed 10-source blocks are immutable, so they may be archived during scoring.
        sids=pd.read_csv(V/'cadences.csv',dtype={'source_id':str}).source_id.tolist()
        packaged=set()
        for j in range(0,len(sids),10):
            group=sids[j:j+10];name=f'CohortB_Block{j//10+1:02d}'
            complete=all((V/'shards'/f'{sid}.csv').is_file() and len(pd.read_csv(V/'shards'/f'{sid}.csv',usecols=['trial']))==26 for sid in group)
            if not complete:continue
            if not list(A.glob(f'Phase15R_{name}_*.zip')):
                ps=[]
                for sid in group:
                    ps += [V/'shards'/f'{sid}.csv']+sorted((V/'injections').glob(f'{sid}_*.npz'))
                    for ep in (V/'evidence').glob(f'{sid}_*'):ps+=files(ep)
                pack(name,ps)
            packaged.update(group)
        if not a.incremental:
            # Final/partial checkpoint only when the runner is stopped.
            ps=[]
            for sid in set(sids)-packaged:
                p=V/'shards'/f'{sid}.csv'
                if p.is_file():ps.append(p)
                ps+=sorted((V/'injections').glob(f'{sid}_*.npz'))
                for ep in (V/'evidence').glob(f'{sid}_*'):ps+=files(ep)
            if ps:pack('CohortB_Partial',ps)
            pack('Summary',[p for p in V.glob('*') if p.is_file() and p.name not in ['acquire.log']])
            pack('Retrospective_Evidence',files(V/'retrospective_evidence'))
    (A/'SHA256SUMS.txt').write_text(''.join(f'{sha(p)}  {p.relative_to(ROOT)}\n' for p in sorted(A.glob('*.zip'))))
    # Whole-archive inventory, including duplicate-path consistency checks.
    archive_index=[];seen={}
    for p in sorted(A.glob('*.zip')):
        with zipfile.ZipFile(p) as z:
            m=f'archives/v0.15.0-r/manifests/{p.stem}.csv';records=list(csv.DictReader(z.read(m).decode().splitlines()))
            for row in records:
                name=row['path'];h=row['sha256'];assert name not in seen or seen[name]==h,name;seen[name]=h
            archive_index.append(dict(path=str(p.relative_to(ROOT)),sha256=sha(p),bytes=p.stat().st_size,files=len(records),npz=sum(x['path'].endswith('.npz') for x in records)))
    (A/'ARCHIVE_INDEX.json').write_text(json.dumps(dict(archives=archive_index,n_archives=len(archive_index),n_unique_files=len(seen),n_npz=sum(x.endswith('.npz') for x in seen)),indent=2)+'\n')
if __name__=='__main__':main()
