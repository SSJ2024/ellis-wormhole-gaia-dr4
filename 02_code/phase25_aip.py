"""Equivalent Gaia@AIP parent/flag witness using exact ID join and independent parent count.
All responses archived. No epoch data queried here."""
import pathlib, argparse, json
from concurrent.futures import ThreadPoolExecutor
import phase25_metadata as p
TAP='https://gaia.aip.de/tap'
def run(out,offline=False):
    out.mkdir(parents=True,exist_ok=True);raw=p.Raw(out/'raw',offline)
    def work(it):
        label,(ra,dec)=it
        where=[f"g.phot_g_mean_mag BETWEEN 12 AND 18 AND g.ra BETWEEN {ra-.06:.2f} AND {ra+.06:.2f} AND g.dec BETWEEN {dec-.05:.2f} AND {dec+.05:.2f} AND DISTANCE(g.ra,g.dec,{ra},{dec})<=0.05",
          f"g.phot_g_mean_mag BETWEEN 12 AND 18 AND 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{ra},{dec},0.05))"]
        fields=p.PARENT+p.FLAGS[1:]
        queries=[(f"SELECT TOP {p.CAP} "+','.join('g.'+x for x in p.PARENT)+','+','.join('f.'+x for x in p.FLAGS[1:])+" FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_flags AS f ON g.source_id=f.source_id WHERE "+w+" ORDER BY g.source_id",
                  'SELECT COUNT(*) AS n FROM gaiadr4.gaia_source AS g WHERE '+w) for w in where]
        rows=[]; count=None; statuses=[];state='PARENT_OR_FLAG_INCOMPLETE'
        for n,(q,cq) in enumerate(queries):
            with ThreadPoolExecutor(2) as ex:
                a=ex.submit(raw.rows,f'{label}_joined{n}',q,fields,TAP);c=ex.submit(raw.rows,f'{label}_count{n}',cq,['n'],TAP)
                rows,st=a.result();cr,cs=c.result()
            statuses.append([st,cs])
            if cs=='OK' and len(cr)==1 and cr[0]['n'].isdigit():count=int(cr[0]['n'])
            if st=='OK' and count is not None and len(rows)==count and len(rows)<p.CAP: break
            if n==1:
                ar,ast=raw.async_rows(label+'_async',q,fields,TAP);statuses.append([ast,'async_join'])
                if ast=='OK':rows=ar
        try:
            assert count is not None and len(rows)==count and len(rows)<p.CAP
            ids=[x['source_id'] for x in rows]
            assert len(set(ids))==len(ids) and all(x.isdigit() for x in ids) and list(map(int,ids))==sorted(map(int,ids))
            assert all(12<=float(x['phot_g_mean_mag'])<=18 and p.ssep(float(x['ra']),float(x['dec']),ra,dec)<=.050000001 for x in rows)
            for r in rows:
                for f in p.FLAGS[1:]:r[f]=p.boolean(r[f])
            state='OK'
        except Exception as e:state='PARENT_OR_FLAG_INCOMPLETE: '+str(e)
        both=[r for r in rows if r.get(p.FLAGS[1]) is True and r.get(p.FLAGS[2]) is True]
        witness=both[:50] if state=='OK' else []
        ids={x['source_id'] for x in witness}
        for r in rows:r['field']=label;r['original_witness']=r['source_id'] in ids
        s=dict(field=label,status=state,parent_count=count,parent_rows=len(rows),flag_rows=len(rows) if state=='OK' else None,both_flags=len(both) if state=='OK' else None,witness=len(witness),attempts=statuses)
        print(json.dumps(s),flush=True);return rows,s
    with ThreadPoolExecutor(2) as ex:results=list(ex.map(work,p.FIELDS.items()))
    p.csv_write(out/'parent_metadata.csv',[r for rs,_ in results for r in rs],['field']+p.PARENT+p.FLAGS[1:]+['original_witness'])
    (out/'metadata_summary.json').write_text(json.dumps([s for _,s in results],indent=2)+'\n')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=pathlib.Path,required=True);ap.add_argument('--offline',action='store_true');a=ap.parse_args();run(a.out,a.offline)
