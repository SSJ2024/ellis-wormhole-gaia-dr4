"""Full-parent exact-ID UWS join and count recovery, no real signal outcomes."""
import argparse,json,pathlib
from concurrent.futures import ThreadPoolExecutor
import phase25_metadata as p
def run(out,primary,mirror=None,offline=False):
    out.mkdir(parents=True,exist_ok=True);raw=p.Raw(out/'raw',offline)
    def work(it):
        label,(ra,dec)=it
        w=f"g.phot_g_mean_mag BETWEEN 12 AND 18 AND 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{ra},{dec},0.05))"
        q=f"SELECT TOP {p.CAP} "+','.join('g.'+x for x in p.PARENT)+','+','.join('f.'+x for x in p.FLAGS[1:])+" FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_flags AS f ON g.source_id=f.source_id WHERE "+w+" ORDER BY g.source_id"
        cq='SELECT COUNT(*) AS n FROM gaiadr4.gaia_source AS g WHERE '+w
        count=None; statuses=[]
        previous=p.csv_rows((primary/'raw'/f'{label}_async_result.response').read_bytes(),p.PARENT)
        if label=='B':
            a=p.csv_rows((primary/'raw'/'B_count0.response').read_bytes(),['n']);b=p.csv_rows((primary/'raw'/'B_count1.response').read_bytes(),['n'])
            assert len(a)==len(b)==1 and a==b;count=int(a[0]['n']);cs='REUSED_TWO_MATCHING_ESA_COUNTS'
        with ThreadPoolExecutor(2) as ex:
            j=ex.submit(raw.async_rows,label+'_join',q,p.PARENT+p.FLAGS[1:])
            c=ex.submit(raw.async_rows,label+'_count',cq,['n']) if count is None else None
            rows,st=j.result()
            if c:
                cr,cs=c.result()
                if cs=='OK' and len(cr)==1 and cr[0]['n'].isdigit():count=int(cr[0]['n'])
        source='ESA_UWS'; state='OK'
        if st!='OK' and mirror is not None:
            f=mirror/'raw'/f'{label}_async_result.response'
            if f.exists():
                try: rows=p.csv_rows(f.read_bytes(),p.PARENT+p.FLAGS[1:]);source='AIP_UWS_CROSSCHECK'
                except Exception:pass
        try:
            ids=[x['source_id'] for x in rows]; prev=[x['source_id'] for x in previous]
            assert count is not None and len(rows)==count==len(previous) and len(rows)<p.CAP,'count or parent incomplete'
            assert ids==prev and len(set(ids))==len(ids),'IDs not exact ordered parent'
            assert all(x.isdigit() for x in ids),'nonexact ID'
            assert all(12<=float(x['phot_g_mean_mag'])<=18 and p.ssep(float(x['ra']),float(x['dec']),ra,dec)<=.050000001 for x in rows),'geometry'
            for r in rows:
                for f in p.FLAGS[1:]:r[f]=p.boolean(r[f])
        except Exception as e:state='INCOMPLETE: '+str(e)
        both=[r for r in rows if r.get(p.FLAGS[1]) is True and r.get(p.FLAGS[2]) is True] if state=='OK' else []
        witness={x['source_id'] for x in both[:50]}
        for r in rows:r['field']=label;r['original_witness']=r['source_id'] in witness
        summary={'field':label,'status':state,'parent_count':count,'parent_rows':len(previous),'joined_rows':len(rows),'flag_rows':len(rows) if state=='OK' else None,'both_flags':len(both) if state=='OK' else None,'witness':len(witness),'source':source,'join_status':st,'count_status':cs}
        print(json.dumps(summary),flush=True);return rows,summary
    with ThreadPoolExecutor(2) as ex:result=list(ex.map(work,p.FIELDS.items()))
    p.csv_write(out/'parent_metadata.csv',[x for rs,_ in result for x in rs],['field']+p.PARENT+p.FLAGS[1:]+['original_witness'])
    (out/'metadata_summary.json').write_text(json.dumps([s for _,s in result],indent=2)+'\n')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=pathlib.Path,required=True);ap.add_argument('--primary',type=pathlib.Path,required=True);ap.add_argument('--mirror',type=pathlib.Path);ap.add_argument('--offline',action='store_true');a=ap.parse_args();run(a.out,a.primary,a.mirror,a.offline)
