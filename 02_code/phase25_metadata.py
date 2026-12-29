"""Phase 25: equivalent fixed-geometry Gaia DR4 metadata witness. No epoch values."""
import argparse,csv,datetime,hashlib,io,json,math,pathlib,re,time,urllib.parse,urllib.request,urllib.error
from concurrent.futures import ThreadPoolExecutor
TAP='https://gea.esac.esa.int/tap-server/tap'
FIELDS={'B':(270,-29),'O':(270,-15)}
CAP=5001
PARENT=['source_id','ra','dec','phot_g_mean_mag','ref_epoch','pmra','pmdec']
FLAGS=['source_id','has_epoch_astrometry','has_epoch_photometry']
def csv_rows(b,fields):
    reader=csv.DictReader(io.StringIO(b.decode('utf-8-sig')))
    if not reader.fieldnames or not set(fields).issubset(reader.fieldnames):
        raise ValueError('missing expected header')
    return list(reader)
def csv_write(path,rows,fields):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=fields,extrasaction='ignore');w.writeheader();w.writerows(rows)
def ssep(ra,dec,r,d):
    a,b,c,e=map(math.radians,(ra,dec,r,d))
    h=math.sin((b-e)/2)**2+math.cos(b)*math.cos(e)*math.sin((a-c)/2)**2
    return math.degrees(2*math.asin(min(1,math.sqrt(max(0,h)))))
def boolean(v):
    if v.lower().strip() in ('true','1','t'):return True
    if v.lower().strip() in ('false','0','f'):return False
    raise ValueError('invalid flag')
def hashb(b):return hashlib.sha256(b).hexdigest()
class Raw:
    def __init__(self,path,offline=False):self.path=path;path.mkdir(parents=True,exist_ok=True);self.offline=offline
    def get(self,key,url,data=None):
        p=self.path/(key+'.response');m=self.path/(key+'.json')
        if p.exists() and m.exists():
            b=p.read_bytes();r=json.loads(m.read_text())
            assert r['url']==url and r['request_data']==data and hashb(b)==r['sha256'],key
            return b,r
        if self.offline: raise FileNotFoundError(key)
        r={'url':url,'request_data':data,'utc':datetime.datetime.now(datetime.timezone.utc).isoformat()}
        try:
            req=urllib.request.Request(url,data=data.encode() if data else None,headers={'User-Agent':'Ellis Phase25 public scientific access witness','Accept':'text/csv, */*'})
            with urllib.request.urlopen(req,timeout=40) as f:
                b=f.read(16_000_001);r.update(http=f.status,final_url=f.geturl(),content_type=f.headers.get('Content-Type'),location=f.headers.get('Location'))
                if len(b)>16_000_000:r['error']='response cap exceeded'
        except urllib.error.HTTPError as e:
            b=e.read(1_000_000);r.update(http=e.code,error=str(e),final_url=e.geturl())
        except Exception as e:
            b=b'';r.update(http=None,error=repr(e))
        r.update(sha256=hashb(b),bytes=len(b));p.write_bytes(b);m.write_text(json.dumps(r,indent=2)+'\n')
        print(key,r.get('http'),len(b),r.get('error',''),flush=True);return b,r
    def rows(self,key,query,fields,tap=TAP):
        url=tap+'/sync?'+urllib.parse.urlencode(dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=CAP,QUERY=query))
        b,r=self.get(key,url)
        try:
            if r['http']!=200 or r.get('error'):raise ValueError(r.get('error','HTTP'))
            return csv_rows(b,fields),'OK'
        except Exception as e: return [],'ACCESS_OR_SCHEMA_ERROR: '+str(e)
    def async_rows(self,key,query,fields,tap=TAP):
        data=urllib.parse.urlencode(dict(PHASE='RUN',REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=CAP,QUERY=query))
        b,r=self.get(key+'_create',tap+'/async',data)
        job=r.get('final_url','')
        if not job.startswith(tap+'/async/') or r.get('http')!=200:return [],'ASYNC_CREATE_FAILED'
        # UWS phase polling, never inspect values.
        for i in range(12):
            b,r=self.get(key+f'_phase{i:02}',job.rstrip('/')+'/phase')
            phase=b.decode(errors='replace').strip()
            if phase=='COMPLETED':
                b,r=self.get(key+'_result',job.rstrip('/')+'/results/result')
                try:
                    if r['http']!=200 or r.get('error'):raise ValueError('HTTP error')
                    return csv_rows(b,fields),'OK'
                except Exception as e:return [],'ASYNC_RESULT_FAILED: '+str(e)
            if phase in ('ERROR','ABORTED'):return [],'ASYNC_'+phase[:80]
            if r.get('http') not in (200,503,502,504,None):return [],'ASYNC_PHASE_HTTP_'+str(r.get('http'))
            if not self.offline:time.sleep(5)
        return [],'ASYNC_TIMEOUT'
def parent_fields(raw,label,ra,dec):
    circle=f"phot_g_mean_mag BETWEEN 12 AND 18 AND 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra},{dec},0.05))"
    where=[circle,circle+f" AND ra BETWEEN {ra-.06:.2f} AND {ra+.06:.2f} AND dec BETWEEN {dec-.05:.2f} AND {dec+.05:.2f}"]
    rows=[]; count=None; statuses=[]
    for idx,w in enumerate(where):
        q=f"SELECT TOP {CAP} {','.join(PARENT)} FROM gaiadr4.gaia_source WHERE {w} ORDER BY source_id"
        cq=f'SELECT COUNT(*) AS n FROM gaiadr4.gaia_source WHERE {w}'
        with ThreadPoolExecutor(2) as ex:
            a=ex.submit(raw.rows,f'{label}_parent{idx}',q,PARENT)
            c=ex.submit(raw.rows,f'{label}_count{idx}',cq,['n'])
            rows,st=a.result(); cr,cs=c.result()
        statuses.append([st,cs])
        if cs=='OK' and len(cr)==1 and cr[0]['n'].isdigit():count=int(cr[0]['n'])
        if st=='OK' and count is not None and len(rows)==count and len(rows)<CAP:break
        if idx==1:
            # A bounded async attempt on the same geometry, only if synchronous incomplete.
            ar,ast=raw.async_rows(label+'_async',q,PARENT);statuses.append([ast,'async_parent'])
            if ast=='OK':rows=ar
    try:
        if count is None or len(rows)!=count or len(rows)>=CAP:raise ValueError('missing count, cap or mismatch')
        assert len({x['source_id'] for x in rows})==len(rows)
        assert all(x['source_id'].isdigit() and 12<=float(x['phot_g_mean_mag'])<=18 and ssep(float(x['ra']),float(x['dec']),ra,dec)<=.050000001 for x in rows)
        assert [int(x['source_id']) for x in rows]==sorted(int(x['source_id']) for x in rows)
        return rows,count,'OK',statuses
    except Exception as e:return rows,count,'PARENT_INCOMPLETE: '+str(e),statuses
def flags(raw,label,rows):
    found={}; errors=[]
    ids=[r['source_id'] for r in rows]
    def query(batch,k):
        q='SELECT '+','.join(FLAGS)+' FROM gaiadr4.all_source_flags WHERE source_id IN ('+','.join(batch)+')'
        data,st=raw.rows(k,q,FLAGS)
        try:
            if st!='OK' or len(data)!=len(batch) or set(x['source_id'] for x in data)!=set(batch):raise ValueError(st+' incomplete flags')
            return {x['source_id']:(boolean(x[FLAGS[1]]),boolean(x[FLAGS[2]])) for x in data}
        except Exception as e:errors.append([k,str(e)]);return None
    for i in range(0,len(ids),100):
        group=ids[i:i+100];k=f'{label}_flags_{i//100:03}'
        val=query(group,k)
        if val is None:
            for j in range(0,len(group),25):
                v=query(group[j:j+25],k+f'_retry{j//25}')
                if v is not None:found.update(v)
        else:found.update(val)
    return found,errors
def run(out,offline=False):
    out.mkdir(parents=True,exist_ok=True); raw=Raw(out/'raw',offline)
    def work(it):
        label,(ra,dec)=it;rows,count,state,attempts=parent_fields(raw,label,ra,dec)
        flagmap,errors=flags(raw,label,rows) if state=='OK' else ({},[])
        if state=='OK' and len(flagmap)!=len(rows):state='FLAG_INCOMPLETE'
        for r in rows:
            r['field']=label;r['has_epoch_astrometry']='';r['has_epoch_photometry']='';r['original_witness']=False
            if r['source_id'] in flagmap:
                r['has_epoch_astrometry'],r['has_epoch_photometry']=flagmap[r['source_id']]
        both=[r for r in rows if flagmap.get(r['source_id'])==(True,True)]
        witness=both[:50] if state=='OK' else []
        for r in witness:r['original_witness']=True
        summary={'field':label,'status':state,'parent_count':count,'parent_rows':len(rows),'flag_rows':len(flagmap),'both_flags':len(both) if state=='OK' else None,'witness':len(witness),'attempts':attempts,'flag_errors':errors}
        print(json.dumps(summary),flush=True)
        return rows,summary
    with ThreadPoolExecutor(2) as ex:result=list(ex.map(work,FIELDS.items()))
    fields=['field']+PARENT+FLAGS[1:]+['original_witness']
    csv_write(out/'parent_metadata.csv',[x for rs,_ in result for x in rs],fields)
    (out/'metadata_summary.json').write_text(json.dumps([s for _,s in result],indent=2)+'\n')
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=pathlib.Path,required=True);ap.add_argument('--offline',action='store_true');a=ap.parse_args();run(a.out,a.offline)
