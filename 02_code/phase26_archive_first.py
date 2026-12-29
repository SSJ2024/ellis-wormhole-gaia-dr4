"""Phase 26: archive-first information-only feasibility. No signal measurements read."""
import argparse,csv,json,math,pathlib,statistics,zipfile
from decimal import Decimal
from concurrent.futures import ThreadPoolExecutor
import phase25_metadata as p
import phase25_cadence as c
B=(270,-29)
SRC=['sourceid','ra','de','ref_epoch','duplicate','pmra','pmde','pmra_error','pmde_error','phot_ks_n_epochs']
GAIA=['source_id','ra','dec','ref_epoch','pmra','pmdec']
LC=['sourceid','mjdobs','emag','filter','phot_flag','ambiguous_match']
def prop(ra,dec,pmra,pmdec,ref,target):
    vals=list(map(c.fl,(ra,dec,pmra,pmdec,ref,target)))
    if not c.valid(*vals) or math.hypot(vals[2],vals[3])>50:return None
    ra,dec,pr,pd,ref,target=vals;d=target-ref
    return ((ra+pr*d/(3600000*math.cos(math.radians(dec))))%360,dec+pd*d/3600000)
def dist(a,b):return p.ssep(*a,*b)*3600
def virac_tap(query):return c.url(c.ESO,REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=query)
def request_retry(raw,key,url,fields):
    r,s=c.get_csv(raw,key,url,fields)
    if s!='OK':r,s=c.get_csv(raw,key+'_retry',url,fields)
    return r,s
def gaia_query(raw,key,q,fields):
    r,s=raw.rows(key,q,fields)
    if s!='OK':r,s=raw.async_rows(key+'_async',q,fields)
    return r,s
def parse_count(value):
    count=Decimal(value)
    if not count.is_finite() or count<0 or count!=count.to_integral_value():
        raise ValueError('count must be a finite nonnegative integer')
    return int(count)
def get_parent(raw):
    ra,dec=B
    w=f"duplicate=0 AND phot_ks_n_epochs>=100 AND pmra IS NOT NULL AND pmde IS NOT NULL AND pmra*pmra+pmde*pmde<=2500 AND 1=CONTAINS(POINT('ICRS',ra,de),CIRCLE('ICRS',{ra},{dec},0.05))"
    q="SELECT TOP 50 "+','.join(SRC)+" FROM safcat.VVVX_VIRAC_V2_SOURCES WHERE "+w+" ORDER BY phot_ks_n_epochs DESC,sourceid ASC"
    cq="SELECT COUNT(*) AS n FROM safcat.VVVX_VIRAC_V2_SOURCES WHERE "+w
    with ThreadPoolExecutor(2) as ex:
        f=ex.submit(request_retry,raw,'virac_parent',virac_tap(q),SRC)
        g=ex.submit(request_retry,raw,'virac_count',virac_tap(cq),['n'])
        rows,s=f.result();cr,cs=g.result()
    try:
        assert s==cs=='OK' and len(cr)==1
        n=parse_count(cr[0]['n']);assert len(rows)==min(n,50)
        assert len({x['sourceid'] for x in rows})==len(rows)
        assert all(x['sourceid'].isdigit() and int(x['phot_ks_n_epochs'])>=100 and c.fl(x['duplicate'])==0 and dist((float(x['ra']),float(x['de'])),B)<=180.00001 and prop(x['ra'],x['de'],x['pmra'],x['pmde'],x['ref_epoch'],2017.5) is not None for x in rows)
        rank=[(-int(x['phot_ks_n_epochs']),int(x['sourceid'])) for x in rows]
        assert rank==sorted(rank)
        return rows,n,'OK'
    except Exception as e:return rows,None,'INCOMPLETE: '+s+' / '+cs+' / '+str(e)
def crossmatch(v,gaia,excluded):
    target=(float(v['ra']),float(v['de']));ref=v['ref_epoch']
    near=[]
    for g in gaia:
        xy=prop(g['ra'],g['dec'],g['pmra'],g['pmdec'],g['ref_epoch'],ref)
        # Unknown motion cannot create a positive match; check static position as conservative ambiguity.
        if xy is None:
            xy=(float(g['ra']),float(g['dec']))
            d=dist(target,xy)
            if d<=2:near.append((d,g,False))
            continue
        d=dist(target,xy)
        if d<=2:near.append((d,g,True))
    near.sort(key=lambda x:(x[0],int(x[1]['source_id'])))
    if not near:return None,'NO_G_RANGE_MATCH',near
    if len(near)!=1 or near[0][0]>1 or not near[0][2]:return None,'AMBIGUOUS_OR_MOTION',near
    g=near[0][1]
    if g['source_id'] in excluded:return None,'HISTORICAL_OR_PHASE25_EXCLUDED',near
    if (g['has_epoch_astrometry'],g['has_epoch_photometry'])!=('True','True'):return None,'EPOCH_FLAGS_NOT_POSITIVE',near
    return g,'PROVISIONAL_MATCH',near
def verify_identity(raw,v,g):
    sid=g['source_id'];vid=v['sourceid']
    expected=prop(v['ra'],v['de'],v['pmra'],v['pmde'],v['ref_epoch'],g['ref_epoch'])
    if expected is None:return 'MOTION_UNCERTAIN'
    ra,dec=expected
    q=f"SELECT TOP 101 {','.join(GAIA)} FROM gaiadr4.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.10f},{dec:.10f},{2/3600:.12f})) ORDER BY source_id"
    gr,gs=gaia_query(raw,vid+'_gaia_neighbors',q,GAIA)
    # Query all Gaia sources, not just G-selected subset.
    if gs!='OK' or len(gr)>=101:return 'GAIA_NEIGHBORS_ACCESS_UNCERTAIN'
    if len(gr)!=1 or gr[0]['source_id']!=sid or dist((float(gr[0]['ra']),float(gr[0]['dec'])),expected)>1:return 'GAIA_NEIGHBORS_AMBIGUOUS'
    xy=prop(g['ra'],g['dec'],g['pmra'],g['pmdec'],g['ref_epoch'],v['ref_epoch'])
    if xy is None:return 'MOTION_UNCERTAIN'
    ra,dec=xy
    q=f"SELECT TOP 101 {','.join(SRC)} FROM safcat.VVVX_VIRAC_V2_SOURCES WHERE 1=CONTAINS(POINT('ICRS',ra,de),CIRCLE('ICRS',{ra:.10f},{dec:.10f},{2/3600:.12f})) ORDER BY sourceid"
    vr,vs=request_retry(raw,vid+'_virac_neighbors',virac_tap(q),SRC)
    if vs!='OK' or len(vr)>=101:return 'VIRAC_NEIGHBORS_ACCESS_UNCERTAIN'
    if len(vr)!=1 or vr[0]['sourceid']!=vid or dist((float(vr[0]['ra']),float(vr[0]['de'])),xy)>1:return 'VIRAC_NEIGHBORS_AMBIGUOUS'
    return 'UNIQUE_POSITIONAL'
def run_pre(p25,out,offline=False):
    out.mkdir(parents=True,exist_ok=True);raw=p.Raw(out/'raw',offline)
    with zipfile.ZipFile(p25/'metadata_tables.zip') as z:
        import io
        gaia=[r for r in csv.DictReader(io.StringIO(z.read('parent_all.csv').decode('utf-8'))) if r['field']=='B']
    assert len(gaia)==3709
    excluded={r['source_id'] for r in csv.DictReader((p25/'historical_ids.csv').open())}|{r['source_id'] for r in csv.DictReader((p25/'enrolled.csv').open())}
    assert len(excluded)==3587
    rows,n,status=get_parent(raw)
    summary={'data_domain':'REAL_SKY_CADENCE_ONLY_NO_SIGNAL_VALUES','parent_count':n,'top50_rows':len(rows),'parent_status':status,'gaia_parent':len(gaia),'excluded_ids':len(excluded)}
    fields=['rank']+SRC+['local_match_status','gaia_source_id','gaia_g','gaia_neighbors_precheck','local_sep_arcsec','archive_role']
    ds=[];candidates=[];seen=set()
    if status=='OK':
        for i,v in enumerate(rows,1):
            g,st,near=crossmatch(v,gaia,excluded)
            r=dict(rank=i,**v,local_match_status=st,gaia_source_id=g['source_id'] if g else '',gaia_g=g['phot_g_mean_mag'] if g else '',gaia_neighbors_precheck=len(near),local_sep_arcsec=near[0][0] if near else '',archive_role='NOT_SELECTED')
            if g:
                if g['source_id'] in seen:r['local_match_status']='DUPLICATE_GAIA_MAPPING'
                else:
                    seen.add(g['source_id'])
                    if len(candidates)<20:r['archive_role']='IR_CADENCE_WITNESS';candidates.append((r,v,g))
                    else:r['archive_role']='UNTOUCHED_METADATA_RESERVE'
            ds.append(r)
    p.csv_write(out/'virac_parent_selection.csv',ds,fields)
    def work(it):
        r,v,g=it;vid=v['sourceid'];sid=g['source_id']
        s={'rank':r['rank'],'virac_sourceid':vid,'gaia_source_id':sid,'ks_catalog_epochs':v['phot_ks_n_epochs'],'status':'NOT_TESTED','identity_status':'NOT_TESTED','clean_ks_epochs':0,'clean_ks_nights':0,'ir_rich_windows':0}
        q=f'SELECT TOP 5000 * FROM safcat.VVVX_VIRAC_V2_LC WHERE sourceid={vid} ORDER BY mjdobs,catid'
        lc,st=request_retry(raw,vid+'_virac_lc',virac_tap(q),LC)
        windows=[];times=[]
        if st!='OK' or len(lc)>=5000 or any(a['sourceid']!=vid for a in lc):
            s['status']='LC_ACCESS_OR_SCHEMA_UNCERTAIN'
            for t0 in c.CENTERS:
                for te in c.DURATIONS:windows.append(dict(virac_sourceid=vid,gaia_source_id=sid,t0_tcb=t0,tE_days=te,independent_rich=None))
        else:
            times=[c.fl(x['mjdobs']) for x in lc if x['filter']=='Ks' and c.fl(x['phot_flag'])==0 and c.fl(x['ambiguous_match'])==0 and c.valid(c.fl(x['mjdobs'])) and c.pos(c.fl(x['emag']))]
            s.update(status='LC_OK',clean_ks_epochs=len(times),clean_ks_nights=c.n_days(times))
            for t0 in c.CENTERS:
                for te in c.DURATIONS:windows.append(dict(virac_sourceid=vid,gaia_source_id=sid,t0_tcb=t0,tE_days=te,**c.independent_window(times,t0,te)))
            s['ir_rich_windows']=sum(x['independent_rich'] for x in windows)
            if s['ir_rich_windows']:s['identity_status']=verify_identity(raw,v,g)
            else:s['identity_status']='NOT_TESTED_IR_COVERAGE_FAIL'
        print(vid,sid,s['status'],s['clean_ks_nights'],s['ir_rich_windows'],s['identity_status'],flush=True)
        return s,windows,[{'virac_sourceid':vid,'mjd':t} for t in times]
    with ThreadPoolExecutor(4) as ex:result=list(ex.map(work,candidates))
    ss=[x[0] for x in result];ww=[y for x in result for y in x[1]];tt=[y for x in result for y in x[2]]
    p.csv_write(out/'ir_sources.csv',ss,list(dict.fromkeys(k for x in ss for k in x)) or ['virac_sourceid'])
    p.csv_write(out/'ir_windows.csv',ww,list(dict.fromkeys(k for x in ww for k in x)) or ['virac_sourceid'])
    p.csv_write(out/'ir_times.csv',tt,['virac_sourceid','mjd'])
    rich_ids={s['virac_sourceid'] for s in ss if s['identity_status']=='UNIQUE_POSITIONAL'}
    lock=[r for r in ww if r['virac_sourceid'] in rich_ids and r['independent_rich'] is True]
    p.csv_write(out/'gaia_proposed_lock.csv',lock,list(dict.fromkeys(k for r in lock for k in r)) or ['virac_sourceid','gaia_source_id','t0_tcb','tE_days','independent_rich'])
    from collections import Counter
    summary.update(local_match_dispositions=dict(Counter(r['local_match_status'] for r in ds)),ir_witnesses=len(ss),ir_access_complete=sum(r['status']=='LC_OK' for r in ss),ir_tested_windows=sum(w['independent_rich'] is not None for w in ww),ir_rich_sources=sum(r['ir_rich_windows']>0 for r in ss),ir_rich_windows=sum(r['ir_rich_windows'] for r in ss),unique_positional_sources=len(rich_ids),proposed_gaia_windows=len(lock),gaia_epoch_access='NOT_RUN_UNTIL_GITHUB_LOCK')
    (out/'pre_summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--p25',type=pathlib.Path,required=True);ap.add_argument('--out',type=pathlib.Path,required=True);ap.add_argument('--offline',action='store_true');a=ap.parse_args();run_pre(a.p25,a.out,a.offline)
