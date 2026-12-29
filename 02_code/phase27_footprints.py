"""Phase 27: survey observing metadata, no stellar measurements."""
import argparse,csv,collections,json,math,pathlib
from concurrent.futures import ThreadPoolExecutor
import phase25_metadata as p
import phase25_cadence as c
from phase26_archive_first import parse_count

TABLE='safcat.VVVX_VIRAC_V2_OBS'
BASE="filter='Ks'"
VALID=BASE+" AND tile IS NOT NULL AND mjdobs IS NOT NULL"
MISSING=BASE+" AND (tile IS NULL OR mjdobs IS NULL)"
CENTERS=range(1840,3441,20)
DURATIONS=(30,60,120)
FIELDS=['tile','night','min_mjd','max_mjd','n']

def request(raw,key,q,fields):
    u=c.url(c.ESO,REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=100000,QUERY=q)
    rows,st=c.get_csv(raw,key,u,fields)
    if st!='OK':rows,st=c.get_csv(raw,key+'_retry',u,fields)
    return rows,st

def count(raw,key,where):
    r,s=request(raw,key,f'SELECT COUNT(*) AS n FROM {TABLE} WHERE {where}',['n'])
    try:
        if s!='OK' or len(r)!=1:raise ValueError(s)
        return parse_count(r[0]['n']),'OK'
    except Exception as e:return None,'UNCERTAIN: '+str(e)

def tile_counts(raw):
    q=f'SELECT TOP 100000 tile, COUNT(*) AS n FROM {TABLE} WHERE {VALID} GROUP BY tile ORDER BY tile'
    r,s=request(raw,'tile_counts',q,['tile','n'])
    try:
        if s!='OK' or len(r)>=100000:raise ValueError(s)
        counts={}
        for x in r:
            tile=x['tile'];n=parse_count(x['n'])
            if not tile.strip() or tile in counts or n<=0:raise ValueError('empty/duplicate tile or invalid count')
            counts[tile]=n
        return counts,'OK'
    except Exception as e:return {},'UNCERTAIN: '+str(e)

def night_rows(raw,key,counts):
    where=VALID+" AND tile IN ("+','.join("'"+t.replace("'","''")+"'" for t in counts)+")"
    q=f'SELECT TOP 100000 tile, catid, mjdobs FROM {TABLE} WHERE {where} ORDER BY tile,catid'
    u=c.url(c.ESO,REQUEST='doQuery',LANG='ADQL',FORMAT='csv',MAXREC=100000,QUERY=q)
    errors=[]
    for suffix in ('','_retry'):
        rows,st=c.get_csv(raw,key+suffix,u,['tile','catid','mjdobs'])
        try:
            if st!='OK' or len(rows)>=100000:raise ValueError(st)
            sums=collections.Counter();ids=set();nights={}
            for r in rows:
                tile=r['tile'];oid=parse_count(r['catid']);mjd=float(r['mjdobs'])
                if tile not in counts or oid in ids or not math.isfinite(mjd) or mjd<0:raise ValueError('duplicate/unknown catalog ID or ill-formed time')
                ids.add(oid);sums[tile]+=1;night=math.floor(mjd);k=(tile,night)
                if k not in nights:nights[k]=dict(tile=tile,night=night,min_mjd=mjd,max_mjd=mjd,n=1)
                else:
                    n=nights[k];n['min_mjd']=min(n['min_mjd'],mjd);n['max_mjd']=max(n['max_mjd'],mjd);n['n']+=1
            if dict(sums)!=counts:raise ValueError('observation sums do not reconcile with tile counts')
            return sorted(nights.values(),key=lambda x:(x['tile'],x['night'])),'OK',ids
        except Exception as e:errors.append(str(e))
    return [],'UNCERTAIN: '+'; '.join(errors),set()

def window(rows,t0,te):
    mid=t0+55197;lo=mid-te;hi=mid+te
    inside=[r for r in rows if r['max_mjd']>=lo+1 and r['min_mjd']<=hi-1]
    n=len(inside);be=sum(r['min_mjd']<mid-1 for r in inside);af=sum(r['max_mjd']>mid+1 for r in inside)
    out=sum(r['min_mjd']<lo or r['max_mjd']>hi for r in rows)
    return dict(inside_nights=n,before_nights=be,after_nights=af,outside_nights=out,independent_upper_bound=n>=12 and be>=3 and af>=3 and out>=10)

def run(out,offline=False):
    out.mkdir(parents=True,exist_ok=True);raw=p.Raw(out/'raw',offline)
    with ThreadPoolExecutor(3) as ex:
        f=ex.submit(count,raw,'all_count',BASE)
        g=ex.submit(count,raw,'missing_count',MISSING)
        h=ex.submit(tile_counts,raw)
        total,ts=f.result();missing,ms=g.result();counts,cs=h.result()
    parent_complete=ts==ms==cs=='OK' and total==sum(counts.values())+missing
    rows=[];states={}
    all_ids=set()
    if parent_complete and counts:
        tiles=sorted(counts)
        groups=[{t:counts[t] for t in tiles[i:i+20]} for i in range(0,len(tiles),20)]
        def retrieve(it):
            i,group=it
            result,st,ids=night_rows(raw,f'timestamps_{i:03}',group)
            if st=='OK':return [(group,result,st,ids)]
            return [({t:counts[t]},*night_rows(raw,f'timestamps_{i:03}_tile_{j:02}',{t:counts[t]})) for j,t in enumerate(group)]
        with ThreadPoolExecutor(4) as ex:
            for group_results in ex.map(retrieve,enumerate(groups)):
                for group,result,st,ids in group_results:
                    if all_ids.intersection(ids):raise ValueError('duplicate catalog ID across tile partitions; parent incomplete')
                    all_ids.update(ids);rows.extend(result);states.update({t:st for t in group})
    else:states={t:'PARENT_INCOMPLETE' for t in counts}
    rows=sorted(rows,key=lambda x:(x['tile'],x['night']))
    p.csv_write(out/'tile_nights.csv',rows,FIELDS)
    by=collections.defaultdict(list)
    for r in rows:by[r['tile']].append(r)
    windows=[];tiles=[]
    for t in sorted(counts):
        arr=by[t];state=states[t]
        s=dict(tile=t,raw_ks_records=counts[t],status=state,distinct_nights=len(arr) if state=='OK' else '',eligible_windows='',max_inside_eligible='',max_inside_any='')
        if state=='OK':
            w=[dict(tile=t,t0_tcb=t0,tE_days=te,**window(arr,t0,te)) for t0 in CENTERS for te in DURATIONS]
            eligible=[r for r in w if r['independent_upper_bound']]
            s.update(eligible_windows=len(eligible),max_inside_eligible=max((r['inside_nights'] for r in eligible),default=0),max_inside_any=max(r['inside_nights'] for r in w));windows.extend(w)
        tiles.append(s)
    eligible_tiles=sorted((r for r in tiles if r['status']=='OK' and r['eligible_windows']>0),key=lambda r:(-r['eligible_windows'],-r['max_inside_eligible'],r['tile']))
    nominees={r['tile']:i+1 for i,r in enumerate(eligible_tiles[:3])}
    ranking={r['tile']:i+1 for i,r in enumerate(eligible_tiles)}
    for r in tiles:r.update(eligible_rank=ranking.get(r['tile'],''),nomination_rank=nominees.get(r['tile'],''))
    p.csv_write(out/'tiles.csv',tiles,['tile','raw_ks_records','status','distinct_nights','eligible_windows','max_inside_eligible','max_inside_any','eligible_rank','nomination_rank'])
    p.csv_write(out/'windows.csv',windows,['tile','t0_tcb','tE_days','inside_nights','before_nights','after_nights','outside_nights','independent_upper_bound'])
    p.csv_write(out/'nominated_windows.csv',[r for r in windows if r['tile'] in nominees and r['independent_upper_bound']],['tile','t0_tcb','tE_days','inside_nights','before_nights','after_nights','outside_nights','independent_upper_bound'])
    summary=dict(data_domain='REAL_SKY_SURVEY_SCHEDULE_METADATA_ONLY',all_ks_records=total,missing_tile_or_time=missing,parent_complete=parent_complete,statuses=[ts,ms,cs],tile_count=len(counts),complete_tiles=sum(s=='OK' for s in states.values()),unknown_tiles=sum(s!='OK' for s in states.values()),tile_nights=len(rows),unique_observation_ids=len(all_ids),evaluated_windows=len(windows),eligible_tiles=len(eligible_tiles),eligible_windows=sum(r['independent_upper_bound'] for r in windows),nominated_tiles=list(nominees),real_scoring='NOT_RUN',source_identity_and_gaia_coverage='NOT_RUN')
    (out/'summary.json').write_text(json.dumps(summary,indent=2)+'\n')
    print(json.dumps(summary,indent=2),flush=True)

if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=pathlib.Path,required=True);ap.add_argument('--offline',action='store_true');args=ap.parse_args();run(args.out,args.offline)
