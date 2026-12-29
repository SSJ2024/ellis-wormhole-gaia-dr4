"""Phase 25 signal-blind cadence pilot. No light/centroid/residual values used."""
import argparse,csv,hashlib,json,math,pathlib,statistics,urllib.parse
from concurrent.futures import ThreadPoolExecutor
import phase25_metadata as p
DAY_NS=86400e9
GAIA_DATA='https://gea.esac.esa.int/data-server/data'
ZTF='https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves'
ESO='https://archive.eso.org/tap_cat/sync'
CENTERS=list(range(2000,3401,200));DURATIONS=[30,60,120]
AA=['source_id','transit_id','obs_time_tcb','obs_time_bary_corr','scan_pos_angle','centroid_pos_error_al','ccd_proc_flags','used_by_agis_al','transit_proc_flags','multipeak','blended','agis_source_excess_noise']
PP=['source_id','transit_id','g_obs_time','g_flux_error','g_n_obs']
def fl(x):
    try:return float(x)
    except (ValueError,TypeError):return math.nan
def arr(x):return [fl(z.strip()) for z in x.strip('()[]').split(',')]
def valid(*x):return all(math.isfinite(z) for z in x)
def pos(x):return valid(x) and x>0
def url(base,**args):return base+'?'+urllib.parse.urlencode(args)
def get_csv(raw,key,u,fields):
    b,r=raw.get(key,u)
    try:
        if r['http']!=200 or r.get('error'):raise ValueError(r.get('error','HTTP error'))
        return p.csv_rows(b,fields),'OK'
    except Exception as e:return [],'ACCESS_OR_SCHEMA_ERROR: '+str(e)
def gaia_url(sid,typ):return url(GAIA_DATA,ID=sid,RELEASE='Gaia DR4',FORMAT='CSV',DATA_STRUCTURE='DATAMODEL_GAIA',RETRIEVAL_TYPE=typ)
def gaia_transits(a,g,sid):
    if not a or not g:raise ValueError('empty epoch response')
    for table in [a,g]:
        if any(x['source_id']!=sid for x in table) or len({x['transit_id'] for x in table})!=len(table):raise ValueError('mixed IDs or duplicates')
    al={}
    for r in a:
        try:
            tf=int(r['transit_proc_flags'])&65535;corr=fl(r['obs_time_bary_corr']);en=fl(r['agis_source_excess_noise'])
            if tf&32768 or ((tf>>4)&7)==0 or p.boolean(r['multipeak']) or p.boolean(r['blended']) or not valid(corr,en) or en<0:continue
            t=arr(r['obs_time_tcb']);phi=arr(r['scan_pos_angle']);sig=arr(r['centroid_pos_error_al']);flags=arr(r['ccd_proc_flags'])
            if not len(t)==len(phi)==len(sig)==len(flags)==10:continue
            selected=[]
            for i in range(1,10):
                if not valid(t[i],phi[i],sig[i],flags[i]) or sig[i]<=0:continue
                c=int(flags[i])&65535
                if (c&15) not in (0,4,9) or c&(32|1024):continue
                selected.append(((t[i]+corr)/DAY_NS,math.radians(phi[i]),1/sig[i]**2))
            if not selected:continue
            wt=sum(x[2] for x in selected);tbar=sum(x[0]*x[2] for x in selected)/wt
            ang=math.degrees(math.atan2(sum(math.sin(x[1])*x[2] for x in selected),sum(math.cos(x[1])*x[2] for x in selected)))%180
            al[r['transit_id']]=(tbar,ang,math.sqrt(1/wt+en**2),len(selected),en)
        except (ValueError,TypeError,KeyError,OverflowError):continue
    gp={}
    for r in g:
        t,err,n=map(fl,(r['g_obs_time'],r['g_flux_error'],r['g_n_obs']))
        if valid(t,err,n) and err>0 and n>0:gp[r['transit_id']]=(t,err,int(n))
    # Matched IDs and 90-second consistency, conservatively assess paired clean observations.
    rows=[]
    for k,(t,ang,sig,n,en) in al.items():
        if k not in gp or abs(t-gp[k][0])*86400>=90:continue
        gt,ge,gn=gp[k]
        rows.append(dict(source_id=sid,transit_id=k,al_tcb_day=t,scan_axial_deg=ang,al_sigma_mas=sig,n_ccd=n,excess_noise_mas=en,g_tcb_day=gt,g_flux_error=ge,g_n_obs=gn))
    return sorted(rows,key=lambda r:(r['al_tcb_day'],int(r['transit_id']))),len(al),len(gp)
def n_days(xs):return len({math.floor(x) for x in xs})
def angle_separation(a,b):
    d=abs(a-b)%180;return min(d,180-d)
def g_window(rows,t0,te):
    al=[r for r in rows if abs(r['al_tcb_day']-t0)<=te]
    gt=[r['g_tcb_day'] for r in rows];inside=[t for t in gt if abs(t-t0)<=te]
    # Different days and axial projected scan angle separation.
    scan=any(math.floor(a['al_tcb_day'])!=math.floor(b['al_tcb_day']) and angle_separation(a['scan_axial_deg'],b['scan_axial_deg'])>=30 for i,a in enumerate(al) for b in al[i+1:])
    d=dict(al_inside=n_days([r['al_tcb_day'] for r in al]),al_before=n_days([r['al_tcb_day'] for r in al if r['al_tcb_day']<t0]),al_after=n_days([r['al_tcb_day'] for r in al if r['al_tcb_day']>t0]),al_outside=n_days([r['al_tcb_day'] for r in rows if abs(r['al_tcb_day']-t0)>te]),al_scan_diverse=scan,al_median_sigma_mas=statistics.median([r['al_sigma_mas'] for r in al]) if al else '',g_inside=n_days(inside),g_before=n_days([t for t in inside if t<t0]),g_after=n_days([t for t in inside if t>t0]),g_outside=n_days([t for t in gt if abs(t-t0)>te]))
    d['gaia_rich']=d['al_inside']>=6 and d['al_before']>=2 and d['al_after']>=2 and d['al_outside']>=10 and scan and d['al_median_sigma_mas']!='' and d['al_median_sigma_mas']<=1 and d['g_inside']>=6 and d['g_before']>=2 and d['g_after']>=2 and d['g_outside']>=10
    return d
def independent_window(times,t0,te):
    mid=t0+55197;lo=mid-te;hi=mid+te
    inside=[x for x in times if lo+1<=x<=hi-1]
    d={'inside_nights':n_days(inside),'before_nights':n_days([x for x in inside if x<mid-1]),'after_nights':n_days([x for x in inside if x>mid+1]),'outside_nights':n_days([x for x in times if x<lo or x>hi])}
    d['independent_rich']=d['inside_nights']>=12 and d['before_nights']>=3 and d['after_nights']>=3 and d['outside_nights']>=10
    return d
def independent(raw,r):
    sid=r['source_id'];ra,dec=float(r['ra']),float(r['dec']);pmra,pmdec=fl(r.get('pmra')),fl(r.get('pmdec'))
    highpm=not valid(pmra,pmdec) or math.hypot(pmra,pmdec)>50
    zf=['oid','mjd','magerr','catflags','filtercode','ra','dec']
    vf=['sourceid','ra','de','duplicate','pmra','pmde','ref_epoch']
    zz=[];vv=[];series=[];status=[]
    for radius in [1,2]:
        zz.append(get_csv(raw,f'{sid}_ztf_{radius}as',url(ZTF,POS=f'CIRCLE {ra:.10f} {dec:.10f} {radius/3600:.12f}',FORMAT='csv'),zf))
        q=f"SELECT TOP 100 sourceid,ra,de,ref_epoch,duplicate,pmra,pmde,pmra_error,pmde_error,phot_ks_n_epochs FROM safcat.VVVX_VIRAC_V2_SOURCES WHERE 1=CONTAINS(POINT('ICRS',ra,de),CIRCLE('ICRS',{ra:.10f},{dec:.10f},{radius/3600:.12f})) ORDER BY sourceid"
        vv.append(get_csv(raw,f'{sid}_virac_{radius}as',url(ESO,REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),vf))
    z1,s1=zz[0];z2,s2=zz[1]
    bands=sorted({'zg','zr','zi'}|{x['filtercode'] for x in z1+z2})
    for band in bands:
        a=[x for x in z1 if x['filtercode']==band];b=[x for x in z2 if x['filtercode']==band]
        o1={x['oid'] for x in a};o2={x['oid'] for x in b}
        state='';times=[]
        if s1!='OK' or s2!='OK':state='ACCESS_UNAVAILABLE'
        elif not o1 and not o2:state='NO_MATCH_REPORTED'
        elif len(o1)!=1 or o1!=o2 or '' in o1 or highpm:state='AMBIGUOUS_IDENTITY'
        else:
            rmed=statistics.median([fl(x['ra']) for x in b]);dmed=statistics.median([fl(x['dec']) for x in b])
            if not valid(rmed,dmed) or p.ssep(ra,dec,rmed,dmed)>1/3600:state='AMBIGUOUS_IDENTITY'
            else:
                state='POSITIONAL_MATCH';times=[fl(x['mjd']) for x in b if fl(x['catflags'])==0 and valid(fl(x['mjd'])) and pos(fl(x['magerr']))]
        status.append(dict(source_id=sid,survey='ZTF',band=band,status=state,ids_1as=';'.join(sorted(o1)),ids_2as=';'.join(sorted(o2)),raw_rows=len(b),clean_times=len(times)))
        if state=='POSITIONAL_MATCH':series.append(('ZTF',band,times))
    v1,s1=vv[0];v2,s2=vv[1];o1={x['sourceid'] for x in v1};o2={x['sourceid'] for x in v2}
    state=''
    if s1!='OK' or s2!='OK':state='ACCESS_UNAVAILABLE'
    elif not o1 and not o2:state='NO_MATCH_REPORTED'
    elif len(o1)!=1 or o1!=o2 or highpm or len(v2)>=100:state='AMBIGUOUS_IDENTITY'
    else:
        x=v1[0];a,b=fl(x['ra']),fl(x['de']);vp,vq=fl(x['pmra']),fl(x['pmde'])
        if not valid(a,b,vp,vq) or math.hypot(vp,vq)>50 or fl(x['duplicate'])!=0 or p.ssep(ra,dec,a,b)>1/3600:state='AMBIGUOUS_IDENTITY'
        else:
            oid=x['sourceid']
            if not oid.isdigit():state='AMBIGUOUS_IDENTITY'
            else:
                q=f'SELECT TOP 5000 * FROM safcat.VVVX_VIRAC_V2_LC WHERE sourceid={oid} ORDER BY mjdobs,catid'
                lc,st=get_csv(raw,f'{sid}_virac_lc_{oid}',url(ESO,REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=q),['sourceid','mjdobs','emag','filter','phot_flag','ambiguous_match'])
                if st!='OK' or len(lc)>=5000:state='ACCESS_UNAVAILABLE_OR_CAPPED'
                elif not lc:state='EMPTY_LC'
                else:
                    for band in sorted({z['filter'] for z in lc}):
                        rr=[z for z in lc if z['filter']==band and z['sourceid']==oid]
                        times=[fl(z['mjdobs']) for z in rr if fl(z['phot_flag'])==0 and fl(z['ambiguous_match'])==0 and valid(fl(z['mjdobs'])) and pos(fl(z['emag']))]
                        status.append(dict(source_id=sid,survey='VIRAC2',band=band,status='POSITIONAL_MATCH',ids_1as=oid,ids_2as=oid,raw_rows=len(rr),clean_times=len(times)))
                        series.append(('VIRAC2',band,times))
    if state:status.append(dict(source_id=sid,survey='VIRAC2',band='',status=state,ids_1as=';'.join(sorted(o1)),ids_2as=';'.join(sorted(o2)),raw_rows=0,clean_times=0))
    return status,series
def run(enroll,out,offline=False,limit=None):
    out.mkdir(parents=True,exist_ok=True);raw=p.Raw(out/'raw',offline)
    ids=list(csv.DictReader(enroll.open()))
    witnesses=[r for r in ids if r['pilot_role']=='CADENCE_WITNESS']
    assert len(witnesses)<=20 and all(r['historical_excluded']=='False' for r in witnesses)
    def work(r):
        sid=r['source_id'];field=r['field'];s=dict(source_id=sid,field=field,g_mean=r['phot_g_mean_mag'],gaia_status='NOT_TESTED',gaia_raw_al=0,gaia_raw_g=0,paired_transits=0,gaia_rich_windows=0,joint_rich_windows=0,independent_status='NOT_TESTED')
        a,sa=get_csv(raw,sid+'_gaia_al',gaia_url(sid,'EPOCH_ASTROMETRY'),AA);g,sg=get_csv(raw,sid+'_gaia_g',gaia_url(sid,'EPOCH_PHOTOMETRY'),PP)
        s.update(gaia_raw_al=len(a),gaia_raw_g=len(g),gaia_al_status=sa,gaia_g_status=sg)
        rows=[];allwin=[];bw=[];stat=[];series=[]
        try:
            if sa!='OK' or sg!='OK':raise ValueError('archive access')
            rows,na,ng=gaia_transits(a,g,sid);s.update(gaia_status='OK',paired_transits=len(rows),al_clean_transits=na,g_clean_transits=ng)
        except Exception as e:s['gaia_status']='ACCESS_OR_SCHEMA_INCOMPLETE: '+str(e)
        for t0 in CENTERS:
            for te in DURATIONS:
                d=dict(source_id=sid,field=field,t0_tcb=t0,tE_days=te)
                d.update(g_window(rows,t0,te) if s['gaia_status']=='OK' else {'gaia_rich':None})
                allwin.append(d)
        rich=sum(x['gaia_rich'] is True for x in allwin);s['gaia_rich_windows']=rich
        if rich:
            stat,series=independent(raw,r)
            s['independent_status']='ATTEMPTED'
        elif s['gaia_status']=='OK':s['independent_status']='NOT_TESTED_GAIA_COVERAGE_FAIL'
        else:s['independent_status']='NOT_TESTED_GAIA_ACCESS_UNCERTAIN'
        for d in allwin:
            iw=[]
            for surv,band,times in series:
                row=dict(source_id=sid,field=field,survey=surv,band=band,t0_tcb=d['t0_tcb'],tE_days=d['tE_days'])
                row.update(independent_window(times,d['t0_tcb'],d['tE_days']));bw.append(row);iw.append(row['independent_rich'])
            d['independent_rich']=any(iw) if rich else None
            d['joint_rich']=bool(d['gaia_rich'] and any(iw)) if s['gaia_status']=='OK' else None
        s['joint_rich_windows']=sum(x['joint_rich'] is True for x in allwin)
        print(sid,field,s['gaia_status'],s['paired_transits'],rich,s['independent_status'],s['joint_rich_windows'],flush=True)
        ground=[dict(source_id=sid,survey=surv,band=band,mjd=t) for surv,band,ts in series for t in ts]
        return s,rows,allwin,stat,bw,ground
    if limit is not None:witnesses=witnesses[:limit]
    with ThreadPoolExecutor(max_workers=4) as ex:results=list(ex.map(work,witnesses))
    for idx,name in enumerate(['cadence_sources','gaia_transits','windows','independent_sources','independent_windows','independent_times']):
        rs=[s[0] for s in results] if idx==0 else [x for s in results for x in s[idx]]
        cols=list(dict.fromkeys(k for x in rs for k in x)) or ['source_id']
        p.csv_write(out/(name+'.csv'),rs,cols)
    print('witnesses processed',len(results),'gaia rich',sum(s[0]['gaia_rich_windows']>0 for s in results),'joint rich',sum(s[0]['joint_rich_windows']>0 for s in results),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--enroll',type=pathlib.Path,required=True);ap.add_argument('--out',type=pathlib.Path,required=True);ap.add_argument('--offline',action='store_true');ap.add_argument('--limit',type=int);a=ap.parse_args();run(a.enroll,a.out,a.offline,a.limit)
