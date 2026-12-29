"""Frozen Phase 24 archival COVERAGE only. Never score a wormhole."""
import argparse, csv, datetime, hashlib, io, json, math, pathlib, statistics, time
import urllib.parse, urllib.request, urllib.error
from concurrent.futures import ThreadPoolExecutor

ESO = 'https://archive.eso.org/tap_cat/sync'
GAIA = 'https://gea.esac.esa.int/tap-server/tap/sync'
ZTF = 'https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves'

def url(base, **params):
    return base+'?'+urllib.parse.urlencode(params)

def tap(base, query):
    return url(base, REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=query)

def read_csv(blob, required):
    rd=csv.DictReader(io.StringIO(blob.decode('utf-8-sig')))
    if rd.fieldnames is None or not set(required).issubset(rd.fieldnames):
        raise ValueError('missing expected CSV columns')
    return list(rd)

def fl(v):
    try: return float(v)
    except (TypeError, ValueError): return math.nan

def separation(ra, dec, ra2, dec2):
    if not all(math.isfinite(x) for x in (ra,dec,ra2,dec2)): return math.inf
    a,b,c,d=map(math.radians,(ra,dec,ra2,dec2))
    h=math.sin((b-d)/2)**2+math.cos(b)*math.cos(d)*math.sin((a-c)/2)**2
    return math.degrees(2*math.asin(min(1, math.sqrt(max(0,h)))))*3600

def counts(rows, t0, te, timekey, magerr, qual):
    good=[fl(r[timekey]) for r in rows if qual(r) and all(math.isfinite(fl(r[k])) for k in (timekey,'mag',magerr)) and fl(r[magerr])>0]
    lo, hi=t0-te,t0+te
    inside=[x for x in good if lo+1<=x<=hi-1]
    nights=lambda xs:len(set(map(math.floor,xs)))
    d={'raw_epochs':len(rows),'clean_epochs':len(good),'clean_nights':nights(good),
       'inside_nights':nights(inside),'before_nights':nights([x for x in inside if x<t0-1]),
       'after_nights':nights([x for x in inside if x>t0+1]),
       'outside_nights':nights([x for x in good if x<lo or x>hi]),
       'first_mjd':min(good,default=''),'last_mjd':max(good,default='')}
    d['coverage_rule_met']=d['inside_nights']>=12 and d['before_nights']>=3 and d['after_nights']>=3 and d['outside_nights']>=10
    return d

def write_csv(path, rows):
    keys=list(dict.fromkeys(k for r in rows for k in r))
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=keys); w.writeheader(); w.writerows(rows)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument('--queue',type=pathlib.Path,default=pathlib.Path('03_validation/phase23/results/real_followup_queue_full_scores.csv'))
    ap.add_argument('--out',type=pathlib.Path,default=pathlib.Path('03_validation/phase24/results'))
    ap.add_argument('--offline',action='store_true',help='recompute using archived responses; no network')
    a=ap.parse_args()
    raw=a.out/'raw'; raw.mkdir(parents=True,exist_ok=True)
    rows=sorted(list(csv.DictReader(a.queue.open())),key=lambda r:int(r['phase23_priority']))
    assert len(rows)==20 and len({r['source_id'] for r in rows})==20
    def fetch(key, u, required):
        p=raw/(key+'.csv'); r=raw/(key+'.json')
        if a.offline or (p.exists() and r.exists()):
            rec=json.loads(r.read_text()); blob=p.read_bytes()
            assert rec['url']==u and hashlib.sha256(blob).hexdigest()==rec['sha256'],key
        else:
            rec={'url':u,'time_utc':datetime.datetime.now(datetime.timezone.utc).isoformat()}
            try:
                req=urllib.request.Request(u,headers={'User-Agent':'Ellis-project-phase24/1.0 (bounded public scientific coverage audit)'})
                with urllib.request.urlopen(req,timeout=40) as f:
                    blob=f.read(10_000_001); rec.update(http=f.status,content_type=f.headers.get('Content-Type',''))
                if len(blob)>10_000_000: rec['error']='response exceeds cap'
            except urllib.error.HTTPError as e:
                blob=e.read(1_000_000); rec.update(http=e.code,error=str(e))
            except Exception as e:
                blob=b''; rec.update(http=None,error=repr(e))
            rec['sha256']=hashlib.sha256(blob).hexdigest();rec['bytes']=len(blob)
            p.write_bytes(blob); r.write_text(json.dumps(rec,indent=2)+'\n')
            time.sleep(.1)
        try:
            if rec.get('http')!=200 or 'error' in rec: raise ValueError(rec.get('error','HTTP failure'))
            return read_csv(blob,required),'OK'
        except Exception as e: return [],'ACCESS_UNAVAILABLE: '+str(e)
    # Fixed queue's Gaia proper motions are positional identity metadata, not scoring.
    ids=','.join(x['source_id'] for x in rows)
    gm,gs=fetch('gaia_queue_pm',tap(GAIA,'SELECT source_id,ra,dec,ref_epoch,pmra,pmdec FROM gaiadr4.gaia_source WHERE source_id IN ('+ids+')'),['source_id','pmra','pmdec'])
    gp={x['source_id']:x for x in gm}
    def worker(item):
        rank=int(item['phase23_priority']); k=f'{rank:02d}'
        ra,dec=fl(item['ra']),fl(item['dec']); t0=fl(item['ellis_t0'])+55197; te=fl(item['ellis_tE'])
        pm=gp.get(item['source_id'],{})
        highpm=not all(math.isfinite(fl(pm.get(x))) for x in ('pmra','pmdec')) or math.hypot(fl(pm.get('pmra')),fl(pm.get('pmdec')))>50
        common={'priority':rank,'source_id':item['source_id'],'event':item['event'],'kmt_event':item['kmt_event'],'ra':ra,'dec':dec,'reject_stage':item['reject_stage'],'t0_mjd_approx':t0,'tE_days':te,'full_start_mjd':t0-te,'full_end_mjd':t0+te,'gaia_pm_status':gs,'gaia_pm_unknown_or_high':highpm}
        output=[]; summary=dict(common)
        zs=[]; vs=[]
        for radius in (1,2):
            z=fetch(f'{k}_ztf_{radius}as',url(ZTF,POS=f'CIRCLE {ra:.10f} {dec:.10f} {radius/3600:.12f}',FORMAT='csv'),['oid','mjd','mag','magerr','catflags','filtercode','ra','dec'])
            zs.append(z)
            q=f"SELECT TOP 100 sourceid,ra,de,ref_epoch,duplicate,pmra,pmde,pmra_error,pmde_error,phot_ks_mean_mag,phot_ks_n_epochs FROM safcat.VVVX_VIRAC_V2_SOURCES WHERE 1=CONTAINS(POINT('ICRS',ra,de),CIRCLE('ICRS',{ra:.10f},{dec:.10f},{radius/3600:.12f})) ORDER BY sourceid"
            v=fetch(f'{k}_virac_{radius}as',tap(ESO,q),['sourceid','ra','de','duplicate','pmra','pmde'])
            vs.append(v)
        z1,s1=zs[0];z2,s2=zs[1]
        summary.update(ztf_1as_status=s1,ztf_2as_status=s2,ztf_1as_rows=len(z1),ztf_2as_rows=len(z2))
        zb=[]
        for band in sorted(set(['zg','zr','zi'])|{r['filtercode'] for r in z1+z2}):
            r1=[r for r in z1 if r['filtercode']==band];r2=[r for r in z2 if r['filtercode']==band]
            o1={r['oid'] for r in r1};o2={r['oid'] for r in r2}
            zrow=dict(common,survey='ZTF',band=band,ids_1as=';'.join(sorted(o1)),ids_2as=';'.join(sorted(o2)))
            if s1!='OK' or s2!='OK': state='ACCESS_UNAVAILABLE'
            elif not o1 and not o2: state='NO_MATCH_REPORTED'
            elif len(o1)!=1 or o1!=o2 or '' in o1: state='AMBIGUOUS_IDENTITY'
            else:
                rr=[r for r in r2 if r['oid'] in o1]
                dra=statistics.median([fl(r['ra']) for r in rr]); ddec=statistics.median([fl(r['dec']) for r in rr])
                off=separation(ra,dec,dra,ddec); zrow['median_position_offset_arcsec']=off
                zrow.update(counts(rr,t0,te,'mjd','magerr',lambda r:fl(r['catflags'])==0))
                if highpm or off>1: state='AMBIGUOUS_IDENTITY'
                elif zrow['coverage_rule_met']: state='INDEPENDENT_PHOTOMETRY_ELIGIBLE_POSITIONAL'
                else: state='INSUFFICIENT_COVERAGE'
            zrow['status']=state; zb.append(state);output.append(zrow)
        summary['ztf_band_states']=';'.join(zb)
        v1,s1=vs[0];v2,s2=vs[1]
        o1={r['sourceid'] for r in v1};o2={r['sourceid'] for r in v2}
        summary.update(virac_1as_status=s1,virac_2as_status=s2,virac_1as_ids=';'.join(sorted(o1)),virac_2as_ids=';'.join(sorted(o2)),virac_1as_count=len(o1),virac_2as_count=len(o2))
        if s1!='OK' or s2!='OK': vstate='ACCESS_UNAVAILABLE'
        elif not o1 and not o2: vstate='NO_MATCH_REPORTED'
        elif len(o1)!=1 or o1!=o2 or '' in o1 or len(v2)>=100: vstate='AMBIGUOUS_IDENTITY'
        else:
            source=v1[0]; oid=source['sourceid']; off=separation(ra,dec,fl(source['ra']),fl(source['de']))
            provisional=highpm or not all(math.isfinite(fl(source.get(x))) for x in ('pmra','pmde')) or math.hypot(fl(source.get('pmra')),fl(source.get('pmde')))>50 or off>1 or fl(source['duplicate'])!=0
            if not oid.isdigit() or fl(source['duplicate'])!=0: vstate='AMBIGUOUS_IDENTITY'
            else:
                q=f'SELECT TOP 5000 * FROM safcat.VVVX_VIRAC_V2_LC WHERE sourceid={oid} ORDER BY mjdobs,catid'
                lc, st=fetch(f'{k}_virac_lc_{oid}',tap(ESO,q),['sourceid','mjdobs','mag','emag','filter','phot_flag','ambiguous_match'])
                summary['virac_light_curve_status']=st
                bs=[]
                if st!='OK' or len(lc)>=5000: vstate='ACCESS_UNAVAILABLE_OR_CAPPED'
                elif not lc: vstate='INSUFFICIENT_COVERAGE'
                else:
                    for band in sorted({r['filter'] for r in lc}):
                        rr=[r for r in lc if r['filter']==band and r['sourceid']==oid]
                        d=dict(common,survey='VIRAC2',band=band,ids_1as=oid,ids_2as=oid,median_position_offset_arcsec=off)
                        d.update(counts(rr,t0,te,'mjdobs','emag',lambda r:fl(r['phot_flag'])==0 and fl(r['ambiguous_match'])==0))
                        if provisional: state='AMBIGUOUS_IDENTITY'
                        elif d['coverage_rule_met']: state='INDEPENDENT_PHOTOMETRY_ELIGIBLE_POSITIONAL'
                        else: state='INSUFFICIENT_COVERAGE'
                        d['status']=state; output.append(d); bs.append(state)
                    vstate=';'.join(bs)
        summary['virac_band_states']=vstate
        print(rank,item['event'],summary['ztf_band_states'],vstate,flush=True)
        return summary,output
    with ThreadPoolExecutor(max_workers=5) as ex: result=list(ex.map(worker,rows))
    write_csv(a.out/'coverage_sources.csv',[s for s,_ in result])
    write_csv(a.out/'coverage_bands.csv',[r for _,rs in result for r in rs])
    # Gaia prospective metadata-only witnesses (no outcomes, no epoch downloads).
    for label,ra,dec in [('bulge',270,-29),('off_bulge',270,-15)]:
        q=f"SELECT TOP 50 g.source_id,g.ra,g.dec,g.phot_g_mean_mag FROM gaiadr4.gaia_source AS g JOIN gaiadr4.all_source_flags AS f ON g.source_id=f.source_id WHERE f.has_epoch_astrometry='true' AND f.has_epoch_photometry='true' AND g.phot_g_mean_mag BETWEEN 12 AND 18 AND 1=CONTAINS(POINT('ICRS',g.ra,g.dec),CIRCLE('ICRS',{ra},{dec},0.05)) ORDER BY g.source_id"
        cohort, status=fetch('gaia_pilot_'+label,tap(GAIA,q),['source_id','ra','dec','phot_g_mean_mag'])
        print('metadata pilot',label,status,len(cohort),flush=True)
if __name__=='__main__': main()
