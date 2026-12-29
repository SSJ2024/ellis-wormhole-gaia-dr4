"""Verify absent flag records explicitly, then freeze original first 50 minus exclusions."""
import argparse,csv,json,pathlib
from concurrent.futures import ThreadPoolExecutor
import phase25_metadata as p
def run(out,primary,uws,exclusion,offline=False):
    out.mkdir(parents=True,exist_ok=True);raw=p.Raw(out/'raw',offline)
    ex=json.loads((exclusion/'exclusion_summary.json').read_text())
    excluded={x['source_id'] for x in csv.DictReader((exclusion/'historical_ids.csv').open())}
    pcnt={k:int(p.csv_rows((primary/'raw'/'B_count0.response' if k=='B' else uws/'raw'/'O_count_result.response').read_bytes(),['n'])[0]['n']) for k in p.FIELDS}
    parent={k:p.csv_rows((primary/'raw'/f'{k}_async_result.response').read_bytes(),p.PARENT) for k in p.FIELDS}
    joined={k:p.csv_rows((uws/'raw'/f'{k}_join_result.response').read_bytes(),p.PARENT+p.FLAGS[1:]) for k in p.FIELDS}
    missing={k:{r['source_id'] for r in parent[k]}-{r['source_id'] for r in joined[k]} for k in p.FIELDS}
    ids=sorted(set.union(*missing.values()),key=int)
    q='SELECT source_id,has_epoch_astrometry,has_epoch_photometry FROM gaiadr4.all_source_flags WHERE source_id IN ('+','.join(ids)+') ORDER BY source_id'
    lq='SELECT g.source_id, f.source_id AS flag_id, f.has_epoch_astrometry, f.has_epoch_photometry FROM gaiadr4.gaia_source AS g LEFT JOIN gaiadr4.all_source_flags AS f ON g.source_id=f.source_id WHERE g.source_id IN ('+','.join(ids)+') ORDER BY g.source_id'
    def req(args):
        name,query,fields=args;r,s=raw.rows(name,query,fields)
        if s!='OK':r,s=raw.async_rows(name+'_async',query,fields)
        return r,s
    with ThreadPoolExecutor(2) as exe:
        (flagrows,fs),(leftrows,ls)=list(exe.map(req,[('missing_flags',q,p.FLAGS),('missing_left_join',lq,['source_id','flag_id']+p.FLAGS[1:])]))
    fl={x['source_id']:x for x in flagrows};lf={x['source_id']:x for x in leftrows}
    records_complete=fs==ls=='OK' and len(lf)==len(ids)==len(leftrows) and set(lf)==set(ids) and len(fl)==len(flagrows) and set(fl).issubset(ids)
    ver={}
    for x in ids:
        if not records_complete:ver[x]='UNRESOLVED_REQUEST'
        elif x not in fl and lf[x]['flag_id'].strip()=='' and all(lf[x][k].strip()=='' for k in p.FLAGS[1:]):ver[x]='ABSENT_FLAG_RECORD'
        elif x in fl and lf[x]['flag_id']==x:
            try:
                a=tuple(p.boolean(fl[x][k]) for k in p.FLAGS[1:]);b=tuple(p.boolean(lf[x][k]) for k in p.FLAGS[1:])
                ver[x]='FLAG_RECORD_VERIFIED' if a==b else 'UNRESOLVED_MISMATCH'
            except ValueError:ver[x]='UNRESOLVED_INVALID'
        else:ver[x]='UNRESOLVED_MISMATCH'
    p.csv_write(out/'missing_flag_validation.csv',[{'source_id':x,'field':next(k for k in missing if x in missing[k]),'status':ver[x],'direct_status':fs,'left_join_status':ls} for x in ids],['source_id','field','status','direct_status','left_join_status'])
    allrows=[];sums=[];enrolled=[]
    for k,(ra,dec) in p.FIELDS.items():
        prs=parent[k];jrs=joined[k];pids=[r['source_id'] for r in prs];jids=[r['source_id'] for r in jrs]
        jmap={r['source_id']:r for r in jrs}
        check=pcnt[k]==len(prs)==len(set(pids))<p.CAP and pids==sorted(pids,key=int) and jids==sorted(jids,key=int) and len(jids)==len(set(jids)) and set(jids).issubset(pids) and all(p.ssep(float(x['ra']),float(x['dec']),ra,dec)<=.050000001 and 12<=float(x['phot_g_mean_mag'])<=18 for x in prs)
        state='OK' if check and ex['required_complete'] and all(not ver[x].startswith('UNRESOLVED') for x in missing[k]) else 'INCOMPLETE'
        known=[]
        for r in prs:
            x=r['source_id'];a=dict(r,field=k,flag_status='MATCHED',has_epoch_astrometry='',has_epoch_photometry='',historical_excluded=x in excluded,original_witness=False,enrolled=False,pilot_role='NOT_ENROLLED')
            f=jmap.get(x,fl.get(x) if ver.get(x)=='FLAG_RECORD_VERIFIED' else None)
            if f is not None:
                try:
                    a['has_epoch_astrometry']=p.boolean(f[p.FLAGS[1]]);a['has_epoch_photometry']=p.boolean(f[p.FLAGS[2]])
                    if a['has_epoch_astrometry'] and a['has_epoch_photometry']:known.append(a)
                except ValueError:state='INCOMPLETE';a['flag_status']='INVALID'
            else:a['flag_status']=ver.get(x,'UNRESOLVED')
            allrows.append(a)
        prospective=known[:50] if state=='OK' else []
        for r in prospective:r['original_witness']=True
        new=[r for r in prospective if not r['historical_excluded']]
        for i,r in enumerate(new):r['enrolled']=True;r['pilot_role']='CADENCE_WITNESS' if i<10 else 'UNTOUCHED_RESERVE';enrolled.append(r)
        sums.append({'field':k,'status':state,'full_parent':pcnt[k],'joined_rows':len(jrs),'verified_absent':sum(ver[x]=='ABSENT_FLAG_RECORD' for x in missing[k]),'verified_recovered_flags':sum(ver[x]=='FLAG_RECORD_VERIFIED' for x in missing[k]),'unresolved':sum(ver[x].startswith('UNRESOLVED') for x in missing[k]),'known_both_flags':len(known) if state=='OK' else None,'witness_first50':len(prospective),'historical_exclusions':sum(r['historical_excluded'] for r in prospective),'enrolled':len(new),'cadence_witness':sum(r['pilot_role']=='CADENCE_WITNESS' for r in new),'untouched_reserve':sum(r['pilot_role']=='UNTOUCHED_RESERVE' for r in new)})
    cols=['field']+p.PARENT+p.FLAGS[1:]+['flag_status','historical_excluded','original_witness','enrolled','pilot_role']
    p.csv_write(out/'parent_all.csv',allrows,cols);p.csv_write(out/'enrolled.csv',enrolled,cols)
    (out/'enrollment_summary.json').write_text(json.dumps(sums,indent=2)+'\n')
    print(json.dumps(sums,indent=2),flush=True)
if __name__=='__main__':
    ap=argparse.ArgumentParser()
    for k in ['out','primary','uws','exclusion']:ap.add_argument('--'+k,type=pathlib.Path,required=True)
    ap.add_argument('--offline',action='store_true');a=ap.parse_args();run(a.out,a.primary,a.uws,a.exclusion,a.offline)
