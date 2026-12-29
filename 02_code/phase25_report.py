"""Generate the Phase 25 descriptive coverage summary from outcome-free tables."""
import pathlib,csv,json,collections
p=pathlib.Path('03_validation/phase25/results')
s=list(csv.DictReader((p/'cadence_sources.csv').open()));w=list(csv.DictReader((p/'windows.csv').open()));b=list(csv.DictReader((p/'independent_sources.csv').open()))
by={r['source_id']:[x for x in b if x['source_id']==r['source_id']] for r in s}
disp=[]
for r in s:
    if r['gaia_status']!='OK':d='GAIA_ACCESS_UNCERTAIN'
    elif int(r['gaia_rich_windows'])==0:d='GAIA_COVERAGE_FAIL'
    elif int(r['joint_rich_windows']):d='JOINT_COVERAGE_VERIFIED_POSITIONAL'
    elif any(x['status']=='POSITIONAL_MATCH' for x in by[r['source_id']]):d='INDEPENDENT_MATCH_INSUFFICIENT_SIMULTANEOUS_NIGHTS'
    elif any(x['status']=='AMBIGUOUS_IDENTITY' for x in by[r['source_id']]):d='INDEPENDENT_AMBIGUOUS_IDENTITY'
    elif any('ACCESS_UNAVAILABLE' in x['status'] for x in by[r['source_id']]):d='INDEPENDENT_ACCESS_UNCERTAIN'
    else:d='INDEPENDENT_NO_MATCH_REPORTED'
    disp.append({**r,'coverage_disposition':d})
with (p/'source_disposition.csv').open('w',newline='') as f:
    d=csv.DictWriter(f,fieldnames=list(dict.fromkeys(k for r in disp for k in r)));d.writeheader();d.writerows(disp)
stats={'data_domain':'REAL_SKY_CADENCE_ONLY_NO_SIGNAL_VALUES','enrolled':100,'witnesses':20,'reserve_unopened':80,'gaia_access_complete':sum(x['gaia_status']=='OK' for x in s),'gaia_access_incomplete':sum(x['gaia_status']!='OK' for x in s),'gaia_rich_sources':sum(int(x['gaia_rich_windows'])>0 for x in s),'all_windows':len(w),'evaluable_gaia_windows':sum(x['gaia_rich']!='' for x in w),'gaia_rich_windows':sum(x['gaia_rich']=='True' for x in w),'joint_rich_verified_windows':sum(x['joint_rich']=='True' for x in w),'source_dispositions':dict(collections.Counter(x['coverage_disposition'] for x in disp)),'by_field':{},'by_tE':{}}
for field in ['B','O']:
    rs=[r for r in s if r['field']==field];ws=[r for r in w if r['field']==field]
    stats['by_field'][field]={'witnesses':len(rs),'gaia_access_complete':sum(x['gaia_status']=='OK' for x in rs),'gaia_rich_sources':sum(int(x['gaia_rich_windows'])>0 for x in rs),'gaia_rich_windows':sum(x['gaia_rich']=='True' for x in ws),'joint_rich':sum(x['joint_rich']=='True' for x in ws),'unknown_windows':sum(x['gaia_rich']=='' for x in ws)}
for te in ['30','60','120']:
    ws=[r for r in w if r['tE_days']==te];stats['by_tE'][te]={'evaluable':sum(x['gaia_rich']!='' for x in ws),'gaia_rich':sum(x['gaia_rich']=='True' for x in ws),'joint_rich':sum(x['joint_rich']=='True' for x in ws)}
(p/'cadence_summary.json').write_text(json.dumps(stats,indent=2)+'\n')
