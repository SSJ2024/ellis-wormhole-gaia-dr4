"""Only ID columns/paths, never historical score values, for Phase 25 exclusions."""
import argparse,csv,hashlib,json,pathlib,re,subprocess,zipfile
from collections import defaultdict
ID=re.compile(r'(?<![0-9])([0-9]{15,19})(?![0-9])')
ID_COLS={'source_id','gaia_source_id','nearest_source_id','gaia_id','sid','sourceid'}
PATH_COLS={'rel_path','path','file','filename','relative_path'}
def sha(b):return hashlib.sha256(b).hexdigest()
def read_ids(b):
    from io import StringIO
    rd=csv.DictReader(StringIO(b.decode('utf-8-sig')))
    keys=[x for x in (rd.fieldnames or []) if x.lower() in ID_COLS]
    paths=[x for x in (rd.fieldnames or []) if x.lower() in PATH_COLS]
    ids=set();bad=0;n=0
    for r in rd:
        n+=1
        for k in keys:
            v=(r.get(k) or '').strip()
            if v.isdigit() and 0<int(v)<2**63:ids.add(v)
            elif v.lower() not in ('','nan','none','null','--'):bad+=1
        for k in paths:
            v=r.get(k) or ''
            for x in ID.findall(v):
                if int(x)<2**63:ids.add(x)
    return ids,bad,n,keys+paths
def collect(repo,out,extra=None):
    out.mkdir(parents=True,exist_ok=True)
    # Required version-specific ledgers and all ID-bearing archived CSVs.
    required=[]
    for ver,names in [(19,('completeness_ledger','derived_base_manifest','blind_bwsb_cadences','blind_ocvs_cadences','discovery_bwsb_g185_cadences','discovery_bwsb_g18_cadences','discovery_scores','draws','val_scores')),(20,('discovery_scores','draws','fresh_blind_cadences','val_scores')),(21,('discovery_scores','draws','fresh_blind_cadences','val_scores'))]:
        required += [repo/f'archives/v0.{ver}.0/phase{ver}_{n}.csv' for n in names]
    required += [repo/x for x in ['03_validation/phase20/blind/draws.csv','03_validation/phase20/blind/fresh_blind_cadences.csv','03_validation/phase20/dev/dev_v2_default/dev_scores.csv','03_validation/phase20/dev/dev_v2_fast/dev_draws.csv','03_validation/phase20/dev/dev_v2_fast/dev_scores.csv','03_validation/phase21/blind/draws.csv','03_validation/phase21/blind/fresh_blind_cadences.csv','03_validation/phase22/blind/draws.csv','03_validation/phase22/blind/fresh_cadences.csv','03_validation/phase23/results/oracle_per_injection.csv','03_validation/phase23/results/real_rank_ledger.csv','03_validation/phase23/results/real_followup_queue_full_scores.csv','03_validation/phase24/results/coverage_sources.csv']]
    missing=[str(x.relative_to(repo)) for x in required if not x.exists()]
    selected=set(required)
    for ver in [17,18,19,20,21]:selected.update((repo/f'archives/v0.{ver}.0').glob('*.csv'))
    selected.update(repo.glob('01_data/*/sample.csv'))
    for pattern in ['03_validation/phase11/**/cadences.csv','03_validation/phase11/real/candidate_ranking.csv','03_validation/phase12/*scores.csv','03_validation/phase15/cadences.csv','03_validation/phase15/draws.csv','03_validation/phase16/acquisition/selected_full_sample.csv','03_validation/phase16/blind/*.csv','03_validation/phase16/fresh/R06/*.csv','03_validation/phase17/blind/cadences.csv','03_validation/phase17/p16_fresh_real_scores.csv','03_validation/phase18/candidates.csv','03_validation/phase18/near_misses.csv','03_validation/phase23/results/*.csv','03_validation/phase24/results/*.csv']:
        selected.update(repo.glob(pattern))
    original_ids=set();ledger=[];membership={}
    for f in sorted(selected):
        if not f.exists():continue
        b=f.read_bytes();ids,bad,n,keys=read_ids(b)
        rel=str(f.relative_to(repo))
        if not keys:continue
        expected=None
        for sums in f.parent.glob('SHA256SUMS*'):
            for line in sums.read_text().splitlines():
                if len(line.split())>=2 and line.split()[-1].lstrip('*')==f.name:expected=line.split()[0]
        valid=expected is None or expected==sha(b)
        if not valid and f in required:missing.append(rel+' CHECKSUM_FAIL')
        ledger.append(dict(input=rel,sha256=sha(b),archive_sha256=expected or '',checksum_valid=valid,row_count=n,identifier_columns=';'.join(keys),exact_ids=len(ids),nonexact_nonempty_id_tokens=bad,required=f in required))
        membership[rel]=sorted(ids,key=int);original_ids|=ids
    # Every ID in tracked filenames is a conservative exclusion irrespective of outcome.
    tree=subprocess.check_output(['git','-C',str(repo),'ls-tree','-r','--name-only','HEAD'])
    treeids={x for x in ID.findall(tree.decode()) if int(x)<2**63}
    original_ids|=treeids;membership['GIT_TREE_PATHS']=sorted(treeids,key=int)
    ledger.append(dict(input='GIT_TREE_PATHS',sha256=sha(tree),archive_sha256='',checksum_valid=True,row_count=len(tree.splitlines()),identifier_columns='filename path',exact_ids=len(treeids),nonexact_nonempty_id_tokens=0,required=False))
    extra_status=[]
    if extra:
        for f in extra:
            if not f.exists():extra_status.append({'input':f.name,'status':'missing'});continue
            b=f.read_bytes();ids,bad,n,keys=read_ids(b);new=ids-original_ids
            status={'input':f.name,'sha256':sha(b),'exact_ids':len(ids),'novel_ids_vs_tracked':len(new),'nonexact':bad}
            extra_status.append(status);membership['external:'+f.name]=sorted(ids,key=int);original_ids|=ids
    # Nonexact source IDs in any required ledger must be explicitly evaluated before enrollment; no guessing.
    bad_required=[r['input'] for r in ledger if r['required'] and r['nonexact_nonempty_id_tokens']]
    with (out/'historical_ids.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['source_id']);w.writerows([[x] for x in sorted(original_ids,key=int)])
    with (out/'exclusion_input_ledger.csv').open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(ledger[0]));w.writeheader();w.writerows(ledger)
    (out/'exclusion_membership.json').write_text(json.dumps(membership,indent=1)+'\n')
    summary=dict(unique_ids=len(original_ids),input_count=len(ledger),required_input_count=len(required),missing_or_bad_required=missing,nonexact_required=bad_required,extra_inputs=extra_status,required_complete=not missing and not bad_required)
    (out/'exclusion_summary.json').write_text(json.dumps(summary,indent=2)+'\n');print(json.dumps(summary,indent=2))
if __name__=='__main__':
    ap=argparse.ArgumentParser();ap.add_argument('--repo',type=pathlib.Path,required=True);ap.add_argument('--out',type=pathlib.Path,required=True);ap.add_argument('--extra',type=pathlib.Path,nargs='*');a=ap.parse_args();collect(a.repo,a.out,a.extra)
