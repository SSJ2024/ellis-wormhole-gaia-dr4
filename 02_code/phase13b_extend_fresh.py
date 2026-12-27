"""Append newly ingested sources to the fixed F33-F36 draw schedule; no overwritten truth."""
import csv,hashlib,json
from pathlib import Path
import phase13b_fresh_sim as S
ROOT=Path(__file__).resolve().parents[1];V=ROOT/'03_validation/phase13b_fresh/sim'
def main():
    first=V/'first_batch';first.mkdir(exist_ok=True)
    for name in ['draws.csv','cadences.csv','draws_manifest.json','injection_scores.csv']:
        p=first/name
        if not p.exists() and (V/name).exists():p.write_bytes((V/name).read_bytes())
    c,d=S.build_draws(ROOT)
    p=V/'draws.expanded.tmp';d.to_csv(p,index=False)
    old={(r['source_id'],r['trial']):r for r in csv.DictReader((V/'draws.csv').open())}
    new={(r['source_id'],r['trial']):r for r in csv.DictReader(p.open())}
    for k,v in old.items():assert v==new[k],f'Locked trial changed: {k}'
    assert len(new)>=len(old)
    p.replace(V/'draws.csv');c.to_csv(V/'cadences.csv',index=False)
    (V/'draws_manifest.json').write_text(json.dumps(dict(n_cadences=len(c),n_draws=len(d),n_ellis=int(d.truth.eq('ellis').sum()),n_non_ellis=int(d.truth.ne('ellis').sum()),draws_sha256=hashlib.sha256((V/'draws.csv').read_bytes()).hexdigest(),prior_draws_sha256=json.loads((first/'draws_manifest.json').read_text())['draws_sha256']),indent=2))
    print('Locked draws extended from',len(old),'to',len(new))
if __name__=='__main__':main()
