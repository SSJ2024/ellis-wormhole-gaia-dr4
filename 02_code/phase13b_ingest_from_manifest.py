"""Resumable SHA-verified ingest of complete product pairs from an atomic batch manifest snapshot."""
from pathlib import Path
import hashlib,json,pandas as pd
import dev_prepare as P
ROOT=Path(__file__).resolve().parents[1];D=ROOT/'01_data/phase13b_fresh';V=ROOT/'03_validation/phase13b_fresh/real'
def main():
    sample=pd.read_csv(D/'sample.csv',dtype={'source_id':str})
    logs=json.loads((V/'batch_manifest.json').read_text())
    products={(x['source_id'],r['product']):x for r in logs for x in r.get('received',[])}
    ids=sample.loc[~sample.previously_seen,'source_id']
    pairs=[sid for sid in ids if all((sid,p) in products for p in ('epoch_photometry','epoch_astrometry'))]
    out=V/'ingest.csv'; old=pd.read_csv(out,dtype={'source_id':str}).to_dict('records') if out.exists() else []
    record={r['source_id']:r for r in old}
    P.D=D;P.R=D/'raw';P.O=D/'derived'
    for sid in pairs:
        if record.get(sid,{}).get('status')=='ok':continue
        try:
            for prod in ('epoch_photometry','epoch_astrometry'):
                x=products[sid,prod];assert hashlib.sha256((ROOT/x['file']).read_bytes()).hexdigest()==x['sha256']
            record[sid]=dict(P.process(sid))
        except Exception as exc:record[sid]=dict(source_id=sid,status='error',error=repr(exc))
    t=out.with_suffix('.tmp');pd.DataFrame(record.values()).to_csv(t,index=False);t.replace(out)
    print('pairs in manifest snapshot',len(pairs),'ingest status',pd.DataFrame(record.values()).status.value_counts().to_dict())
if __name__=='__main__':main()
