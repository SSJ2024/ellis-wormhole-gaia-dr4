"""Reproduce raw downloads from ESA. Existing files are left untouched."""
import csv,hashlib,json,urllib.parse,urllib.request
from pathlib import Path
from datetime import datetime,timezone
ROOT=Path(__file__).resolve().parents[1]; RAW=ROOT/'01_data/raw'; SID='4511290951726598656'

def urls():
    query='SELECT TOP 1 * FROM gaiadr4.gaia_source WHERE source_id='+SID
    out={'source.csv':'https://gea.esac.esa.int/tap-server/tap/sync?'+urllib.parse.urlencode({'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':query})}
    for name in ['epoch_photometry','epoch_astrometry','epoch_photometry_ccd']:
        out[name+'.csv']='https://gea.esac.esa.int/data-server/data?'+urllib.parse.urlencode({'ID':SID,'RELEASE':'Gaia DR4','FORMAT':'CSV','DATA_STRUCTURE':'DATAMODEL_GAIA','RETRIEVAL_TYPE':name.upper()})
    return out

def validate(path):
    with path.open(newline='') as f:
        rows=list(csv.DictReader(f))
    if not rows or any(r.get('source_id')!=SID for r in rows): raise ValueError(f'Invalid archive content: {path}')
    return len(rows)

def manifest():
    return [{'file':str(p.relative_to(ROOT)), 'source_id':SID,'gaia_release':'DR4','request_url':url,'rows':validate(p),'bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'file_mtime_utc':datetime.fromtimestamp(p.stat().st_mtime,timezone.utc).isoformat()} for name,url in urls().items() for p in [RAW/name]]

def main():
    RAW.mkdir(parents=True,exist_ok=True)
    for name,url in urls().items():
        p=RAW/name
        if not p.exists():
            print('Downloading',name,flush=True)
            with urllib.request.urlopen(url,timeout=180) as r: data=r.read()
            tmp=p.with_suffix('.tmp');tmp.write_bytes(data);validate(tmp);tmp.rename(p)
        else:print('Keeping existing verified file',name)
    (ROOT/'01_data/source_manifest.json').write_text(json.dumps(manifest(),indent=2))
if __name__=='__main__': main()
