"""Continue polling already submitted UWS jobs within their originally bounded window."""
from concurrent.futures import ThreadPoolExecutor
import pathlib,json,datetime,time
from phase25_metadata import Raw,TAP
out=pathlib.Path('phase25uws/raw');raw=Raw(out)
def resume(key):
    m=json.loads((out/(key+'_create.json')).read_text());job=m['final_url']
    start=datetime.datetime.fromisoformat(m['utc']);deadline=start+datetime.timedelta(seconds=120)
    i=len(list(out.glob(key+'_phase*.json')))
    while datetime.datetime.now(datetime.timezone.utc)<deadline and i<12:
        b,r=raw.get(key+f'_phase{i:02}',job+'/phase')
        phase=b.decode(errors='replace').strip();i+=1
        if phase=='COMPLETED':
            raw.get(key+'_result',job+'/results/result');return
        if phase in ('ERROR','ABORTED'):return
        time.sleep(5)
    print(key,'bounded poll incomplete',flush=True)
with ThreadPoolExecutor(2) as ex:list(ex.map(resume,['B_join','O_count']))
