"""Describe public Spitzer reductions of OGLE-2015-BLG-0196, no model fitting."""
import csv, pathlib, math
r=pathlib.Path('03_validation/phase24/results')
q=next(x for x in csv.DictReader(open('03_validation/phase23/results/real_followup_queue_full_scores.csv')) if x['event']=='OGLE-2015-BLG-0196')
t0=float(q['ellis_t0'])+55197;te=float(q['ellis_tE'])
out=[]; dates=[]
for f in sorted((r/'raw').glob('spitzer2015_phot*.dat')):
    xs=[list(map(float,l.split())) for l in f.read_text().splitlines() if l.strip() and not l.startswith('#')]
    assert all(len(x)==3 and all(math.isfinite(y) for y in x) and x[2]>0 for x in xs)
    times=[x[0]+49999.5 for x in xs]  # HJD - 2450000 converted to approx MJD (not UTC)
    dates.append(times)
    out.append(dict(event=q['event'],source_id=q['source_id'],reduction=f.name,epochs=len(xs),distinct_nights_approx=len({math.floor(x) for x in times}),first_approx_mjd=min(times),last_approx_mjd=max(times),inside_window_epochs=sum(t0-te+1<=x<=t0+te-1 for x in times),before_center=sum(x<t0-1 for x in times),after_center=sum(x>t0+1 for x in times),note='Same Spitzer observations, alternate photometric reductions; no fit or independent count across versions'))
assert len(dates)==3 and all(len(x)==len(dates[0]) for x in dates)
# Reduction timestamp labels differ slightly (up to 0.001333 d); do not pool.
for d,ts in zip(out,dates): d['max_abs_timestamp_diff_from_phot1_days']=max(abs(x-y) for x,y in zip(ts,dates[0]))
with (r/'spitzer_coverage.csv').open('w',newline='') as f:
 w=csv.DictWriter(f,fieldnames=list(out[0]));w.writeheader();w.writerows(out)
print('Spitzer coverage:',out[0])
