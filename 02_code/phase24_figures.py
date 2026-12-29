"""Plot coverage and published conventional-event Spitzer data; no fits."""
import csv, pathlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=pathlib.Path('03_validation/phase24/results')
src=list(csv.DictReader((p/'coverage_sources.csv').open()))
rows=list(csv.DictReader((p/'coverage_bands.csv').open()))
fig,ax=plt.subplots(figsize=(10,7))
y=np.arange(20)
for survey, color, shift in [('ZTF','#4477AA',-.18),('VIRAC2','#228833',.18)]:
    values=[max([int(r['inside_nights']) for r in rows if r['survey']==survey and r['priority']==x['priority'] and r.get('inside_nights') and r['status'] not in {'AMBIGUOUS_IDENTITY','ACCESS_UNAVAILABLE'}],default=0) for x in src]
    ax.barh(y+shift,values,height=.34,label=survey,color=color)
ax.axvline(12,color='#AA3377',linestyle='--',label='Frozen minimum (12 nights)')
ax.set_yticks(y,labels=[f"{x['priority']}. {x['event']}" for x in src]);ax.invert_yaxis();ax.set_xlim(0,13)
ax.set_xlabel('Maximum distinct clean nights in fitted window, one band')
ax.set_title('Real historical rejects: independent archive coverage')
ax.legend(loc='lower right');fig.tight_layout();fig.savefig(p/'coverage_nights.png',dpi=140);plt.close(fig)
data=np.loadtxt(p/'raw/spitzer2015_phot_1.dat')
fig,ax=plt.subplots(figsize=(8.4,4.4))
ax.errorbar(data[:,0],data[:,1],yerr=data[:,2],fmt='o',ms=3,elinewidth=.6,color='#4477AA',label='Public Spitzer phot_1 reduction')
ax.set_xlabel('HJD − 2,450,000');ax.set_ylabel('Flux (archive arbitrary units)')
ax.set_title('OGLE-2015-BLG-0196: published binary-lens event')
ax.legend();fig.tight_layout();fig.savefig(p/'spitzer_binary_example.png',dpi=140);plt.close(fig)
