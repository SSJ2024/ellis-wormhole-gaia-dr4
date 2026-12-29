"""Real-sky observation-quality plot. No flux, residual or candidate score."""
import json,pathlib
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
p=pathlib.Path('03_validation/phase25/results')
s=json.loads((p/'cadence_summary.json').read_text())
fig,axs=plt.subplots(1,2,figsize=(9.6,3.8),layout='constrained')
a=axs[0];x=np.arange(2)
good=[s['by_field'][k]['gaia_rich_sources'] for k in ['B','O']]
fail=[s['by_field'][k]['gaia_access_complete']-g for k,g in zip(['B','O'],good)]
unknown=[10-g-f for g,f in zip(good,fail)]
a.bar(x,good,color='#227e9d',label='Gaia-rich, no verified joint coverage')
a.bar(x,fail,bottom=good,color='#c8cfd5',label='Gaia cadence insufficient')
a.bar(x,unknown,bottom=np.array(good)+fail,color='#e5a64b',label='Access unresolved')
a.set_xticks(x,['Bulge','Off-bulge']);a.set_ylim(0,11);a.set_ylabel('Real sources (fixed 10 per field)')
a.legend(fontsize=7,loc='upper center',bbox_to_anchor=(.5,-.12));a.set_title('Source eligibility')
a=axs[1];t=[30,60,120];g=[s['by_tE'][str(k)]['gaia_rich'] for k in t]
a.bar([str(k) for k in t],g,color='#227e9d',label='Gaia-rich')
for i,v in enumerate(g):a.text(i,v+.3,str(v),ha='center',fontsize=9)
a.axhline(0,color='#b85a47',ls='--',label='Verified joint-rich: 0')
a.set_ylim(0,15);a.set_xlabel('Half-width of trial window (days)');a.set_ylabel('Gaia-rich windows (of 152 evaluable each)')
a.set_title('Cadence, not sensitivity');a.legend(fontsize=8)
fig.suptitle('Phase 25 — prospective Gaia DR4 observation-quality pilot',fontsize=12)
fig.savefig(p/'cadence_coverage.png',dpi=150)
