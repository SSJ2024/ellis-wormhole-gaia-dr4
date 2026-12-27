"""Regenerate the synthesis figures using archived reports and score tables."""
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT/"05_manuscript"/"figures"
OUT.mkdir(exist_ok=True)
V=ROOT/"03_validation"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,"axes.spines.top":False,"axes.spines.right":False,"axes.labelcolor":"#243444","xtick.color":"#243444","ytick.color":"#243444","axes.titleweight":"bold","axes.grid":True,"grid.alpha":.15,"axes.axisbelow":True,"savefig.facecolor":"white"})
BLUE="#217B9C"; DARK="#173D5B"; ORANGE="#B45D31"; GRAY="#B7C2CE"; GREEN="#447D68"
def save(fig,name):
    fig.savefig(OUT/f"{name}.png",dpi=260,bbox_inches="tight",pad_inches=.15)
    fig.savefig(OUT/f"{name}.pdf",bbox_inches="tight",pad_inches=.15)
    plt.close(fig)
# Data from the original control-plan audit, explicitly not discovery cohorts.
coverage=pd.DataFrame({"phase":[3,4,5,6,7,8,9],"selected":[88,88,88,88,133,163,178],"scored":[30,88,88,88,124,154,169],"planned":[360]*7})
coverage.to_csv(OUT/"control_coverage.csv",index=False)
fig,ax=plt.subplots(figsize=(9.2,4.0),layout="constrained")
ax.fill_between(coverage.phase,coverage.scored,coverage.selected,color=GRAY,alpha=.5,label="Selected but not scored")
ax.plot(coverage.phase,coverage.selected,color=GRAY,marker="o",lw=2.8,label="Selected")
ax.plot(coverage.phase,coverage.scored,color=BLUE,marker="o",lw=2.8,label="Scored")
ax.axhline(360,color=ORANGE,ls="--",lw=2,label="Nominal target (360)")
ax.annotate("169 / 360 scored\n46.9% of nominal target",xy=(9,169),xytext=(6.65,225),arrowprops=dict(arrowstyle="->",color=DARK),color=DARK,fontsize=11)
ax.set(xlabel="Project phase",ylabel="Cumulative original-control sources",xticks=coverage.phase,ylim=(0,400))
ax.legend(loc="upper left",bbox_to_anchor=(0.0,.88),frameon=False,ncols=2,fontsize=10)
save(fig,"Figure_Control_Coverage")
# Primary paired physical simulation; exact counts from CSV.
p5=pd.read_csv(V/"phase5"/"population_summary.csv")
p5=p5[p5.truth=="ellis"].copy(); assert list(p5.final)==[0,2,14,5]
fig,ax=plt.subplots(figsize=(9.2,3.9),layout="constrained")
x=np.arange(len(p5)); w=.23
for i,(label,col,color) in enumerate([("Initial","initial",GRAY),("Robustness","robust",BLUE),("After dip veto","final",DARK)]):
 bars=ax.bar(x+(i-1)*w,p5[col]/p5.n,w,label=label,color=color)
 for k,b in enumerate(bars):
  ax.text(b.get_x()+b.get_width()/2,b.get_height()+.021,f"{int(p5.iloc[k][col])}",ha="center",va="bottom",fontsize=9)
ax.set_xticks(x,[r"$10^3$–$10^4$",r"$10^4$–$10^5$",r"$10^5$–$10^6$",r"$10^6$–$10^7$"])
ax.set(xlabel="Simulated throat radius (km)",ylabel="Fraction of 30 Ellis placements",ylim=(0,1.02))
ax.yaxis.set_major_formatter(PercentFormatter(1))
ax.legend(frameon=False,ncols=3,loc="upper left")
save(fig,"Figure_Physical_Recovery")
# Matched Phase 8 and Phase 9 calibration cohorts — not a pooled comparison.
d8=pd.read_csv(V/"phase8"/"injection_scores.csv",dtype={"source_id":str})
d9=pd.read_csv(V/"phase9"/"injection_scores.csv",dtype={"source_id":str})
assert len(d8)==126 and len(d9)==210
methods=[("Reference","wide_after_orbit"),("P8 quality","quality_screened"),("P8 predicted AL","predictive_screened"),("P9 joint support","joint_supported"),("P9 predicted AL","conditional_predictive")]
rows=[]
for phase,d in [(8,d8),(9,d9)]:
 for label,col in methods:
  if col not in d:continue
  for t,mask in [("Ellis",d.truth=="ellis"),("Non-Ellis",d.truth!="ellis")]:
   a=d.loc[mask,col].astype(bool)
   rows.append(dict(phase=phase,method=label,truth=t,flagged=int(a.sum()),total=len(a),frac=a.mean()))
r=pd.DataFrame(rows);r.to_csv(OUT/"detector_comparison.csv",index=False)
assert r.query("phase==9 and truth=='Ellis'").flagged.tolist()==[20,4,3,11,8]
assert r.query("phase==9 and truth=='Non-Ellis'").flagged.tolist()==[14,1,1,2,1]
fig,axs=plt.subplots(1,2,figsize=(10.2,4.5),layout="constrained")
colors=[GRAY,BLUE,DARK,GREEN,"#236D65"]
for ax,truth in zip(axs,["Ellis","Non-Ellis"]):
 for i,(label,_) in enumerate(methods):
  z=r[(r.truth==truth)&(r.method==label)]
  for _,row in z.iterrows():
   xx=(0 if row.phase==8 else 1) + (i-2)*.145
   ax.bar(xx,row.frac,.13,color=colors[i],edgecolor="white")
   ax.text(xx,row.frac+(.012 if truth=="Ellis" else .003),str(row.flagged),ha="center",fontsize=9)
 ax.set_xticks([0,1],["Phase 8\n(42 / 84)","Phase 9\n(60 / 150)"])
 ax.set_xlim(-.55,1.55); ax.set_title("Ellis recovery" if truth=="Ellis" else "Non-Ellis false flags")
 ax.set_ylim(0,.47 if truth=="Ellis" else .13);ax.yaxis.set_major_formatter(PercentFormatter(1))
 ax.set_ylabel("Flagged fraction")
from matplotlib.patches import Patch
fig.legend([Patch(facecolor=c) for c in colors],[m[0] for m in methods],loc="outside lower center",ncols=3,frameon=False,fontsize=9)
save(fig,"Figure_Tier_Comparison")
# One-sided exact zero-failure upper bound, conditional iid assumptions.
N=np.geomspace(10,3e6,650); B=-np.expm1(np.log(.05)/N)
fig,ax=plt.subplots(figsize=(9.2,3.8),layout="constrained")
ax.loglog(N,B,color=DARK,lw=2.8)
for n in [58,360,3000,1_000_000]:
 b=-np.expm1(np.log(.05)/n); ax.scatter(n,b,color=ORANGE,zorder=3); ax.annotate(f"N={n:,}\n{100*b:.4g}%",(n,b),xytext=(6,10),textcoords="offset points",fontsize=9,color=DARK)
ax.set(xlabel="Independent trials with zero false flags (hypothetical)",ylabel="95% upper rate (fraction)",xlim=(10,3e6),ylim=(7e-7,.5))
ax.grid(True,which="both",alpha=.15)
save(fig,"Figure_False_Alarm_Planning")
