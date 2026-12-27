from pathlib import Path
import numpy as np,pandas as pd,matplotlib.pyplot as plt,json
from lens import point,ellis
from prepare import ROOT
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'axes.spines.top':False,'axes.spines.right':False,'axes.labelcolor':'#172b40','xtick.color':'#334155','ytick.color':'#334155','text.color':'#172b40','figure.facecolor':'white','axes.facecolor':'white'})
BLUE='#007799'; ORANGE='#b84a30';GRAY='#344054'
res=json.loads((ROOT/'03_validation/primary_fit.json').read_text());p=pd.read_csv(ROOT/'03_validation/primary_photometry_predictions.csv');a=pd.read_csv(ROOT/'03_validation/primary_astrometry_predictions.csv');t0=res['models']['point']['t0_bjd_minus_2455197_5'];f0=res['models']['point']['baseline_flux'];t=p.t_bjd_minus_2455197_5-t0;ta=a.t_bjd_minus_2455197_5-t0
fig,axs=plt.subplots(3,1,figsize=(11,9.2),sharex=True,gridspec_kw={'height_ratios':[1.5,1,1.3]})
fig.suptitle('Gaia DR4 benchmark | Izanamisia',fontsize=19,fontweight='bold',x=.12,ha='left',y=.985);fig.text(.12,.946,'Real archive observations · 95 matched transits · independent joint model fits',fontsize=11,color=GRAY)
ax=axs[0];ax.errorbar(t,p.g_flux/f0,yerr=p.g_flux_sigma/f0,fmt='o',ms=3.5,color=GRAY,alpha=.7,lw=.8,label='Gaia G-band flux');
for m,col,label,ls in [('point',BLUE,'Ordinary point lens','-'),('ellis',ORANGE,'Ellis lens','--')]:
 ix=np.argsort(t);ax.plot(t.iloc[ix],p[m+'_flux_model'].iloc[ix]/f0,ls,color=col,lw=2,marker='.',ms=3,label=label)
ax.axhline(1,color='#9ca3af',lw=1);ax.set_ylabel('Flux / ordinary-lens\nbaseline');ax.legend(ncol=3,frameon=False,loc='upper right',fontsize=9);ax.set_title('A  Brightness measurements',loc='left',weight='bold')
ax=axs[1];ax.axhline(0,color='#94a3b8');
for m,col,label in [('point',BLUE,'Ordinary lens'),('ellis',ORANGE,'Ellis lens')]: ax.scatter(t,100*(p.g_flux-p[m+'_flux_model'])/f0,s=14,c=col,alpha=.8,label=label)
ax.set_ylabel('Flux residual\n(% of baseline)');ax.set_title('B  Photometric residuals',loc='left',weight='bold')
ax=axs[2];base=a.point_al_baseline_mas;ax.errorbar(ta,a.al_observed_mas-base,yerr=a.al_sigma_mas,fmt='o',ms=3,color=GRAY,alpha=.6,lw=.7,label='Measured AL − ordinary baseline');ax.scatter(ta,a.point_al_model_mas-base,s=15,c=BLUE,marker='o',label='Ordinary prediction');ax.scatter(ta,a.ellis_al_model_mas-base,s=23,c=ORANGE,marker='x',label='Ellis prediction');ax.axhline(0,color='#94a3b8',lw=1);ax.set_ylabel('Along-scan offset (mas)');ax.set_title('C  Position measurements (common baseline)',loc='left',weight='bold');ax.set_xlabel('Days relative to fitted ordinary-lens t₀');ax.legend(frameon=False,loc='upper right',fontsize=8,ncol=1)
for ax in axs: ax.grid(axis='y',alpha=.12);ax.axvline(0,color='#94a3b8',lw=.8,ls=':')
fig.text(.12,.022,f"Joint χ²: ordinary = {res['models']['point']['chi2']:.1f}  |  Ellis = {res['models']['ellis']['chi2']:.1f}  |  Δχ² = {res['delta_chi2_ellis_minus_point']:.1f} (positive favors ordinary lens).",fontsize=11,weight='bold');fig.subplots_adjust(left=.12,right=.96,bottom=.09,top=.90,hspace=.37);fig.savefig(ROOT/'04_results/Izanamisia_Benchmark.png',dpi=200);plt.close(fig)
# Illustration only, not data. Identical geometry makes physical differences transparent.
T=np.linspace(-600,600,2401);u0=.5;tE=107.6;theta=4.68;u=np.hypot(T/tE,u0);pa,pc=point(u);ea,ec=ellis(u)
fig,axs=plt.subplots(2,1,figsize=(10,7),sharex=True)
fig.suptitle('What the Ellis lens predicts',x=.12,ha='left',fontsize=19,weight='bold');fig.text(.12,.915,'Illustrative point-source trajectories · equal geometry, no blending or parallax',fontsize=11,color=GRAY)
ax=axs[0];ax.plot(T,pa,color=BLUE,lw=2.3,label='Ordinary lens');ax.plot(T,ea,color=ORANGE,lw=2.5,label='Ellis lens');ax.axhline(1,color=GRAY,lw=1,ls=':');ax.fill_between(T,ea,1,where=ea<1,color=ORANGE,alpha=.14);ax.set_ylabel('Magnification');ax.legend(frameon=False);ax.set_title('A  Ellis lens can temporarily dim the source below baseline',loc='left',weight='bold');ax.annotate('4.22% dimming',xy=(171.55,.9578),xytext=(225,1.3),arrowprops={'arrowstyle':'->','color':ORANGE},color=ORANGE)
ax=axs[1];ax.plot(T,pc*u*theta,color=BLUE,lw=2.3,label='Ordinary lens');ax.plot(T,ec*u*theta,color=ORANGE,lw=2.3,label='Ellis lens');ax.set_ylabel('2D centroid shift (mas)');ax.set_xlabel('Days relative to closest approach');ax.set_title('B  The predicted centroid displacement also differs',loc='left',weight='bold')
for ax in axs:ax.grid(axis='y',alpha=.15);ax.axvline(0,linestyle=':',color='#94a3b8',lw=.9)
fig.text(.12,.018,'Simulation only: u₀ = 0.5, tE = 107.6 days, θE = 4.68 mas. Gaia measures a scan-direction projection, not the full shift.',fontsize=9,color=GRAY);fig.subplots_adjust(left=.12,right=.96,bottom=.105,top=.84,hspace=.31);fig.savefig(ROOT/'04_results/Ellis_Theory.png',dpi=200);plt.close(fig)
