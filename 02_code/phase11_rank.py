"""Locked ordinal ranking, independent of simulation labels; no fitted cutoffs."""
import numpy as np,pandas as pd
from dev_fit import ROOT
V=ROOT/'03_validation/phase11/real';D=ROOT/'01_data/phase11'
def main():
    meta=pd.read_csv(D/'sample.csv',dtype={'source_id':str})
    audit=pd.read_csv(V/'audit.csv',dtype={'source_id':str})
    s=pd.read_csv(V/'scores.csv',dtype={'source_id':str,'old_drop_transit':str,'wide_drop_transit':str},low_memory=False)
    d=s.merge(meta,on='source_id',validate='one_to_one')
    flag=lambda k:d.get(k,pd.Series(False,index=d.index)).eq(True)
    d['tier']=np.select([flag('influence_screened'),flag('conditional_predictive'),flag('wide_after_orbit'),flag('old_final_flag')],[4,3,2,1],default=0)
    for k in ['influence_gain_without_top','conditional_null_gap','wide_delta']:
        if k not in d:d[k]=np.nan
    d=d.sort_values(['tier','influence_gain_without_top','conditional_null_gap','wide_delta','source_id'],ascending=[False,False,False,False,True],na_position='last')
    d['rank']=range(1,len(d)+1)
    cols=['rank','tier','source_id','field','group','ra','dec','phot_g_mean_mag','ruwe','phot_variable_flag','phot_variable_best_class','n_transits','n_agis_transits','agis_ccd_fraction','old_delta','wide_delta','conditional_null_gap','conditional_point_gap','influence_gain_without_top','influence_refit_delta','wide_ellis_at_bound','wide_ellis_chi2','orbit_chi2','old_final_flag','wide_after_orbit','predictive_screened','conditional_predictive','influence_screened']
    d.reindex(columns=cols).to_csv(V/'candidate_ranking.csv',index=False)
    d[d.tier.ge(1)].reindex(columns=cols).to_csv(V/'flagged_candidates.csv',index=False)
    print('REAL RANKED',len(d),d.tier.value_counts().to_dict(),flush=True)
if __name__=='__main__':main()
