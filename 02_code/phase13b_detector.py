"""Foldwise AL-only holdout correction for Phase 13; all AGIS G is conditioned on.

No full-sample AL fit, sign, optimum, or seed can enter the fold-fitting API.
Phase 13's in-sample prescreen and deletion diagnostics remain distinct from CV.
"""
from types import SimpleNamespace
import numpy as np
import pandas as pd
import dev_fit as F
import phase8_detector as P8
import phase13_detector as P13
import phase13_fitter as UW

def training_geometry(qs, mask):
    tr = P13._light_tr(qs, mask)
    if tr is None:
        return None
    # UltraWide appends the sixth (blend fraction) bound itself.
    tr.lo, tr.hi = qs.lo.copy(), qs.hi.copy()
    def null(f, w):
        x = f / tr.sf
        g = 1 / tr.sf
        rg = x - g * (g @ x) / (g @ g)
        ra = tr.pro(w / tr.sw)
        return float(rg @ rg), float(ra @ ra)
    tr.null = null
    return tr

def fit_fold(qs, fq, train_al, mask):
    """Only training AL values are accepted; test geometry is known by design."""
    tr = training_geometry(qs, mask)
    if tr is None:
        return None, None
    tw = np.asarray(train_al, dtype=float)
    if tw.shape != (int(mask.sum()),):
        raise ValueError("training AL length mismatch")
    # BOTH sign branches searched; grid ranks, local basins, amplitudes and
    # regression coefficients use only all-G and train-AL observations.
    q = UW.UltraWide(tr, te_max=P13.TE_MAX, thmax=P13.THMAX,
                     pie_max=P13.PIE_MAX).compare(
        np.asarray(fq, dtype=float), tw, old=None, warm_starts=None,
        max_nfev=160, n_seeds=3)
    predictions = {}
    for name in ('null', 'point', 'ellis'):
        trshift = np.zeros(len(tr.a)) if name == 'null' else P8.model_shift(tr, q, name)
        shift = np.zeros(len(qs.a)) if name == 'null' else P8.model_shift(qs, q, name)
        coeff = np.linalg.lstsq(tr.Xw, (tw - trshift) / tr.sw, rcond=None)[0]
        predictions[name] = qs.X[~mask] @ coeff + shift[~mask]
    return predictions, q

def kfold_conditional_cv(qs, fq, wq, group, n_folds=P13.CV_FOLDS):
    """Predict held-out AL only; retain exact Phase 13 fold membership."""
    uniq = np.sort(np.unique(group))
    nf = min(n_folds, len(uniq))
    if nf < 2:
        return None, None, None
    gidx = np.searchsorted(uniq, group)
    tabs, params = [], []
    for k in range(nf):
        mask = gidx % nf != k
        if len(np.unique(group[mask])) < 3 or not (~mask).any():
            return None, None, None
        preds, q = fit_fold(qs, fq, wq[mask].copy(), mask)
        if preds is None:
            return None, None, None
        tab = pd.DataFrame(dict(transit_id=qs.a.transit_id[~mask].to_numpy(),
                                visit=group[~mask], fold=k, observed_al=wq[~mask],
                                sigma_al=qs.sw[~mask]))
        for name, pred in preds.items():
            tab[name+'_pred_al'] = pred
            tab[name+'_sq_pull'] = ((wq[~mask] - pred) / qs.sw[~mask])**2
        tabs.append(tab)
        params.append(dict(fold=k, n_train=int(mask.sum()), n_test=int((~mask).sum()), **q))
    tab = pd.concat(tabs, ignore_index=True)
    assert len(tab) == len(qs.a) and tab.transit_id.is_unique
    totals = {n: float(tab[n+'_sq_pull'].sum()) for n in ('null','point','ellis')}
    if not np.isfinite(list(totals.values())).all():
        return None, None, None
    return dict(cv_folds=nf, null_chi2=totals['null'], point_chi2=totals['point'],
                ellis_chi2=totals['ellis'], null_gap=totals['null']-totals['ellis'],
                point_gap=totals['point']-totals['ellis']), tab, pd.DataFrame(params)

def screen(s, sid, f, w, c, shift, dat, prev_old=None, prev_wide=None, evidence=None, uw_obj=None):
    """Full forward detector, preserving Phase 13 gates and replacing only CV.
    Module-local callback substitution is scoped to one process (no threading).
    """
    original = P13.kfold_conditional_cv
    def independent(qs, fq, wq, group, _full_q, **kwargs):
        res, tab, params = kfold_conditional_cv(qs, fq, wq, group, kwargs.get('n_folds', 5))
        if evidence is not None and tab is not None:
            evidence.mkdir(parents=True, exist_ok=True)
            tab.to_csv(evidence/'p13b_cv_predictions.csv', index=False)
            params.to_csv(evidence/'p13b_fold_parameters.csv', index=False)
        return res, tab
    try:
        P13.kfold_conditional_cv = independent
        z=P13.screen(s,sid,f,w,c,shift,dat,prev_old,prev_wide,evidence,uw_obj)
    finally:
        P13.kfold_conditional_cv = original
    out={k.replace('p13_', 'p13b_', 1): v for k,v in z.items()}
    if evidence is not None:
        for label in ('cv5w_predictions','lovo_details','l2vo_details'):
            p=evidence/f'p13_{label}.csv'
            if p.exists():
                p.rename(evidence/f'p13b_{label}.csv')
    out['p13b_ablation_complete'] = bool(
        out.get('p13b_lovo_n_candidates', -1)==out.get('p13b_lovo_n_evaluated', -2)
        and out.get('p13b_l2vo_n_pairs', -1)==out.get('p13b_l2vo_n_evaluated', -2))
    out['p13b_strict_screened']=bool(out['p13b_screened'] and out['p13b_ablation_complete'])
    return out
