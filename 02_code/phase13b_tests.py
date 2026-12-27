"""Data-dependent regression tests; uses the checksum-verified v0.13.0 archive."""
import tempfile, json, unittest, copy
from pathlib import Path
import numpy as np
import pandas as pd
import phase13b_detector as B
import phase13_detector as P13
import phase13_fitter as UW
import phase8_detector as P8
import dev_fit as F

ROOT=Path(__file__).resolve().parents[1]
class TestNoLeakage(unittest.TestCase):
    def test_witness(self):
        sid='5330615371426028416'; trial='scan_correlated_0'
        tab=pd.read_csv(ROOT/'03_validation/phase11/transfer/injection_scores.csv',dtype={'source_id':str})
        r=tab[(tab.source_id==sid)&(tab.trial==trial)].iloc[0];dat=ROOT/r.data_dir;F.D=dat
        s=F.Search(sid,1.,1.);c=P8.ccd_data(s,dat,sid)
        with np.load(ROOT/r.injection_path,allow_pickle=False) as z:f=z['G_flux'];shift=z['ccd_shift']
        p,a=P8.quality_tables(s,c)
        with tempfile.TemporaryDirectory() as tmp:
            qs=P8.create_subset(tmp,'agis',sid,p,a,25)
            fq=P8.match(f,s.p.transit_id,qs.p.transit_id);wq=qs.wa+P8.convert_shift(c,shift,qs.a.transit_id,agis=True)
            group=P8.visits(qs.a);mask=np.searchsorted(np.unique(group),group)%5!=0
            altered=wq.copy();altered[~mask]+=4*np.sin(np.arange((~mask).sum())+.4)
            self.assertTrue(np.array_equal(wq[mask],altered[mask]))
            # Full test observation field also perturbed; training remains identical.
            original,fit=B.fit_fold(qs,fq,wq[mask],mask)
            qs2=copy.copy(qs);qs2.a=qs.a.copy();qs2.a.loc[~mask,'w']+=4*np.sin(np.arange((~mask).sum())+.4)
            qs2.wa=qs.wa.copy();qs2.wa[~mask]+=4*np.sin(np.arange((~mask).sum())+.4)
            second,fit2=B.fit_fold(qs2,fq,altered[mask],mask)
            self.assertEqual(fit,fit2)
            for k in original:np.testing.assert_array_equal(original[k],second[k])
            # A training-data change must be detectable (non-degenerate test).
            modified=wq[mask]+1.5*np.sin(np.arange(mask.sum())+.3)
            third,_=B.fit_fold(qs,fq,modified,mask)
            self.assertGreater(max(np.max(np.abs(original[k]-third[k])) for k in original),1e-4)
            # Old pipeline control: starts derive from full AL data.
            tr=P13._light_tr(qs,mask);old=[]
            for v in [wq,altered]:
                full=UW.UltraWide(qs).compare(fq,v,old=qs.compare(fq,v,'joint'),max_nfev=160,n_seeds=3)
                q=P13._fit_warm_uw(tr,fq,v[mask],full)
                preds={}
                for k in ('point','ellis'):
                    ts=P8.model_shift(tr,q,k);coeff=np.linalg.lstsq(tr.Xw,(v[mask]-ts)/tr.sw,rcond=None)[0]
                    preds[k]=qs.X[~mask]@coeff+P8.model_shift(qs,q,k)[~mask]
                old.append(preds)
            delta={k:float(np.max(np.abs(old[0][k]-old[1][k]))) for k in old[0]}
            self.assertGreater(max(delta.values()),1e-3)
            print(json.dumps(dict(source_id=sid,trial=trial,n_train=int(mask.sum()),n_test=int((~mask).sum()),old_max_change_mas=delta,new_max_change_mas={k:float(np.max(np.abs(original[k]-second[k]))) for k in original},train_perturbation_max_change_mas={k:float(np.max(np.abs(original[k]-third[k]))) for k in original})),flush=True)
    def test_gate_boundaries(self):
        scan=[{'bic_minus_ellis':0.},{'bic_minus_ellis':1.}]
        sm={'bic_minus_ellis':0.}; l={'lovo_status':'evaluated','lovo_pass':True};l2={'l2vo_status':'evaluated','l2vo_pass':True}
        for cv,expected in [(dict(null_gap=9.,point_gap=-9.),True),(dict(null_gap=8.999,point_gap=-9.),False),(dict(null_gap=9.,point_gap=-9.001),False),(None,False)]:
            gate=P13.evaluate_p13_flags(True,True,True,True,True,True,cv,scan,sm,l,l2)
            self.assertEqual(gate['p13_screened'],expected)
    def test_fold_geometry_rank(self):
        # A real witness above tests predictions. API refuses insufficient AL rows.
        from types import SimpleNamespace
        self.assertIsNone(B.training_geometry(SimpleNamespace(a=pd.DataFrame({'x':[1,2]})),np.array([True,False])))
if __name__=='__main__':unittest.main(verbosity=2)
