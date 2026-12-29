import pathlib,sys,unittest,math
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'02_code'))
import phase25_cadence as c
import phase25_metadata as m

class TestPhase25(unittest.TestCase):
    def test_metadata_id_exact(self):
        z=m.csv_rows(b'source_id,has_epoch_astrometry,has_epoch_photometry\n4062360049432420483,true,true\n',m.FLAGS)
        self.assertEqual(z[0]['source_id'],'4062360049432420483')
        self.assertTrue(m.boolean('true'));self.assertFalse(m.boolean('0'))
        with self.assertRaises(ValueError):m.boolean('')
    def test_cadence_does_not_require_values(self):
        sid='4062360049432420483';t=2000*c.DAY_NS
        a={k:'' for k in c.AA}
        a.update(source_id=sid,transit_id='123456789012345678',obs_time_tcb='('+', '.join([str(int(t))]*10)+')',obs_time_bary_corr='0',scan_pos_angle='('+', '.join(['0']*10)+')',centroid_pos_error_al='('+', '.join(['0.3']*10)+')',ccd_proc_flags='('+', '.join(['0']*10)+')',used_by_agis_al='(true, true, true, true, true, true, true, true, true, true)',transit_proc_flags='16',multipeak='false',blended='false',agis_source_excess_noise='0.2')
        g=dict(source_id=sid,transit_id=a['transit_id'],g_obs_time='2000',g_flux_error='1',g_n_obs='9')
        rows,na,ng=c.gaia_transits([a],[g],sid)
        self.assertEqual((na,ng,len(rows)),(1,1,1));self.assertAlmostEqual(rows[0]['al_sigma_mas'],math.sqrt(.05))
        self.assertNotIn('g_flux',rows[0]);self.assertNotIn('centroid_pos_al',rows[0])
    def test_gaia_window(self):
        days=list(range(1900,1910))+[1975,1980,1985,2005,2010,2015]
        r=[dict(al_tcb_day=t,g_tcb_day=t,scan_axial_deg=5 if i%2 else 60,al_sigma_mas=.5) for i,t in enumerate(days)]
        self.assertTrue(c.g_window(r,2000,30)['gaia_rich'])
        for row in r:row['scan_axial_deg']=10
        self.assertFalse(c.g_window(r,2000,30)['gaia_rich'])
    def test_independent_window(self):
        mid=57197
        good=[mid+i for i in [-9,-8,-7,-6,-5,-4,4,5,6,7,8,9]]+list(range(mid-50,mid-40))
        self.assertTrue(c.independent_window(good,2000,30)['independent_rich'])
        self.assertFalse(c.independent_window(good[:9],2000,30)['independent_rich'])
if __name__=='__main__':unittest.main()
