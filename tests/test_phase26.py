import pathlib, sys, unittest
from decimal import InvalidOperation
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'02_code'))
import phase26_archive_first as a
import phase25_cadence as c

class Check(unittest.TestCase):
    def test_integral_counts(self):
        for x in ['12022','12022.0','1.2022E4']: self.assertEqual(a.parse_count(x),12022)
        for x in ['-1','12.1','NaN','Infinity','']:
            with self.assertRaises((ValueError,InvalidOperation)): a.parse_count(x)
    def test_proper_motion(self):
        self.assertAlmostEqual(a.prop(20,60,36,0,2000,2010)[0],20.0002,places=8)
        self.assertIsNone(a.prop(20,60,51,0,2000,2010))
    def test_match(self):
        v=dict(ra='270',de='-29',ref_epoch='2015')
        g=dict(ra='270',dec='-29',ref_epoch='2015',pmra='0',pmdec='0',source_id='1',has_epoch_astrometry='True',has_epoch_photometry='True')
        self.assertEqual(a.crossmatch(v,[g],set())[1],'PROVISIONAL_MATCH')
        self.assertEqual(a.crossmatch(v,[g],{'1'})[1],'HISTORICAL_OR_PHASE25_EXCLUDED')
        self.assertEqual(a.crossmatch(v,[g,dict(g,source_id='2')],set())[1],'AMBIGUOUS_OR_MOTION')
    def test_nights_not_exposures(self):
        mid=55197+2000
        repeats=[mid-3+i/1000 for i in range(50)]
        self.assertEqual(c.independent_window(repeats,2000,30)['inside_nights'],1)
        self.assertFalse(c.independent_window(repeats,2000,30)['independent_rich'])
        times=[mid+i for i in list(range(-20,-14))+list(range(3,9))+list(range(40,50))]
        self.assertTrue(c.independent_window(times,2000,30)['independent_rich'])

if __name__=='__main__': unittest.main()
