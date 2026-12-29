"""Standard-library tests for frozen Phase 24 coverage bookkeeping."""
import importlib.util, pathlib, unittest
path=pathlib.Path(__file__).resolve().parents[1]/'02_code/phase24_independent.py'
spec=importlib.util.spec_from_file_location('phase24',path)
m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)

class CoverageTest(unittest.TestCase):
    def test_distinct_nights_and_quality(self):
        def row(t,flag='0',err='.01'): return {'mjd':str(t),'mag':'18','magerr':err,'catflags':flag}
        r=[row(t) for t in range(90,110)]+[row(96.4),row(97.2,'1'),row(150,err='0')]+[row(t) for t in range(20,32)]
        d=m.counts(r,100,10,'mjd','magerr',lambda r:m.fl(r['catflags'])==0)
        self.assertEqual(d['inside_nights'],19)
        self.assertEqual(d['outside_nights'],12)
        self.assertTrue(d['coverage_rule_met'])
        self.assertEqual(d['clean_epochs'],33)
    def test_no_inside(self):
        d=m.counts([{'mjd':'42','mag':'18','magerr':'1'}],100,10,'mjd','magerr',lambda r:True)
        self.assertFalse(d['coverage_rule_met'])
        self.assertEqual(d['inside_nights'],0)
    def test_separation(self):
        self.assertAlmostEqual(m.separation(359.9999,0,0.0001,0),.72,places=5)
        self.assertTrue(m.separation(1,2,float('nan'),3)==float('inf'))
    def test_schema_validation(self):
        with self.assertRaises(ValueError):m.read_csv(b'<html>failure</html>',['oid','mjd'])
        self.assertEqual(m.read_csv(b'oid,mjd\n',['oid','mjd']),[])
        self.assertEqual(m.read_csv(b'oid,mjd\n4050409594816751616,1\n',['oid','mjd'])[0]['oid'],'4050409594816751616')
if __name__=='__main__': unittest.main()
