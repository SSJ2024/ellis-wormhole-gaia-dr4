import pathlib,sys,unittest,random,collections,math
sys.path.insert(0,str(pathlib.Path(__file__).resolve().parents[1]/'02_code'))
import phase27_footprints as p
import phase25_cadence as c

def grouped(times):
    d=collections.defaultdict(list)
    for x in times:d[math.floor(x)].append(x)
    return [dict(night=n,min_mjd=min(a),max_mjd=max(a),n=len(a)) for n,a in d.items()]

class Test(unittest.TestCase):
    def test_exact_grouped_nights_match_epoch_rule(self):
        rng=random.Random(971)
        for te in [30,60,120]:
            t0=2000
            for k in range(30):
                mid=t0+55197
                times=[mid+rng.randrange(-200,201)+rng.choice([0,.1,.5,.99]) for i in range(250)]
                a=p.window(grouped(times),t0,te);b=c.independent_window(times,t0,te)
                self.assertEqual(a.pop('independent_upper_bound'),b.pop('independent_rich'));self.assertEqual(a,b)
    def test_boundary_and_duplicates(self):
        t0=2000;mid=t0+55197
        times=[mid-29,mid-1,mid-1+.5,mid+1,mid+1+.5,mid+29,mid+29+.5,mid+30,mid+30+.5,mid-30-.01]
        times+= [mid+2+.01]*100
        a=p.window(grouped(times),t0,30);b=c.independent_window(times,t0,30)
        self.assertEqual(a.pop('independent_upper_bound'),b.pop('independent_rich'));self.assertEqual(a,b)
    def test_grid_is_locked(self):
        self.assertEqual(len(p.CENTERS),81);self.assertEqual((p.CENTERS[0],p.CENTERS[-1]),(1840,3440));self.assertEqual(p.DURATIONS,(30,60,120))

if __name__=='__main__':unittest.main()
