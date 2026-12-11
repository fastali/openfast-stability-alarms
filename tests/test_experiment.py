import unittest
import numpy as np
from experiment import field_matrix, sensor, parse_outb, validate_case, FS, NC

class Benchmark(unittest.TestCase):
    def test_matrix_no_leakage(self):
        groups = field_matrix('main')
        seeds = {g['seed'] for g in groups if g['split']=='calibration'}
        test = {g['seed'] for g in groups if g['split']=='test'}
        self.assertEqual((len(seeds), len(test), len(seeds & test)), (8, 12, 0))
        self.assertEqual(sum(len(g['masses']) for g in groups), 552)
        self.assertEqual(len({g['id'] for g in groups}), len(groups))

    def test_frontend_known_tones_and_static_gravity(self):
        n = np.arange(FS*120); t = n/FS
        x = np.column_stack((.01*np.sin(2*np.pi*.2*t)+.04*np.sin(2*np.pi*9*t),np.zeros(n.size),np.full(n.size,9.80665)))
        d = sensor(x, 42)
        def amplitude(v,f):
            time = np.arange(len(v))/10
            s = slice(100,-100)
            return 2*abs(np.mean(v[s]*np.exp(-2j*np.pi*f*time[s])))
        self.assertAlmostEqual(amplitude(d['ideal10'][:,0],.2),.01,delta=.0001)
        self.assertLess(amplitude(d['ideal10'][:,0],1),.0002)
        np.testing.assert_allclose(d['ideal10'][:,2],9.80665,atol=.0001)
        self.assertTrue(np.all(np.isfinite(d['mems10'])))
        np.testing.assert_array_equal(d['mems10'],sensor(x,42)['mems10'])
        err1=np.std((d['mems10']-d['ideal10'])[100:-100])
        err16=np.std((d['avg16']-d['ideal10'])[100:-100])
        self.assertLess(err16, err1/2)
        tilt=np.deg2rad(.1)
        tilted=x.copy(); tilted[:,0]+=9.80665*np.sin(tilt); tilted[:,2]=9.80665*np.cos(tilt)
        dt=sensor(tilted,42)
        self.assertAlmostEqual(np.mean(dt['ideal10'][:,0]-d['ideal10'][:,0]),.017116,places=5)

if __name__=='__main__': unittest.main()
