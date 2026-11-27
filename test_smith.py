import unittest
import tempfile
from pathlib import Path
import numpy as np
from smith import metrics, match, sweep, trajectory, components, export_csv

class Test(unittest.TestCase):
    def test_metrics(self):
        self.assertEqual(metrics(50,50)[0],0)
        self.assertAlmostEqual(metrics(100,50)[1],2)
        self.assertAlmostEqual(metrics(100,50)[2],9.542425,places=5)
    def test_matching(self):
        for z in [25+30j,100-20j,50+10j,50+0j,10-80j,200+100j]:
            for order,x,b in match(z,50):
                zin=1/(1/(z+1j*x)+1j*b) if order=='series_then_shunt' else 1/(1/z+1j*b)+1j*x
                self.assertAlmostEqual(abs(zin-50),0,places=8)
    def test_sweep(self):
        for z in [25+30j,100-20j,50+0j]:
            for sol in match(z,50):
                g=sweep(z,50,100e6,sol,np.array([50e6,100e6,150e6]))
                self.assertLess(abs(g[1]),1e-12)
                self.assertTrue(np.all(abs(g)<=1+1e-12))
    def test_trajectory(self):
        for z in [25+30j,100-20j]:
            for sol in match(z,50):
                a,b=trajectory(z,50,sol)
                self.assertAlmostEqual(abs(a[0]-metrics(z,50)[0]),0)
                self.assertAlmostEqual(abs(a[-1]-b[0]),0)
                self.assertAlmostEqual(abs(b[-1]),0)
    def test_components(self):
        c,d=components(('series_then_shunt',-5,.02),100e6)
        self.assertEqual(c[0],'C'); self.assertEqual(d[0],'C')
        self.assertAlmostEqual(c[1],318.309886e-12)
    def test_edge_cases(self):
        self.assertEqual(match(10j,50),[])
        self.assertEqual(len(match(50,50)),1)
        self.assertTrue(np.isinf(metrics(0,50)[1]))
        for z,z0 in [(-1,50),(50,0),(complex('nan'),50)]:
            with self.assertRaises(ValueError): metrics(z,z0)
    def test_csv(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/'sweep.csv'; export_csv(p,[1e8],[0j]); lines=p.read_text().splitlines()
            self.assertEqual(len(lines),2); self.assertIn('return_loss_db',lines[0])

if __name__=='__main__': unittest.main()
