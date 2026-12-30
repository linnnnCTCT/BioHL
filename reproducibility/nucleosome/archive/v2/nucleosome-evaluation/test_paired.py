"""Small independent checks on ties, paired direction and sampling units."""
import unittest
import numpy as np
from scipy.stats import spearmanr
from paired import ranks, assess, block_draws, chrom_draws
from outside import groups


class Checks(unittest.TestCase):
    def test_ties(self):
        a = np.array([0,0,4,4,4,1,-1])
        b = np.array([0,1,2,2,2,2,1])
        p = ranks(np.column_stack([a,b,-a]))
        np.testing.assert_allclose(p,[spearmanr(a,b).statistic,-1],atol=1e-13)

    def test_sampling(self):
        chrom = np.repeat([6,8,13,16],6)
        group = np.arange(24)//2
        for ix in block_draws(chrom,group,20):
            counts = np.bincount(ix,minlength=24).reshape(4,3,2)
            np.testing.assert_array_equal(counts[:,:,0],counts[:,:,1])
            assert np.all(counts.sum((1,2))==6)
        self.assertEqual(len(list(chrom_draws(chrom))),256)
        t = np.arange(24)
        out,b = assess(t,dict(x=t,y=-t),chrom,group,"x",sequence=True,n=19)
        np.testing.assert_allclose(out["models"]["y"]["delta_ci"]["lo"],2.)
        out,_ = assess(t,dict(x=t,y=-t),chrom,group,"x",external=True,n=19)
        np.testing.assert_allclose(out["models"]["y"]["delta"],-2.)
        assert np.allclose(b[:,0],1)

    def test_grouping(self):
        a,b,c = "A"*40,"C"*40,"AC"*20
        g = groups([a,a+b,b,"T"*40,c])
        self.assertEqual(g[:4],[0]*4)
        self.assertNotEqual(g[-1],0)


if __name__=="__main__":
    unittest.main()
