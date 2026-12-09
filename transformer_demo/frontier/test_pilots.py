import unittest

import numpy as np

from .gea import bh,regression_setup
from .spatial import MECH,rows_for
from scaling.train import sequence
from src.common import load_panel
from src.training.train import split_indices


class PilotTests(unittest.TestCase):
    def test_bh_threshold_and_order(self):
        np.testing.assert_array_equal(bh(np.array([.7,.001,.03,.2]),.10),[False,True,True,False])
        self.assertFalse(bh(np.array([.75,.25])).any())

    def test_gls_removes_covariates(self):
        x=np.column_stack((np.ones(9),np.arange(9)))
        f,df=regression_setup(x,np.eye(9))
        np.testing.assert_allclose(f(x),0.,atol=1e-12)
        self.assertEqual(df,6)

    def test_spatial_replay_excludes_test_blocks_and_preserves_truth(self):
        p=load_panel()
        train,valid,test=split_indices(p,"fold2")
        self.assertTrue(set(p["block"][np.r_[train,valid]]).isdisjoint(p["block"][test]))
        self.assertTrue(set(p["component"][np.r_[train,valid]]).isdisjoint(p["component"][test]))
        seq=sequence(p,train,64)
        a=rows_for(seq,test,99)
        self.assertEqual(set(a[:,2]),set(MECH))
        np.testing.assert_array_equal(a[:,3],p["gt"][a[:,0],a[:,1]])
        self.assertTrue((a[:,3]<3).all())
