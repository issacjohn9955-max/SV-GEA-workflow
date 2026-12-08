import unittest

import numpy as np
import torch

from src.common import CFG, MASK, NA, PAD
from src.data.sequence import Sequences
from src.evaluation.benchmark import metric_dosage, metrics, sums
from src.models.encoder import Encoder


class DemoChecks(unittest.TestCase):
    def setUp(self):
        self.panel = dict(gt=np.array([[0,1,NA,2],[1,2,0,0]]),windows=np.array([[0,1,2,3,-1]]),
                          chrom=np.ones(4,dtype=int), bp=np.array([10,20,30,100]), kind=np.zeros(4,dtype=int),
                          gap=np.array([0,10,10,70]),sv_length=np.array([-60,-120,-90,-66]))
        self.seq = Sequences(self.panel,[0])
        torch.set_num_threads(1)

    def test_masks_keep_na_and_padding_invariant(self):
        for mechanism in range(5):
            x,y,hold = self.seq.get(np.array([0,1]),np.array([0,0]),mechanism,np.random.default_rng(12))
            self.assertTrue(np.all(x[hold]==MASK))
            self.assertTrue(np.all(y[hold]<NA))
            self.assertTrue(np.all(x[y==NA]==NA))
            self.assertTrue(np.all(x[:,4]==PAD))

    def test_pad_keys_have_zero_attention(self):
        x,metadata=self.seq.tensors(self.seq.g[:,0],np.array([0,0]),torch.device("cpu"))
        model=Encoder(CFG).eval()
        with torch.inference_mode():
            logits,hidden,pool,weights=model(x,metadata,capture=True)
            fast=model(x,metadata)[0]
        self.assertEqual(tuple(pool.shape),(2,CFG["hidden"]))
        self.assertTrue(torch.all(weights[0][...,-1]==0))
        self.assertTrue(torch.allclose(logits,fast,atol=1e-6))
        self.assertTrue(torch.all(hidden[:,-1]==0))

    def test_constant_dosage_r2_and_nonref_union(self):
        truth=np.array([[0,0,0,0],[1,0,0,1],[2,0,0,2],[3,0,0,2]])
        probability=np.tile(np.array([.1,.2,.7],dtype="f"),(4,1))
        raw,_,_,_=sums(truth,probability)
        stats=raw.sum(0)
        self.assertTrue(np.isnan(metric_dosage(stats[None,:])[0]))
        np.testing.assert_allclose(metrics(stats)["nrc"],[.5])
