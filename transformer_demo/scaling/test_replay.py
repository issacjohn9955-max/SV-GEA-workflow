"""Integration checks against the frozen observed panel used in both releases."""
import unittest

import numpy as np

from src.common import CFG, PRIVATE, load_panel
from .evaluate import evidence_rows, validation_rows
from .train import make_windows, partitions, sequence


class TestJointReplay(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.panel=load_panel()
        cls.train, cls.valid, cls.test=partitions(cls.panel)

    def test_frozen_test_and_nested_kinship_splits(self):
        self.assertEqual(len(self.valid),102)
        self.assertEqual(len(self.test),227)
        self.assertEqual([len(self.train[k]) for k in ("baseline","medium","large")],[1051,1111,1176])
        np.testing.assert_array_equal(self.test,np.flatnonzero(self.panel["split"]=="test"))
        a,b,c=[set(self.train[k]) for k in ("baseline","medium","large")]
        self.assertTrue(a < b < c)
        components=self.panel["component"]
        self.assertTrue(set(components[self.train["large"]]).isdisjoint(components[self.valid]))
        self.assertTrue(set(components[self.train["large"]]).isdisjoint(components[self.test]))

    def test_extended_windows_cover_each_site_once(self):
        chr_id=self.panel["chrom"]
        for size in (64,128,256):
            w=make_windows(chr_id,size)
            self.assertEqual(w.shape[1],size)
            self.assertTrue(all(len(np.unique(chr_id[r[r>=0]]))==1 for r in w))
            np.testing.assert_array_equal(w[w>=0],np.arange(len(chr_id)))

    def test_original_masks_replay(self):
        base=sequence(self.panel,self.train["baseline"],CFG["context"])
        prev=np.flatnonzero(self.panel["split"]=="valid")
        self.assertEqual(len(validation_rows(base,prev,prev)),694980)
        current = validation_rows(base,prev,self.valid)
        self.assertEqual(len(current),313955)
        np.testing.assert_array_equal(current[:,3],self.panel["gt"][current[:,0],current[:,1]])
        with np.load(PRIVATE/"main_predictions.npz") as archive:
            calls=evidence_rows(archive,self.panel["gt"],self.test)
        self.assertEqual(len(calls),691907)


if __name__=="__main__":
    unittest.main()
