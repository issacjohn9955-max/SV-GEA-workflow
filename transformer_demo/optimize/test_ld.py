import unittest

import numpy as np

from optimize.ld import evidence_for_window


class LdEvidenceTest(unittest.TestCase):
    def test_neighbor_support_and_unobserved_tokens(self):
        g = np.repeat(np.arange(3), 60)
        x = np.column_stack((g, g, (np.arange(len(g)) % 3)))
        prior = np.full((3,3), 1/3)
        index, evidence = evidence_for_window(x,prior,2,15,80)
        self.assertEqual(int(index[0,0]),1)
        self.assertEqual(int(index[1,0]),0)
        self.assertGreater(evidence[0,0,2,2],evidence[0,0,2,0])
        np.testing.assert_array_equal(evidence[:,:,3:],0)
        self.assertFalse(np.any(index[np.arange(3),0]==np.arange(3)))

    def test_unsupported_neighbor_returns_no_evidence(self):
        x = np.array([[0,0],[1,1],[2,2]])
        _, e = evidence_for_window(x,np.full((2,3),1/3),3,15,80)
        self.assertTrue((e==0).all())
        self.assertTrue(np.isfinite(e).all())
