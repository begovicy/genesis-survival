import unittest
from genesis import estimate,landmark
class LandmarkTests(unittest.TestCase):
    def test_step_at_event_and_censor(self):
        r=estimate([(1,1),(2,0),(3,1)])
        self.assertEqual(landmark(r,0)["survival"],1)
        self.assertAlmostEqual(landmark(r,1)["survival"],2/3)
        self.assertAlmostEqual(landmark(r,2.5)["survival"],2/3)
        self.assertEqual(landmark(r,2)["at_risk_before"],2)
        self.assertEqual(landmark(r,2)["at_risk_after"],1)
        self.assertEqual(landmark(r,3)["survival"],0)
    def test_bounds(self):
        r=estimate([(1,0)])
        for t in (-1,2,float("nan"),True):
            with self.assertRaises(ValueError):landmark(r,t)
