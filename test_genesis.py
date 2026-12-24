import math
import tempfile
import unittest
from pathlib import Path
from genesis import estimate,restricted_mean,load_cohorts,analyze

class SurvivalTests(unittest.TestCase):
    def test_hand_calculated(self):
        r=estimate([(1,1),(2,0),(3,1),(4,1)])
        self.assertEqual([x["at_risk"] for x in r["timeline"]],[4,3,2,1])
        self.assertEqual([x["survival"] for x in r["timeline"]],[.75,.75,.375,0])
        self.assertEqual(r["median_time"],3)
    def test_tied_events_and_censoring(self):
        r=estimate([(1,1),(1,0),(2,1)])
        self.assertAlmostEqual(r["timeline"][0]["survival"],2/3)
        self.assertEqual(r["timeline"][1]["at_risk"],1)
    def test_all_censored(self):
        r=estimate([(1,0),(2,0)])
        self.assertIsNone(r["median_time"])
        self.assertEqual(r["timeline"][-1]["survival"],1)
        self.assertIsNone(r["timeline"][-1]["pointwise_ci95"])
    def test_variance(self):
        r=estimate([(1,1),(2,1),(3,0),(4,0)])
        self.assertAlmostEqual(r["timeline"][0]["greenwood_variance"],.75**2/12)
        self.assertAlmostEqual(r["timeline"][1]["greenwood_variance"],.25*(1/12+1/6))
    def test_interval_bounds(self):
        for row in estimate([(1,1),(2,1),(3,0),(4,1)])["timeline"]:
            ci=row["pointwise_ci95"]
            if ci:self.assertTrue(0<=ci[0]<=row["survival"]<=ci[1]<=1)
    def test_rmst(self):
        r=estimate([(1,1),(2,0),(3,1),(4,1)])
        self.assertAlmostEqual(restricted_mean(r,4),2.875)
        self.assertAlmostEqual(restricted_mean(r,1.5),1.375)
        self.assertEqual(restricted_mean(r,0),0)
        with self.assertRaises(ValueError):restricted_mean(r,5)
    def test_event_at_zero(self):
        r=estimate([(0,1),(2,0)])
        self.assertEqual(r["median_time"],0)
        self.assertEqual(restricted_mean(r,2),1)
    def test_order_independence(self):
        rows=[(2,1),(1,0),(2,0),(4,1)]
        self.assertEqual(estimate(rows),estimate(rows[::-1]))
    def test_invalid(self):
        for rows in ([],[(float("nan"),1)],[(-1,0)],[(1,True)],[(1,2)]):
            with self.assertRaises(ValueError):estimate(rows)
    def test_csv_and_groups(self):
        with tempfile.TemporaryDirectory() as d:
            p=Path(d)/"cohorts.csv"
            p.write_text("time,event,group\n1,1,A\n2,0,B\n3,0,A\n",encoding="utf-8")
            report=analyze(load_cohorts(p),tau=1)
            self.assertEqual(report["groups"]["A"]["n"],2)
            self.assertEqual(report["groups"]["B"]["n"],1)
            self.assertEqual(report["groups"]["A"]["restricted_mean_time"],1)
