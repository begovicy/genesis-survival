"""Independent small-cohort oracle: direct risk sets and rational arithmetic."""
from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import random
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
from genesis import estimate, restricted_mean, load_cohorts, parse_cohorts, read_snapshot

def exact_reference(records):
    survival = Fraction(1)
    greenwood = Fraction(0)
    out = []
    for time in sorted({t for t,_ in records}):
        risk = sum(t >= time for t,_ in records)
        events = sum(t == time and e == 1 for t,e in records)
        censored = sum(t == time and e == 0 for t,e in records)
        survival *= Fraction(risk-events,risk)
        if 0 < events < risk:
            greenwood += Fraction(events,risk*(risk-events))
        out.append((time,risk,events,censored,survival,survival**2*greenwood))
    return out

class ReferenceTests(unittest.TestCase):
    def test_exact_oracle_seeded_cases(self):
        rng = random.Random(18472)
        for case in range(500):
            rows = [(rng.randrange(0,20),rng.randrange(2)) for _ in range(rng.randrange(1,81))]
            exact = exact_reference(rows)
            report = estimate(rows)
            with self.subTest(case=case):
                self.assertEqual(len(report["timeline"]),len(exact))
                for actual, (time,risk,d,c,s,v) in zip(report["timeline"],exact):
                    self.assertEqual((actual["time"],actual["at_risk"],actual["events"],actual["censored"]),(time,risk,d,c))
                    self.assertAlmostEqual(actual["survival"],float(s),places=13)
                    self.assertAlmostEqual(actual["greenwood_variance"],float(v),places=13)
                    self.assertTrue(0<=actual["survival"]<=1)
                    ci=actual["pointwise_ci95"]
                    if ci is not None:
                        self.assertTrue(0<=ci[0]<=actual["survival"]<=ci[1]<=1)
                self.assertEqual(report["median_time"],next((t for t,_,_,_,s,_ in exact if s<=Fraction(1,2)),None))
                tau=exact[-1][0]
                knots=sorted({0,tau}|{t for t,*_ in exact if t<=tau})
                area=sum((b-a)*next((row[4] for row in reversed(exact) if row[0]<=a),Fraction(1)) for a,b in zip(knots,knots[1:]))
                self.assertAlmostEqual(restricted_mean(report,tau),float(area),places=11)

    def test_median_at_half(self):
        for n in range(2,302,2):
            rows=[(t,1) for t in range(1,n+1)]
            self.assertEqual(estimate(rows)["median_time"],n//2)

    def test_bounded_read(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"fixture.csv"
            path.write_bytes(b"123456789")
            with patch("genesis.MAX_BYTES",8):
                with self.assertRaisesRegex(ValueError,"exceeds"):
                    read_snapshot(path)

    def test_malformed_records(self):
        for raw in (b"time,event,group\n1,1,A,extra\n",b"time,event,group\n1,1\n",b"time,event,group\nnan,1,A\n",b"time,event,group\n1,2,A\n",b'time,event,group\n1,1,"unterminated'):
            with self.subTest(raw=raw):
                with self.assertRaises((ValueError,__import__("csv").Error)):
                    parse_cohorts(raw)

    def test_hash_matches_analyzed_bytes(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/"fixture.csv"
            raw=b"time,event,group\r\n0,1,A\r\n2,0,A\r\n"
            path.write_bytes(raw)
            result=subprocess.run([sys.executable,str(Path(__file__).with_name("genesis.py")),str(path)],capture_output=True,text=True,check=True)
            report=json.loads(result.stdout)
            self.assertEqual(report["input_sha256"],hashlib.sha256(raw).hexdigest())
            self.assertEqual(report["groups"]["A"]["median_time"],0)
