import unittest
from genesis import estimate, landmark_contrast
class ContrastTests(unittest.TestCase):
    def test_shared_landmarks(self):
        a=estimate([(1,1),(3,0)])
        b=estimate([(2,1),(3,0)])
        r=landmark_contrast(a,b,[0,1,2,3])
        self.assertEqual([x["difference"] for x in r],[0,.5,0,0])
        self.assertEqual(r[1]["reference"]["at_risk_before"],2)
        self.assertEqual(r[1]["comparison"]["at_risk_after"],2)
    def test_common_support(self):
        a=estimate([(1,0)])
        b=estimate([(2,0)])
        with self.assertRaises(ValueError):landmark_contrast(a,b,[2])
        with self.assertRaises(ValueError):landmark_contrast(a,b,[0]*101)

    def test_cli(self):
        import subprocess,sys,json
        cmd=[sys.executable,"genesis.py","examples/synthetic.csv","--landmark","1","--reference","A","--comparison","B"]
        p=subprocess.run(cmd,capture_output=True,text=True)
        self.assertEqual(p.returncode,0,p.stderr)
        self.assertEqual(json.loads(p.stdout)["landmark_contrast"]["rows"][0]["difference"],.25)
        self.assertEqual(subprocess.run(cmd[:-1]+["A"],capture_output=True).returncode,2)
