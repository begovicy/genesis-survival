"""Kaplan-Meier survival estimation for reproducible research."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
from collections import defaultdict

VERSION = "0.1.0"
MAX_ROWS = 1_000_000

def estimate(records):
    """Records are (time, event) pairs: event=1 observed, 0 right censored."""
    counts=defaultdict(lambda:[0,0])
    n=0
    for t,event in records:
        if type(t) not in (int,float) or not 0<=t<=1e12 or not math.isfinite(t):
            raise ValueError("time must be finite and nonnegative")
        if type(event) is not int or event not in (0,1):
            raise ValueError("event must be integer 0 or 1")
        n+=1
        if n>MAX_ROWS: raise ValueError("record limit exceeded")
        counts[float(t)][event]+=1
    if not n: raise ValueError("empty cohort")
    risk=n
    survival=1.0
    greenwood=0.0
    timeline=[]
    median=None
    for t,(c,d) in sorted(counts.items()):
        if d:
            survival*=1-d/risk
            if d<risk:
                greenwood+=d/(risk*(risk-d))
        if survival<=0:
            variance=0.0
            interval=None
        elif survival>=1:
            variance=0.0
            interval=None
        else:
            variance=survival**2*greenwood
            # Log-minus-log transformed Greenwood interval, fixed 95%.
            log_s=math.log(survival)
            transform=math.log(-log_s)
            se=math.sqrt(greenwood)/abs(log_s)
            def inv(z):
                if z>709:return 0.0
                if z<-745:return 1.0
                return math.exp(-math.exp(z))
            interval=[inv(transform+1.959963984540054*se),
                      inv(transform-1.959963984540054*se)]
        if median is None and survival<=.5: median=t
        timeline.append({"time":t,"at_risk":risk,"events":d,"censored":c,
                         "survival":survival,"greenwood_variance":variance,
                         "pointwise_ci95":interval})
        risk-=c+d
    return {"n":n,"events":sum(x["events"] for x in timeline),
            "median_time":median,"timeline":timeline}

def restricted_mean(estimate_result,tau):
    if type(tau) not in (int,float) or not math.isfinite(tau) or tau<0:
        raise ValueError("tau must be finite and nonnegative")
    timeline=estimate_result["timeline"]
    if tau>timeline[-1]["time"]:
        raise ValueError("tau exceeds observed follow-up")
    prev=0.0
    survival=1.0
    terms=[]
    for row in timeline:
        t=row["time"]
        terms.append((min(t,tau)-prev)*survival)
        if t>=tau:break
        survival=row["survival"]
        prev=t
    return math.fsum(terms)

def load_cohorts(path):
    groups=defaultdict(list)
    with Path(path).open(encoding="utf-8-sig",newline="") as stream:
        reader=csv.DictReader(stream)
        if not reader.fieldnames or any(reader.fieldnames.count(c)!=1 for c in ("time","event","group")):
            raise ValueError("CSV requires unique time,event,group columns")
        for i,row in enumerate(reader,2):
            if i-1>MAX_ROWS: raise ValueError("record limit exceeded")
            try:
                if not row["group"] or not row["group"].strip():raise ValueError("empty group")
                groups[row["group"]].append((float(row["time"]),int(row["event"])))
                if len(groups)>1000:raise ValueError("group limit exceeded")
            except (TypeError,ValueError) as exc:
                raise ValueError(f"invalid CSV row {i}") from exc
    if not groups:raise ValueError("empty cohort")
    return groups

def analyze(groups,tau=None):
    results={name:estimate(rows) for name,rows in sorted(groups.items())}
    if tau is not None:
        for r in results.values():r["restricted_mean_time"]=restricted_mean(r,tau)
    return {"version":VERSION,"method":"Kaplan-Meier; pointwise log-log Greenwood CI",
            "tau":tau,"groups":results}

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("csv",type=Path)
    p.add_argument("--tau",type=float)
    p.add_argument("--output",type=Path)
    args=p.parse_args(argv)
    try:
        before=hashlib.sha256(args.csv.read_bytes()).hexdigest() if args.csv.stat().st_size<=100_000_000 else None
        if before is None:raise ValueError("CSV exceeds 100 MB")
        result=analyze(load_cohorts(args.csv),args.tau)
        if hashlib.sha256(args.csv.read_bytes()).hexdigest()!=before:raise ValueError("input changed")
        result["input_sha256"]=before
        report=json.dumps(result,indent=2,allow_nan=False)+"\n"
        if args.output:
            with args.output.open("x",encoding="utf-8",newline="\n") as stream:stream.write(report)
        else:print(report,end="")
        return 0
    except (ValueError,TypeError,OSError,csv.Error,OverflowError) as exc:
        print(f"genesis: {exc}",file=sys.stderr)
        return 2

if __name__=="__main__":
    sys.exit(main())
