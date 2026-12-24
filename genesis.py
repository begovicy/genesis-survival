"""Kaplan-Meier survival estimation for reproducible research."""
import argparse
import csv
import hashlib
import io
import json
import math
from pathlib import Path
import sys
from collections import defaultdict

VERSION = "0.2.0"
MAX_ROWS = 1_000_000
MAX_BYTES = 100_000_000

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
            survival*=(risk-d)/risk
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
        if median is None and (survival<=.5 or math.isclose(survival,.5,rel_tol=0,abs_tol=1e-12)): median=t
        timeline.append({"time":t,"at_risk":risk,"events":d,"censored":c,
                         "survival":survival,"greenwood_variance":variance,
                         "pointwise_ci95":interval})
        risk-=c+d
    return {"n":n,"events":sum(x["events"] for x in timeline),
            "median_time":median,"timeline":timeline}

from bisect import bisect_right

def landmark(estimate_result,time):
    """Right-continuous KM survival and risk counts at a supported landmark."""
    timeline=estimate_result["timeline"]
    if type(time) not in (int,float) or not math.isfinite(time) or not 0<=time<=timeline[-1]["time"]:
        raise ValueError("landmark must be within observed follow-up")
    index=bisect_right(timeline,time,key=lambda row:row["time"])-1
    if index<0:
        return {"time":time,"survival":1.0,"at_risk_before":estimate_result["n"],
                "at_risk_after":estimate_result["n"],"pointwise_ci95":None}
    row=timeline[index]
    risk=row["at_risk"]-row["events"]-row["censored"]
    return {"time":time,"survival":row["survival"],
            "at_risk_before":row["at_risk"] if row["time"]==time else risk,
            "at_risk_after":risk,"pointwise_ci95":row["pointwise_ci95"]}

def landmark_contrast(reference,comparison,times):
    """Descriptive survival-probability differences within common follow-up."""
    if not isinstance(times,(list,tuple)) or not 1<=len(times)<=100:
        raise ValueError("provide 1 to 100 landmark times")
    result=[]
    for t in times:
        a=landmark(reference,t);b=landmark(comparison,t)
        result.append({"time":t,"reference":a,"comparison":b,
                       "difference":b["survival"]-a["survival"]})
    return result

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

def read_snapshot(path):
    # Hash and analyze exactly the same bounded byte sequence.
    with Path(path).open("rb") as stream:
        raw = stream.read(MAX_BYTES + 1)
    if len(raw) > MAX_BYTES:
        raise ValueError("CSV exceeds 100 MB")
    return raw

def parse_cohorts(raw):
    groups = defaultdict(list)
    with io.TextIOWrapper(io.BytesIO(raw), encoding="utf-8-sig", newline="") as stream:
        reader = csv.DictReader(stream, strict=True)
        if not reader.fieldnames or len(set(reader.fieldnames)) != len(reader.fieldnames) or not {"time","event","group"}.issubset(reader.fieldnames):
            raise ValueError("CSV requires unique time,event,group columns")
        for i,row in enumerate(reader,2):
            if i-1 > MAX_ROWS:
                raise ValueError("record limit exceeded")
            try:
                if None in row or any(v is None for v in row.values()):
                    raise ValueError("inconsistent row width")
                if not row["group"].strip() or len(row["group"]) > 256:
                    raise ValueError("invalid group label")
                t,event = float(row["time"]),int(row["event"])
                if not math.isfinite(t) or not 0 <= t <= 1e12 or event not in (0,1):
                    raise ValueError("invalid time or event")
                groups[row["group"]].append((t,event))
                if len(groups)>1000:
                    raise ValueError("group limit exceeded")
            except (TypeError,ValueError) as exc:
                raise ValueError(f"invalid CSV record {i}") from exc
    if not groups:
        raise ValueError("empty cohort")
    return groups

def load_cohorts(path):
    return parse_cohorts(read_snapshot(path))

def analyze(groups,tau=None,landmarks=()):
    results={name:estimate(rows) for name,rows in sorted(groups.items())}
    if tau is not None:
        for r in results.values():r["restricted_mean_time"]=restricted_mean(r,tau)
    if landmarks:
        if len(landmarks)>100:raise ValueError("maximum 100 landmarks")
        for r in results.values():r["landmarks"]=[landmark(r,t) for t in landmarks]
    return {"version":VERSION,"method":"Kaplan-Meier; pointwise log-log Greenwood CI",
            "tau":tau,"groups":results}

def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("csv",type=Path)
    p.add_argument("--tau",type=float)
    p.add_argument("--landmark",type=float,action="append",default=[])
    p.add_argument("--reference",help="reference group for descriptive landmark contrasts")
    p.add_argument("--comparison",help="comparison group; requires --reference and --landmark")
    p.add_argument("--output",type=Path)
    args=p.parse_args(argv)
    try:
        raw=read_snapshot(args.csv)
        result=analyze(parse_cohorts(raw),args.tau,args.landmark)
        if args.reference is not None or args.comparison is not None:
            groups=result["groups"]
            if args.reference not in groups or args.comparison not in groups or args.reference==args.comparison:
                raise ValueError("choose two distinct existing groups")
            result["landmark_contrast"]={"reference":args.reference,"comparison":args.comparison,
                "interpretation":"descriptive probability difference, not a causal effect or hypothesis test",
                "rows":landmark_contrast(groups[args.reference],groups[args.comparison],args.landmark)}
        result["input_sha256"]=hashlib.sha256(raw).hexdigest()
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
