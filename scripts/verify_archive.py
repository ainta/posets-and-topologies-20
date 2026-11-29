"""Verify an exported T(20) checkpoint archive without AWS credentials."""
import hashlib
import json
import sys
import zipfile
from collections import defaultdict

POPULATIONS={7:2045,8:16999,9:183231,10:2567284,11:46749427}
OFFSET=2056724075638691818203619612070685069974714
COUNTER="6895d4678b7e1a3062e1105181a85dee98b1ab0db49f21b8d906b840b2b0ec4d"

def verify(archive):
    with zipfile.ZipFile(archive) as data:
        encoded=data.read("plan.json")
        plan=json.loads(encoded)
        groups=plan["groups"]
        report=json.loads(data.read("result.json"))
        manifest=hashlib.sha256(encoded).hexdigest()
        if manifest!=report["plan_sha256"] or plan["counter"]!=COUNTER or report["counter_sha256"]!=COUNTER:
            raise ValueError("counter or manifest fingerprint mismatch")
        if plan["factor"]!=1140 or int(plan["offset"])!=OFFSET:
            raise ValueError("target reduction constants differ")
        if (report["factor"]!=1140 or int(report["offset"])!=OFFSET
                or report["parent_fingerprints"]!=plan["corpus"]
                or plan["populations"]!={str(n):v for n,v in POPULATIONS.items()}):
            raise ValueError("reported inputs differ from the manifest")
        replays={}
        if "independent-group-check.json" in data.namelist():
            replay=json.loads(data.read("independent-group-check.json"))
            gid=replay["group"]
            if replay["jobs"]!=groups[gid] or len(replay["results"])!=len(groups[gid]):
                raise ValueError("group replay differs from manifest")
            for index,result in enumerate(replay["results"]):
                replays[gid,index]=result
        if "independent-family-check.json" in data.namelist():
            for replay in json.loads(data.read("independent-family-check.json")):
                gid,index=replay["group"],replay["index"]
                if replay["task"]!=groups[gid][index]:
                    raise ValueError("family replay differs from manifest")
                replays[gid,index]=replay["result"]
        seen=set(); coverage=defaultdict(list); numerators=defaultdict(int)
        with data.open("receipts.jsonl") as receipts:
            for line in receipts:
                gid,digest,values=json.loads(line)
                if gid in seen or not 0<=gid<len(groups) or digest!=manifest:
                    raise ValueError("duplicate or invalid checkpoint identity")
                seen.add(gid)
                if len(values)!=len(groups[gid]):raise ValueError("incomplete checkpoint")
                for index,((term,n,start,count),(actual,num,den)) in enumerate(zip(groups[gid],values)):
                    replay=replays.pop((gid,index),None)
                    if replay is not None and replay!=[actual,num,den]:
                        raise ValueError("Mac replay differs from cloud receipt")
                    expected=60**(17-n) if term=="chain" else 1
                    if actual!=count or num<0 or den!=expected:
                        raise ValueError("invalid batch output")
                    coverage[term,n].append((start,count))
                    numerators[term,n]+=num
        if len(seen)!=len(groups):raise ValueError("missing receipts")
        if replays or report["checkpoints"]!=len(groups) or report["tasks"]!=sum(map(len,groups)):
            raise ValueError("reported batch coverage differs from receipts")
        keys={(t,n) for t in ("pair","chain") for n in POPULATIONS}|{("width6",11),("width7",10)}
        if set(numerators)!=keys:raise ValueError("missing family or size")
        components=defaultdict(int)
        details=[]
        for (term,n),ranges in coverage.items():
            end=0
            for start,count in sorted(ranges):
                if start!=end or count<=0:raise ValueError("overlap or gap")
                end+=count
            if end!=POPULATIONS[n]:raise ValueError("wrong population")
            divisor=60**(17-n) if term=="chain" else 1
            contribution,remainder=divmod(numerators[term,n],divisor)
            if remainder:raise ValueError("nonintegral count")
            components[term]+=contribution
            details.append(dict(term=term,parent_size=n,parents=end,numerator=str(numerators[term,n]),
                                denominator=str(divisor),value=str(contribution)))
        if sorted(details,key=lambda row:(row["term"],row["parent_size"]))!=report["details"]:
            raise ValueError("per-family totals differ from reported values")
        value=OFFSET+1140*sum(components.values())
        if value!=int(report["T20"]) or dict(components)!={k:int(v) for k,v in report["terms"].items()}:
            raise ValueError("reported result differs from independent reduction")
        return value

if __name__=="__main__":
    print("T(20) =",verify(sys.argv[1]))
