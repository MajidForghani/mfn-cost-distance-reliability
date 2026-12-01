import csv,json,math,sys
from collections import defaultdict
from pathlib import Path
from statistics import median

def summarize(out):
    out=Path(out);rows=list(csv.DictReader((out/'results.csv').open(newline='',encoding='utf-8')));plan=[json.loads(x) for x in (out/'plan.jsonl').read_text().splitlines()];byid={r['job_id']:r for r in rows};groups=defaultdict(list);matches=defaultdict(set)
    for j in plan:
        k=(j['study'],j['suite'],j['case_id'],j['method']);r=byid.get(j['job_id']);groups[k].append(r)
        if r and r['status']=='ok':matches[k[:3]].add((r['output_count'],r['output_digest']))
    bad={k:v for k,v in matches.items() if len(v)>1};timings={};coverage=defaultdict(lambda:[0]*6)
    for k,R in groups.items():
        c=coverage[k[:2]+(k[3],)];c[0]+=1
        if k[:3] in bad:c[5]+=1
        elif any(r is None for r in R):c[4]+=1
        elif all(r['status']=='ok' for r in R):c[1]+=1;timings[k]=max(1e-9,median(float(r['elapsed_s']) for r in R))
        elif any(r['status']=='error' for r in R):c[3]+=1
        else:c[2]+=1
    def write(name,header,data):
        with (out/name).open('w',newline='',encoding='utf-8') as f:w=csv.writer(f);w.writerow(header);w.writerows(data)
    write('coverage.csv',['study','suite','method','planned','solved','timeout','error','incomplete','mismatch'],[(*k,*v) for k,v in sorted(coverage.items())]);write('mismatches.csv',['study','suite','case_id','observed_count_digest'],[(*k,json.dumps(sorted(v))) for k,v in sorted(bad.items())])
    profiles=[];pairs=[]
    for s,u in sorted({k[:2] for k in groups}):
        ms=sorted({k[3] for k in groups if k[:2]==(s,u)});ids=sorted({k[2] for k in groups if k[:2]==(s,u)})
        ids=[i for i in ids if (s,u,i) not in bad and all((s,u,i,m) in groups and all(r is not None for r in groups[s,u,i,m]) for m in ms)]
        best={i:min(timings.get((s,u,i,m),math.inf) for m in ms) for i in ids}
        for m in ms:
            rat=[timings.get((s,u,i,m),math.inf)/best[i] for i in ids if math.isfinite(best[i])]
            for tau in [1,1.1,1.25,1.5,2,3,5,10,20,50,100,200,500,1000]:profiles.append((s,u,m,tau,sum(r<=tau for r in rat)/len(ids) if ids else '',len(ids)))
            for b in ms:
                if m==b:continue
                t=[(timings[s,u,i,m],timings[s,u,i,b]) for i in ids if (s,u,i,m) in timings and (s,u,i,b) in timings]
                for cutoff in [0,.01,.1]:
                    q=[y/x for x,y in t if min(x,y)>=cutoff];pairs.append((s,u,m,b,cutoff,len(q),math.exp(sum(map(math.log,q))/len(q)) if q else ''))
    write('performance_profiles.csv',['study','suite','method','tau','rho','denominator'],profiles);write('pairwise_speedups.csv',['study','suite','method','reference','min_both_seconds','paired_cases','geomean_reference_over_method'],pairs)
    print(f'{len(rows)}/{len(plan)} job records; {len(bad)} output disagreements.');return len(bad)
if __name__=='__main__':sys.exit(bool(summarize(sys.argv[1])))
