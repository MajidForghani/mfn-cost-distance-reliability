"""Sequential isolated-process runner; portable hard timeouts and resumable CSV."""
import argparse,csv,hashlib,json,os,platform,random,subprocess,sys,time
from dataclasses import asdict
from pathlib import Path
from algorithms import Instance,solve,CONFIGS,metrics
from instances import build,ablation_cases,generator_cases,SEED
from generators import fb,knuth_q
from cat_generator import cat

def digest(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def count(U,d):
    if d<0 or d>sum(U):return 0
    d=min(d,sum(U)-d);a=[1]+[0]*d
    for u in U:
        b=[];s=0
        for i in range(d+1):
            s+=a[i]
            if i>u:s-=a[i-u-1]
            b.append(s)
        a=b
    return a[d]
def single(j):
    m=j['method'];x=j['case']
    if j['study']=='generators':
        U=x['bounds'];d=x['d'];expected=count(U,d);n=w=c=changes=0
        def change(i,delta):
            nonlocal w,changes
            w+=(i+1)*delta;changes+=1
        gen={'fb':fb,'knuth-q':knuth_q,'cat':cat}[m];t=time.perf_counter();cpu=time.process_time()
        for _ in gen(U,d,change):n+=1;c+=w
        elapsed=time.perf_counter()-t;cpu=time.process_time()-cpu
        assert n==expected
        return dict(status='ok',elapsed_s=elapsed,cpu_s=cpu,output_count=n,output_digest=digest([n,c]),coordinate_changes=changes,expected_count=expected)
    I=Instance(**x)
    if m.startswith('niu22'):import niu22
    t=time.perf_counter();cpu=time.process_time();A,st=solve(I,m);elapsed=time.perf_counter()-t;cpu=time.process_time()-cpu
    key=hashlib.sha256()
    for X in sorted(A):key.update((','.join(map(str,X))+'\n').encode())
    return dict(status='ok',elapsed_s=elapsed,cpu_s=cpu,output_count=len(A),output_digest=key.hexdigest(),**st)
def worker(j):
    # Fresh independent solves in a batch; only measured solve times are averaged.
    # No cached paths or results. Preserve first solve's counters and digest.
    first=single(j); total=first['elapsed_s']; cpu=first['cpu_s']; n=1
    if total<0.01:
        while total<0.15 and n<256:
            other=single(j)
            if (other['output_count'],other['output_digest'])!=(first['output_count'],first['output_digest']):
                raise AssertionError('within-batch output disagreement')
            total+=other['elapsed_s'];cpu+=other['cpu_s'];n+=1
    first.update(elapsed_s=total/n,cpu_s=cpu/n,batch_count=n,batch_solve_seconds=total)
    return first
MAIN={'joint_dag':['our-cat','our-rec','ab-q-full','xu24-cf','xu24-ci','xu21-d','niu22-df'],'distance_only':['our-cat','our-rec','ab-q-full','xu24'],'cost_only':['our-cat','our-rec','ab-q-full','xu21','niu22'],'general':['our-cat','our-rec','ab-q-full','joint-ref']}
def compatible(I,m):
    if m in CONFIGS or m=='joint-ref':return True
    if not I.dag:return False
    if m=='xu24':return I.nonbinding_budget
    if m in ('xu21','niu22'):return I.nonbinding_distance
    return m in ('xu24-cf','xu24-ci','xu24-ci-q','xu21-d','niu22-df','fk19-d-model')
def main():
    p=argparse.ArgumentParser();p.add_argument('--study',choices=['main','ablation','generators','all'],default='main');p.add_argument('--profile',choices=['smoke','pilot','full'],default='pilot');p.add_argument('--repeats',type=int,default=1);p.add_argument('--timeout',type=float,default=60);p.add_argument('--seed',type=int,default=SEED);p.add_argument('--topology-reps',type=int);p.add_argument('--output',required=True);p.add_argument('--methods');p.add_argument('--resume',action='store_true');a=p.parse_args()
    if a.repeats<1 or a.timeout<=0 or (a.topology_reps is not None and a.topology_reps<1):p.error('positive limits required')
    requested=a.methods.split(',') if a.methods else None
    known=set(CONFIGS)|{m for v in MAIN.values() for m in v}|{'xu24-ci-q','fk19-d-model','fb','knuth-q','cat'}
    if requested and set(requested)-known:p.error('unknown method')
    studies=['main','ablation','generators'] if a.study=='all' else [a.study];jobs=[];cases=[]
    X=build(a.profile,a.seed,a.topology_reps) if any(s!='generators' for s in studies) else []
    for study in studies:
        if study=='generators':items=[(x,['fb','knuth-q','cat']) for x in generator_cases(a.profile)]
        else:items=[(asdict(I),[m for m in requested if compatible(I,m)] if requested else MAIN[I.suite] if study=='main' else list(CONFIGS)) for I in (X if study=='main' else ablation_cases(X,a.profile))]
        for x,ms in items:
            cases.append(dict(study=study,**x))
            for m in ms:
                if requested and m not in requested:continue
                for r in range(a.repeats):jobs.append(dict(study=study,case=x,method=m,repeat=r,job_id=digest([study,x['id'],m,r])[:24]))
    if not jobs:p.error('no compatible jobs')
    random.Random(a.seed+999).shuffle(jobs)
    import importlib.metadata as md
    try:nx=md.version('networkx')
    except md.PackageNotFoundError:nx=None
    if any(j['method'].startswith('niu22') for j in jobs) and nx is None:p.error('install requirements.txt first')
    config=dict(timing_protocol='v2: first <10ms, target 150ms measured solve time, max 256 fresh solves; mean within batch',study=a.study,profile=a.profile,repeats=a.repeats,timeout=a.timeout,seed=a.seed,topology_reps=a.topology_reps,methods=requested,python=sys.version,networkx=nx,platform=platform.platform(),processor=platform.processor(),cpu_count=os.cpu_count(),plan_digest=digest(jobs),code={f.name:hashlib.sha256(f.read_bytes()).hexdigest() for f in sorted(Path(__file__).resolve().parent.glob('*.py'))})
    out=Path(a.output);out.mkdir(parents=True,exist_ok=True);manifest=out/'manifest.json';raw=out/'results.csv';done=set()
    if manifest.exists():
        if not a.resume or json.loads(manifest.read_text())!=config:p.error('existing directory: use identical settings with --resume, or new output')
        if raw.exists():
            with raw.open(newline='',encoding='utf-8') as f:done={r['job_id'] for r in csv.DictReader(f)}
    else:
        if raw.exists():p.error('results exist without manifest')
        manifest.write_text(json.dumps(config,indent=2));(out/'instances.jsonl').write_text(''.join(json.dumps(x)+'\n' for x in cases));(out/'plan.jsonl').write_text(''.join(json.dumps(dict(job_id=j['job_id'],study=j['study'],case_id=j['case']['id'],suite=j['case']['suite'],method=j['method'],repeat=j['repeat']))+'\n' for j in jobs))
    fields=['job_id','study','case_id','suite','family','method','repeat','status','elapsed_s','cpu_s','parent_wall_s','batch_count','batch_solve_seconds','output_count','output_digest','expected_count','n','m','d','lam','B','h','error']+list(metrics())+['flow_solves','initial_boxes','distance_tests','distance_search_states']
    print(f'{len(jobs)} jobs; {len(done)} recorded',flush=True)
    with raw.open('a',newline='',encoding='utf-8') as f:
        w=csv.DictWriter(f,fields)
        if raw.stat().st_size==0:w.writeheader();f.flush()
        for k,j in enumerate(jobs,1):
            if j['job_id'] in done:continue
            x=j['case'];t=time.perf_counter()
            try:
                z=subprocess.run([sys.executable,str(Path(__file__).resolve()),'--worker'],input=json.dumps(j),capture_output=True,text=True,timeout=a.timeout)
                res=json.loads(z.stdout) if z.returncode==0 else dict(status='error',error=z.stderr[-4000:])
            except subprocess.TimeoutExpired:res=dict(status='timeout',error='hard subprocess timeout')
            except Exception as e:res=dict(status='error',error=repr(e))
            wall=time.perf_counter()-t
            w.writerow(dict(job_id=j['job_id'],study=j['study'],case_id=x['id'],suite=x['suite'],family=x.get('family'),method=j['method'],repeat=j['repeat'],parent_wall_s=wall,n=x.get('n'),m=len(x['E']) if 'E' in x else None,d=x['d'],lam=x.get('lam'),B=x.get('B'),h=len(x['bounds']) if 'bounds' in x else None,**res));f.flush();os.fsync(f.fileno());print(f"[{k}/{len(jobs)}] {x['id']} {j['method']} {res['status']} {wall:.3f}s",flush=True)
    from summarize import summarize
    summarize(out)
if __name__=='__main__':
    if sys.argv[1:]==['--worker']:print(json.dumps(worker(json.load(sys.stdin))))
    else:main()
