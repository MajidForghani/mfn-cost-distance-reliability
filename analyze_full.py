"""Rebuild final-study statistics and manuscript tables/figure from frozen V2 outputs.
Usage: python analyze_full.py RESULTS_ROOT OUTPUT_DIR --code CODE_DIR
RESULTS_ROOT contains results_main_v2, results_ablation_v2, results_generators_v2.
Requires pandas, numpy and matplotlib. No experimental solver is executed.
"""
import argparse, hashlib, json, math
from pathlib import Path
import pandas as pd
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

METHOD={'our-rec':'Our-REC','our-cat':'Our-CAT','ab-q-full':'Q-Full','xu24':'Xu-2024','xu24-cf':'Xu-CF','xu24-ci':'Xu-CI','xu21':'Xu-2021','xu21-d':'Xu21-D','niu22':'Niu-2022','niu22-df':'Niu22-DF','joint-ref':'Joint-REF','ab-fb-dense':'FB-Dense','ab-fb-inc':'FB-Inc','ab-q-inc':'Q-Inc','ab-cat-raw':'CAT-Raw','ab-cat-bound':'CAT-Bound','ab-cat-path':'CAT-Path','ab-rec-raw':'REC-Raw','ab-rec-reduced':'REC-Reduced','cat':'CAT','fb':'FB','knuth-q':'Q'}
SUITES=['joint_dag','distance_only','cost_only','general']; TITLE=dict(zip(SUITES,['Joint constraints','Distance only','Cost only','General networks']))
ORDER=['our-rec','our-cat','ab-q-full','xu24-cf','xu24-ci','xu21-d','niu22-df','xu24','xu21','niu22','joint-ref']

def digest(x):return hashlib.sha256(json.dumps(x,sort_keys=True,separators=(',',':')).encode()).hexdigest()
def load(root,study,code):
 p=root/f'results_{study}_v2'; manifest=json.loads((p/'manifest.json').read_text()); rows=pd.read_csv(p/'results.csv'); plan=[json.loads(x) for x in (p/'plan.jsonl').read_text().splitlines()]; inst=[json.loads(x) for x in (p/'instances.jsonl').read_text().splitlines()]; lookup={x['id']:{k:v for k,v in x.items() if k!='study'} for x in inst}; P=pd.DataFrame(plan)
 assert len(rows)==len(P) and rows.job_id.is_unique and P.job_id.is_unique and set(rows.job_id)==set(P.job_id)
 for k in ('study','suite','case_id','method','repeat'):assert rows.set_index('job_id')[k].sort_index().equals(P.set_index('job_id')[k].sort_index())
 assert set(rows.status)<= {'ok','timeout','error'}
 for j in plan:assert j['job_id']==digest([j['study'],j['case_id'],j['method'],j['repeat']])[:24]
 jobs=[dict(study=j['study'],case=lookup[j['case_id']],method=j['method'],repeat=j['repeat'],job_id=j['job_id']) for j in plan];assert digest(jobs)==manifest['plan_digest']
 if code is not None:
  assert all(hashlib.sha256((code/k).read_bytes()).hexdigest()==v for k,v in manifest['code'].items())
 if study!='generators':
  keys=['suite','n','E','M','L','C','undirected','d','lam','B'];assert len({digest([x[k] for k in keys]) for x in inst})==len(inst)
 ok=rows[rows.status=='ok']; assert ok.elapsed_s.gt(0).all() and ok.output_digest.notna().all() and ok.output_count.notna().all();assert (ok.groupby('case_id').output_digest.nunique()<=1).all();assert (ok.groupby('case_id').output_count.nunique()<=1).all()
 expected=ok[ok.expected_count.notna()];assert (expected.output_count==expected.expected_count).all()
 group=ok.groupby(['suite','case_id','method']); med=group.elapsed_s.median().rename('time').to_frame();med['completed']=group.size();med['output']=group.output_count.first();med=med[med.completed==manifest['repeats']].reset_index()
 cov=rows.groupby(['suite','case_id','method']).size();assert cov.eq(manifest['repeats']).all()
 return rows,pd.DataFrame(inst),med,manifest

def latex_table(out,name,header,rows,alignment):
 text='\\begin{tabular}{'+alignment+'}\n\\hline\n'+' & '.join(header)+' \\\\\n\\hline\n'+'\n'.join(' & '.join(map(str,r))+' \\\\' for r in rows)+'\n\\hline\n\\end{tabular}\n';(out/name).write_text(text)

def main():
 ap=argparse.ArgumentParser();ap.add_argument('root',type=Path);ap.add_argument('output',type=Path);ap.add_argument('--code',type=Path);args=ap.parse_args();out=args.output;out.mkdir(parents=True,exist_ok=True)
 allrows={};inst={};med={};manifest={}; audit=[]; allcov=[]; pairs=[]; profiles=[]; sizes=[]
 for study in ('main','ablation','generators'):
  R,I,T,M=load(args.root,study,args.code);allrows[study]=R;inst[study]=I;med[study]=T;manifest[study]=M
  S=R[R.status=='ok'];a=dict(study=study,cases=len(I),jobs=len(R),ok=len(S),timeout=int(R.status.eq('timeout').sum()),error=int(R.status.eq('error').sum()),missing=0,unsolved_cases=len(I)-S.case_id.nunique(),one_successful_method=int(S.groupby('case_id').method.nunique().eq(1).sum()),below_10ms=int(S.elapsed_s.lt(.01).sum()),batched=int(S.batch_count.gt(1).sum()),parent_hours=R.parent_wall_s.sum()/3600);audit.append(a)
  for (suite,method),g in R.groupby(['suite','method']):
   u=T[(T.suite==suite)&(T.method==method)];allcov.append(dict(study=study,suite=suite,method=method,planned=g.case_id.nunique(),solved=len(u),median_s=u.time.median(),max_s=u.time.max()))
  for suite,g in R.groupby('suite'):
   ids=sorted(g.case_id.unique());methods=sorted(g.method.unique());wide=T[T.suite==suite].pivot(index='case_id',columns='method',values='time').reindex(index=ids,columns=methods); best=wide.min(axis=1)
   for method in methods:
    ratios=(wide[method]/best).dropna();
    for tau in [1,1.1,1.25,1.5,2,3,5,10,20,50,100,200,500,1000]:profiles.append(dict(study=study,suite=suite,method=method,tau=tau,rho=float(ratios.le(tau).sum()/len(ids)),denominator=len(ids)))
    for ref in methods:
     if method==ref:continue
     p=wide[[method,ref]].dropna()
     for cut in (0,.01,.1,1):
      u=p[p.min(axis=1)>=cut];pairs.append(dict(study=study,suite=suite,method=method,reference=ref,threshold=cut,paired=len(u),speedup=float(np.exp(np.log(u[ref]/u[method]).mean())) if len(u) else np.nan,wins=int(u[method].lt(u[ref]).sum())))
   if study!='generators':
    v=S[S.suite==suite].groupby('case_id').output_count.first(); sizes.append(dict(study=study,suite=suite,planned=len(ids),known=len(v),empty=int(v.eq(0).sum()),singleton=int(v.eq(1).sum()),output_2_9=int(v.between(2,9).sum()),output_10_99=int(v.between(10,99).sum()),output_100_999=int(v.between(100,999).sum()),output_1000_9999=int(v.between(1000,9999).sum()),output_10000_plus=int(v.ge(10000).sum()),median=v.median(),maximum=v.max()))
 pd.DataFrame(audit).to_csv(out/'audit.csv',index=False); C=pd.DataFrame(allcov);C.to_csv(out/'coverage_and_times.csv',index=False); P=pd.DataFrame(pairs);P.to_csv(out/'paired_all.csv',index=False);pd.DataFrame(profiles).to_csv(out/'profiles.csv',index=False);pd.DataFrame(sizes).to_csv(out/'boundary_sizes.csv',index=False)
 # Ensure the selected ablation subset uses exactly the main-study inputs.
 source={x['id']:x for x in inst['main'].to_dict('records')};
 for x in inst['ablation'].to_dict('records'):
  y=source[x['id']];assert all(x[k]==y[k] for k in ('n','E','M','L','C','undirected','d','lam','B'))
 both=pd.concat([allrows['main'],allrows['ablation']]); both=both[both.status=='ok'];assert both.groupby('case_id').output_digest.nunique().le(1).all()
 def coverage(study,suite,method):
  z=C[(C.study==study)&(C.suite==suite)&(C.method==method)];return '--' if z.empty else str(int(z.solved.iloc[0]))
 latex_table(out,'coverage_table.tex',['Method','Joint (577)','Distance (127)','Cost (75)','General (262)'],[[METHOD[m]]+[coverage('main',s,m) for s in SUITES] for m in ORDER],'lrrrr')
 # Main pairwise table. n and ratio are printed together; thresholds apply to both.
 def paircell(z):return f'{int(z.paired)} / {z.speedup:.2f}' if z.paired else '--'
 contrasts=[('joint_dag','our-cat'),('joint_dag','ab-q-full'),('joint_dag','xu24-cf'),('joint_dag','xu24-ci'),('joint_dag','xu21-d'),('joint_dag','niu22-df'),('distance_only','xu24'),('cost_only','niu22'),('cost_only','xu21'),('general','joint-ref')]
 latex_table(out,'paired_table.tex',['Group','Reference','All pairs','Both $\\geq$10 ms','Both $\\geq$100 ms'],[[TITLE[s],METHOD[b]]+[paircell(P[(P.study=='main')&(P.suite==s)&(P.method=='our-rec')&(P.reference==b)&(P.threshold==t)].iloc[0]) for t in (0,.01,.1)] for s,b in contrasts],'llrrr')
 # Budget progression: count known outcomes, not zero imputation for unresolved cases.
 I=inst['main'];I=I.assign(level=I.meta.map(lambda x:x.get('budget_level','unspecified'))); o=allrows['main'].query("status=='ok'").groupby('case_id').output_count.first(); I['output']=I.id.map(o);levels=['tight','witness','witness-to-relaxed-max-1/4','witness-to-relaxed-max-2/4','witness-to-relaxed-max-3/4']; labels=['Tight','Witness','$\\alpha=1/4$','$\\alpha=1/2$','$\\alpha=3/4$']; budget=[]
 for s in ['joint_dag','general']:
  for l,label in zip(levels,labels):
   q=I[(I.suite==s)&(I.level==l)];v=q.output.dropna();budget.append(dict(suite=s,level=l,planned=len(q),known=len(v),empty=int(v.eq(0).sum()),median=v.median(),maximum=int(v.max())))
 pd.DataFrame(budget).to_csv(out/'budget_sizes.csv',index=False)
 latex_table(out,'budget_table.tex',['Budget level','Known/planned','Median','Maximum'],[[label,f'{x["known"]}/{x["planned"]}',f'{x["median"]:g}',f'{x["maximum"]:,}'] for x,label in zip(budget[:5],labels)],'lrrr')
 # Compare all-network ablation contrasts on pooled paired case-level medians,
 # with the selective-minimality contrast restricted to general networks.
 A=med['ablation']; contrasts=[('ab-fb-inc','ab-fb-dense','Incremental verification'),('ab-cat-raw','ab-fb-inc','CAT in place of FB'),('ab-q-inc','ab-cat-raw','Q in place of CAT (raw)'),('ab-cat-bound','ab-cat-raw','Exact reductions'),('ab-cat-path','ab-cat-bound','Direct path generation'),('our-cat','ab-cat-path','Selective minimality'),('ab-q-full','our-cat','Q in place of CAT (full)'),('ab-rec-reduced','ab-rec-raw','Recursive reductions'),('our-rec','ab-rec-reduced','Remaining-cost bound')]; abr=[];abrows=[]
 for a,b,description in contrasts:
  q=A[A.suite=='general'] if description=='Selective minimality' else A;w=q.pivot(index='case_id',columns='method',values='time');v=w[[a,b]].dropna();c1=int(w[a].notna().sum());c0=int(w[b].notna().sum()); cells=[]
  for t in (0,.01,.1,1):
   h=v[v.min(axis=1)>=t];g=float(np.exp(np.log(h[b]/h[a]).mean())) if len(h) else np.nan;abr.append(dict(change=description,method=a,reference=b,threshold=t,paired=len(h),speedup=g,wins=int(h[a].lt(h[b]).sum()),coverage_before=c0,coverage_after=c1));cells.append(f'{len(h)} / {g:.2f}' if len(h) else '--')
  abrows.append([description,f'{c0} $\\to$ {c1}',cells[0],cells[1]])
 pd.DataFrame(abr).to_csv(out/'ablation_contrasts.csv',index=False);latex_table(out,'ablation_table.tex',['Change','Solved','All pairs','Both $\\geq$10 ms'],abrows,'lrrr')
 # Generator representative table; median of 3 repeats of same batched timing.
 G=med['generators'].pivot(index='case_id',columns='method',values='time'); n=med['generators'].groupby('case_id').output.first(); chosen=[('binary-1000-low','Binary, $h=1000$, $d=1$'),('binary1000-d2','Binary, $h=1000$, $d=2$'),('binary22-middle','Binary, $h=22$, $d=11$'),('uniform3-h12-d18','Bounds 3, $h=12$, $d=18$'),('heterogeneous-h2000-high','Mixed bounds, $h=2000$, high $d$')];
 latex_table(out,'generator_table.tex',['System','Solutions','FB','CAT','Q'],[[label,f'{int(n[i]):,}']+[f'{1000*G.loc[i,m]:,.3f}' for m in ['fb','cat','knuth-q']] for i,label in chosen],'lrrrr')
 G.assign(solutions=n).to_csv(out/'generator_medians.csv')
 # Complete empirical profiles, including all-failed cases in denominators.
 plt.rcParams.update({'font.size':9,'axes.titlesize':10,'axes.labelsize':9,'legend.fontsize':7.1,'pdf.fonttype':42})
 fig,axes=plt.subplots(2,2,figsize=(7.1,5.65),sharex=True,sharey=True,layout='constrained'); colors={'our-rec':'#0072B2','our-cat':'#009E73','ab-q-full':'#7A3E9D','xu24-ci':'#D55E00','xu24-cf':'#E69F00','xu21-d':'#555555','niu22-df':'#B04D6A','xu24':'#D55E00','xu21':'#555555','niu22':'#B04D6A','joint-ref':'#555555'};styles={'our-rec':'-','our-cat':'--','ab-q-full':':','xu24-ci':'-.','xu24-cf':'--','xu21-d':':','niu22-df':'-.','xu24':'-.','xu21':':','niu22':'-.','joint-ref':'-.'}
 for ax,s in zip(axes.flat,SUITES):
  g=allrows['main'][allrows['main'].suite==s]; ids=g.case_id.unique(); ms=g.method.unique(); T=med['main'];w=T[T.suite==s].pivot(index='case_id',columns='method',values='time').reindex(index=ids,columns=ms);best=w.min(axis=1)
  for m in ORDER:
   if m not in ms:continue
   r=np.sort((w[m]/best).dropna().to_numpy());r=r[r<=1000]; x=np.r_[1,r,1000];y=np.r_[0,np.arange(1,len(r)+1)/len(ids),len(r)/len(ids)];ax.step(x,y,where='post',label=METHOD[m],color=colors[m],linestyle=styles[m],lw=1.65 if m=='our-rec' else 1.2)
  ax.set_xscale('log');ax.set_xlim(1,1000);ax.set_ylim(0,1.025);ax.set_title(TITLE[s]+f' ($N={len(ids)}$)');ax.grid(True,alpha=.2);ax.legend(loc='lower right',ncol=2 if s=='joint_dag' else 1,framealpha=.9)
 for ax in axes[:,0]:ax.set_ylabel('Fraction of instances')
 for ax in axes[1,:]:ax.set_xlabel(r'Performance ratio $\tau$')
 fig.savefig(out/'performance_profiles.pdf',bbox_inches='tight');plt.close(fig)
 print(pd.DataFrame(audit).to_string(index=False)); print('Audit, tables, figure complete.')
if __name__=='__main__':main()
