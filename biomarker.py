"""Run with python biomarker.py --help."""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[var]='1'
import argparse
import json
import re
import sys
import traceback
import warnings
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import pandas as pd
from numba import set_num_threads,config
from scipy.stats import norm
from inputs import clinical, expression, design, header
from models import scan
from evaluation import repeat


def arguments():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--clinical',type=Path,required=True)
    p.add_argument('--rna',type=Path,help='one CSV/TSV or directory of *_expression_matrix files')
    p.add_argument('--out',type=Path,required=True)
    p.add_argument('--map',type=Path,help='JSON mapping of clinical fields to header names')
    p.add_argument('--cohort',help='exact cohort to run')
    p.add_argument('--audit',action='store_true',help='validate clinical inputs and optional RNA without fitting')
    p.add_argument('--no-umap',action='store_true')
    p.add_argument('--variance',choices=['mad','var'],default='mad')
    group=p.add_mutually_exclusive_group()
    group.add_argument('--log',action='store_true',help='apply log1p to nonnegative normalized values')
    group.add_argument('--scaled',action='store_true',help='allow negative transformed expression and skip abundance filtering')
    for k,v in dict(repeats=10,seed=1,min_n=30,min_events=10,min_response=60,minority=8,adjusted=1000,
                    candidates=300,trees=500,importance=1,jobs=1,mean=.1,detect=0.,fraction=.2,top=.25,alpha=.5).items():
        p.add_argument('--'+k.replace('_','-'),type=type(v),default=v)
    p.add_argument('--horizons',type=float,nargs='+',default=[1,3,5])
    a=p.parse_args()
    if not a.rna and not a.audit:
        p.error('Supply --rna or use --audit')
    if not 0<a.top<=1 or not 0<a.alpha<=1 or not 0<=a.fraction<=1 or min(a.horizons)<=0:
        p.error('Invalid fraction, alpha or horizon')
    if min(a.jobs,a.trees,a.repeats,a.candidates,a.adjusted,a.min_events)<1 or min(a.seed,a.importance)<0:
        p.error('Invalid count')
    if a.jobs>config.NUMBA_NUM_THREADS or a.min_n<10 or a.min_response<10 or a.minority<5:
        p.error(f'Use at most {config.NUMBA_NUM_THREADS} jobs, >=10 cases and minority >=5')
    if a.out.exists() and any(a.out.iterdir()):
        p.error('Output directory must be new or empty to prevent stale results')
    return a


def eligibility(c,tr,a):
    result=[]
    for cohort,d in c.groupby('cohort'):
        n=d.os_issue.eq('').sum()
        deaths=int(d.loc[d.os_issue.eq(''),'event'].sum())
        power={f'events_for_hr_{h}':int(np.ceil((norm.ppf(.975)+norm.ppf(.8))**2/(np.log(h)**2*.25))) for h in (1.5,2.)}
        result.append(dict(cohort=cohort,endpoint='survival',n=n,positive=deaths,negative=n-deaths,
                           eligible=n>=a.min_n and deaths>=a.min_events,**power))
    for (cohort,kind,agent),d in tr.groupby(['cohort','kind','agent']):
        y=d.response.dropna()
        pos=int(y.sum())
        result.append(dict(cohort=cohort,endpoint='response',kind=kind,agent=agent,n=len(y),
            positive=pos,negative=len(y)-pos,conflicts=d.response.isna().sum(),
            eligible=len(y)>=a.min_response and min(pos,len(y)-pos)>=a.minority))
    return pd.DataFrame(result).reindex(columns=['cohort','endpoint','kind','agent','n','positive','negative',
        'conflicts','eligible','events_for_hr_1.5','events_for_hr_2.0'])


def embedding(g,c,out,a):
    if a.no_umap or g.shape[1]<5:
        (out/'umap_status.txt').write_text('Disabled' if a.no_umap else 'Fewer than five candidate genes')
        return
    import umap
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    u=umap.UMAP(n_neighbors=min(15,len(g)-1),min_dist=.1,random_state=a.seed,n_jobs=1).fit_transform(g)
    c[['time','event']].assign(UMAP1=u[:,0],UMAP2=u[:,1]).to_csv(out/'umap.csv')
    fig,ax=plt.subplots(figsize=(7,5))
    for label,name in enumerate(['Censored','Death']):
        v=u[c.event.eq(label)]
        ax.scatter(*v.T,label=name,alpha=.7,s=14)
    ax.set(title=str(c.cohort.iloc[0])+' • survival-screened genes',xlabel='UMAP 1',ylabel='UMAP 2')
    ax.legend()
    fig.tight_layout()
    fig.savefig(out/'umap.png',dpi=160)
    plt.close(fig)


def run(a):
    set_num_threads(a.jobs)
    out=a.out
    out.mkdir(parents=True,exist_ok=True)
    c,tr,audit,names=clinical(a.clinical,json.loads(a.map.read_text()) if a.map else {})
    if a.cohort:
        c=c[c.cohort.eq(a.cohort)]
        tr=tr[tr.cohort.eq(a.cohort)]
        audit=audit[audit.cohort.eq(a.cohort)]
    if c.empty:
        raise ValueError('No matching clinical records')
    (out/'settings.json').write_text(json.dumps(dict(arguments=vars(a),fields=names),default=str,indent=2))
    c.to_csv(out/'clinical.csv')
    tr.to_csv(out/'treatments.csv',index=False)
    print(f'Using {names["case_id"]} as the patient ID',flush=True)
    audit.to_csv(out/'response_audit.csv',index=False)
    eligibility(c,tr,a).to_csv(out/'clinical_eligibility.csv',index=False)
    print(f'{len(c)} patients, {c.cohort.nunique()} cohorts, {c.os_issue.eq("").sum()} valid OS, {tr.response.count()} response groups',flush=True)
    if not a.rna:
        return 0
    files=([a.rna] if a.rna.is_file() else
           sorted(p for p in a.rna.glob('*') if re.search(r'_expression_matrix\.(csv|tsv|txt)(\.gz)?$',p.name,re.I)))
    if not files:
        raise ValueError('No expression matrices found')
    status,stats,all_metrics,all_candidates,matched,overlap=[],[],[],[],[],[]
    owners={}
    def error(label,exc):
        status.append(dict(task=label,status='failed',reason=str(exc)))
        with (out/'errors.log').open('a') as f:
            traceback.print_exc(file=f)
        print(label,exc,file=sys.stderr,flush=True)
    for path in files:
        try:
            ids=[s.strip() for s in header(path)[0][1:]]
            if len(set(ids))!=len(ids):
                raise ValueError('Repeated patient ID')
            known=c.index.intersection(ids)
            overlap.extend((path.name,i,i in c.index) for i in ids)
            if not len(known):
                if a.cohort and len(files)>1:
                    status.append(dict(task=path.name,status='unmatched'))
                    continue
                raise ValueError('No matching IDs. Use the exact clinical submitter IDs as columns.')
            for cohort in c.loc[known,'cohort'].unique():
                owners.setdefault(cohort,[]).append(path)
        except Exception as exc:
            error(path.name,exc)
    pd.DataFrame(overlap,columns=['matrix','case_id','matched']).to_csv(out/'rna_matching.csv',index=False)
    c.loc[~c.index.isin([r[1] for r in overlap]),['cohort']].to_csv(out/'clinical_unmatched.csv')
    for path in files:
        cohorts=[k for k,v in owners.items() if path in v]
        if not cohorts:
            continue
        try:
            matrix=expression(path)
            missing=matrix.isna().all(axis=1)
            if missing.any():
                raise ValueError(f'{missing.sum()} entirely missing RNA profiles')
            if not a.scaled and (matrix.to_numpy()<0).any():
                raise ValueError('Negative expression found. Use --scaled for transformed inputs.')
        except Exception as exc:
            error(path.name,exc)
            continue
        for cohort in sorted(cohorts):
            if len(owners[cohort])>1:
                status.append(dict(task=cohort,status='failed',reason='Combine matrices for this cohort before running'))
                continue
            cc=c[c.cohort.eq(cohort)&c.index.isin(matrix.index)]
            tt=tr[tr.case_id.isin(cc.index)]
            el=eligibility(cc,tt,a)
            matched.append(el.assign(matrix=path.name,matched_cases=len(cc),genes=matrix.shape[1]))
            panel=[]
            for j,row in el.iterrows():
                binary=row.endpoint=='response'
                tag=f'{cohort}_{j:03}_{row.kind}_{row.agent}' if binary else cohort+'_survival'
                tag=re.sub(r'[^a-zA-Z0-9_.-]','_',tag)
                if not row.eligible or a.audit:
                    status.append(dict(task=tag,status='eligible' if row.eligible else 'ineligible'))
                    continue
                dest=out/tag
                print(tag,row.n,flush=True)
                try:
                    dest.mkdir()
                    if binary:
                        d=tt[tt.kind.eq(row.kind)&tt.agent.eq(row.agent)].dropna(subset=['response'])
                        sub=cc.loc[d.case_id]
                        y=d.response.to_numpy(float)
                        t=np.zeros(len(y))
                    else:
                        sub=cc[cc.os_issue.eq('')]
                        y=sub.event.to_numpy(float)
                        t=sub.time.to_numpy(float)
                    x=matrix.loc[sub.index]
                    metrics=repeat(sub,x,y,t,binary,a,dest)
                    all_metrics.append(metrics.assign(task=tag,cohort=cohort,endpoint=row.endpoint,kind=row.kind,agent=row.agent))
                    # Descriptive analyses are separate and never enter repeat().
                    ix=np.arange(len(sub))
                    linked=binary and bool(panel)
                    expr=x[panel] if linked else x
                    settings=SimpleNamespace(**{**vars(a),'top':1.,'scaled':True}) if linked else a
                    z,g=design(sub,expr,ix,settings)
                    if g.empty:
                        status.append(dict(task=tag,status='partial',reason='No genes retained for discovery'))
                        continue
                    meta,uv,adj,pool,*_=scan(z,g,y,t,ix,binary,a,True,panel)
                    uv.to_csv(dest/'discovery_univariate.csv',index=False)
                    adj.to_csv(dest/'discovery_adjusted.csv',index=False)
                    pool.to_csv(dest/'discovery_candidates.csv',index=False)
                    all_candidates.append(pool.assign(task=tag,cohort=cohort))
                    stats.append(dict(task=tag,**meta,linked_to_survival=linked,
                        univariate_q05=(uv.q_bh<.05).sum(),adjusted_q05=(adj.q_bh<.05).sum(),
                        lrt_q05=(adj.lrt_q<.05).sum()))
                    if not binary:
                        panel=pool.gene.tolist()
                        survival_adj=adj
                        try:
                            embedding(g[panel],sub,dest,a)
                        except Exception as exc:
                            error(tag+'_umap',exc)
                    if linked:
                        adj.merge(survival_adj,on='gene',suffixes=('_response','_survival')).to_csv(dest/'joint.csv',index=False)
                    failed=metrics.status.ne('ok').sum()
                    if not binary and not panel:
                        warnings.warn(f'{tag}: empty survival panel. Response discovery will screen independently.')
                    status.append(dict(task=tag,status='partial' if failed or pool.empty else 'ok',failed_metrics=failed))
                except Exception as exc:
                    error(tag,exc)
        del matrix
    for frames,name in [(matched,'matched_eligibility'),(all_candidates,'pan_candidates'),(all_metrics,'pan_metrics')]:
        if frames:
            pd.concat(frames,ignore_index=True).to_csv(out/(name+'.csv'),index=False)
    if stats:
        pd.DataFrame(stats).to_csv(out/'discovery_summary.csv',index=False)
    if all_metrics:
        m=pd.concat(all_metrics,ignore_index=True)
        fields=[k for k in m if k in ('cindex','auc','auprc','brier','calibration_slope','calibration_intercept','delta') or k.startswith('auc_')]
        if fields:
            long=m.melt(id_vars=['task','model'],value_vars=fields,var_name='metric')
            long.dropna().groupby(['task','model','metric']).value.agg(['mean','std','count']).to_csv(out/'summary.csv')
    report=pd.DataFrame(status)
    report.to_csv(out/'status.csv',index=False)
    print(report.status.value_counts().to_dict(),flush=True)
    return 2 if not matched or report.status.isin(['partial','failed']).any() or (not a.audit and not all_metrics) else 0


if __name__=='__main__':
    args=arguments()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("default")
        try:
            sys.exit(run(args))
        finally:
            if caught and args.out.exists():
                (args.out/'warnings.log').write_text('\n'.join(sorted(set(str(w.message) for w in caught))))
