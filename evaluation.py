"""External-to-training evaluation within each repeated holdout."""
import warnings
import numpy as np
import pandas as pd
from scipy.special import expit
from sklearn.metrics import roc_auc_score, brier_score_loss, average_precision_score
from sklearn.linear_model import LogisticRegression
from sklearn.model_selection import train_test_split
from sklearn.inspection import permutation_importance
from sklearn.exceptions import ConvergenceWarning
from sksurv.util import Surv
from sksurv.linear_model import CoxnetSurvivalAnalysis
from sksurv.ensemble import RandomSurvivalForest
from sksurv.nonparametric import CensoringDistributionEstimator
from inputs import design
from models import scan,metric,estimate


def split(y,seed):
    if min(np.bincount(y.astype(int),minlength=2))<4:
        idx=np.random.default_rng(seed).permutation(len(y))
        return np.split(idx,[int(.6*len(y)),int(.8*len(y))])
    tr,hold=train_test_split(np.arange(len(y)),test_size=.4,random_state=seed,stratify=y)
    va,te=train_test_split(hold,test_size=.5,random_state=seed+1,stratify=y[hold])
    return tr,va,te


def evaluate(y,t,risk,tr,idx,binary,a):
    r=risk[idx]
    e,days=y[idx],t[idx]
    if binary:
        p=expit(r)
        result=dict(auc=metric(e,days,r,True),auprc=average_precision_score(e,p),
                    brier=brier_score_loss(e,p))
        X=np.column_stack([np.ones(len(r)),r])
    else:
        result=dict(cindex=metric(e,days,r,False))
        X=r[:,None]
        km=CensoringDistributionEstimator().fit(Surv.from_arrays(y[tr].astype(bool),t[tr]))
        for h in a.horizons:
            horizon=h*365.25
            key=f'auc_{h:g}y'
            result[key]=np.nan
            case=(e==1)&(days<=horizon)
            control=days>horizon
            if not case.any() or not control.any() or horizon>=t[tr].max():
                continue
            prob=km.predict_proba(np.r_[days[case],horizon])
            if min(prob)>0:
                result[key]=roc_auc_score(np.r_[np.ones(case.sum()),np.zeros(control.sum())],
                    np.r_[r[case],r[control]],sample_weight=np.r_[1/prob[:-1],np.ones(control.sum())])
    ix=np.argsort(-days)
    coef,ll,_=estimate(X[ix],days[ix],e[ix],binary)
    result['calibration_slope']=coef[-1] if np.isfinite(ll) else np.nan
    if binary:
        result['calibration_intercept']=coef[0] if np.isfinite(ll) else np.nan
    return result


def elastic(X,y,t,tr,va,binary,seed,a):
    options=[]
    with warnings.catch_warnings():
        warnings.simplefilter("error",ConvergenceWarning)
        if binary:
            for C in np.logspace(-3,1,9):
                fit=LogisticRegression(C=C,l1_ratio=a.alpha,solver='saga',max_iter=5000,random_state=seed)
                fit.fit(X[tr],y[tr])
                options.append((C,fit.decision_function(X),fit.coef_[0],fit.intercept_[0]))
        else:
            fit=CoxnetSurvivalAnalysis(l1_ratio=a.alpha,n_alphas=40,alpha_min_ratio=.02)
            fit.fit(X[tr],Surv.from_arrays(y[tr].astype(bool),t[tr]))
            for j,h in enumerate(fit.alphas_):
                options.append((h,X@fit.coef_[:,j]-fit.offset_[j],fit.coef_[:,j],-fit.offset_[j]))
    scores=[metric(y[va],t[va],r[va],binary) for _,r,_,_ in options]
    return options[np.nanargmax(scores)]


def repeat(c,x,y,t,binary,a,out):
    rows,assign,preds,hits,coefs,imps,diagnostics=[],[],[],[],[],[],[]
    stat='auc' if binary else 'cindex'
    for run in range(1,a.repeats+1):
        seed=a.seed+run*2
        tr,va,te=split(y,seed)
        for label,ix in zip(['train','validation','test'],[tr,va,te]):
            assign.extend((run,c.index[i],label) for i in ix)
        def failed(name,why):
            rows.append(dict(run=run,model=name,status='failed',reason=str(why)))
        if not binary and (len(tr)<a.min_n or y[tr].sum()<a.min_events or not y[va].sum() or not y[te].sum()):
            failed('screen','too few training cases/events')
            continue
        z,g=design(c,x,tr,a)
        try:
            source='response' if binary else 'survival'
            if binary:
                # Only use OS of patients in this response training split.
                os_ix=tr[c.os_issue.to_numpy()[tr]=='']
                if len(os_ix)>=a.min_n and c.event.iloc[os_ix].sum()>=a.min_events:
                    panel=scan(z,g,c.event.to_numpy(float),c.time.to_numpy(float),os_ix,False,a)[3]
                    if len(panel):
                        g=g[panel.gene]
                        source='survival_then_response'
            meta,_,adj,pool,base,Z,params=scan(z,g,y,t,tr,binary,a)
            meta['screen_source']=source
        except (ValueError,ArithmeticError) as exc:
            failed('screen',exc)
            continue
        diagnostics.append(dict(run=run,**meta))
        def record(name,r,**extra):
            if not np.isfinite(r).all():
                failed(name,'nonfinite predictions')
                return
            values=evaluate(y,t,r,tr,te,binary,a)
            baseline=metric(y[te],t[te],base[te],binary)
            rows.append(dict(run=run,model=name,status='ok' if np.isfinite(values[stat]) else 'undefined',
                n_train=len(tr),n_valid=len(va),n_test=len(te),events_test=int(y[te].sum()),
                validation=metric(y[va],t[va],r[va],binary),delta=values[stat]-baseline,**values,**extra))
            preds.extend((run,name,c.index[i],y[i],t[i] if not binary else np.nan,
                          expit(r[i]) if binary else r[i]) for i in te)
        record('clinical',base)
        if pool.empty:
            failed('screen','no usable genes')
            continue
        def risk(i):
            return Z@params[i,:-3]+g[adj.loc[i,'gene']].to_numpy()*params[i,-3]
        scores=pd.Series({i:metric(y[va],t[va],risk(i)[va],binary) for i in pool.index})
        if scores.notna().any():
            winner=scores.idxmax()
            hits.append(pool.assign(run=run,selected=pool.index==winner,validation=scores))
            record('clinical_gene',risk(winner),gene=pool.loc[winner,'gene'])
        else:
            failed('clinical_gene','no comparable validation pairs')
        features=pd.concat([z.add_prefix('clinical:'),g[pool.gene].add_prefix('gene:')],axis=1)
        X=np.ascontiguousarray(features,dtype=float)
        try:
            hyper,r,b,intercept=elastic(X,y,t,tr,va,binary,seed,a)
            record('elastic_net',r,penalty=hyper,nonzero=np.count_nonzero(b),intercept=intercept)
            coefs.extend((run,f,v) for f,v in zip(features.columns,b) if v!=0)
        except (ValueError,ArithmeticError,ConvergenceWarning) as exc:
            failed('elastic_net',exc)
        if not binary:
            try:
                target=Surv.from_arrays(y.astype(bool),t)
                forest=RandomSurvivalForest(n_estimators=a.trees,n_jobs=a.jobs,random_state=seed,
                                            low_memory=True).fit(X[tr],target[tr])
                record('forest',forest.predict(X))
                if a.importance:
                    # Validation-only permutation importance, not used for model selection.
                    imp=permutation_importance(forest,X[va],target[va],n_repeats=a.importance,
                                               random_state=seed,n_jobs=1)
                    imps.extend((run,f,v) for f,v in zip(features.columns,imp.importances_mean))
            except (ValueError,ArithmeticError) as exc:
                failed('forest_importance' if rows[-1]['model']=='forest' else 'forest',exc)
    for data,cols,name in [(assign,'run case_id split','splits'),(preds,'run model case_id outcome days prediction','test_predictions'),
                           (coefs,'run feature coefficient','elastic_coefficients'),(imps,'run feature delta_cindex','forest_importance')]:
        if name!='forest_importance' or not binary:
            pd.DataFrame(data,columns=cols.split()).to_csv(out/(name+'.csv'),index=False)
    if diagnostics:
        pd.DataFrame(diagnostics).to_csv(out/'training_screens.csv',index=False)
    metrics=pd.DataFrame(rows)
    metrics.to_csv(out/'metrics.csv',index=False)
    if hits:
        all_hits=pd.concat(hits)
        all_hits.to_csv(out/'training_candidates.csv',index=False)
        s=all_hits.groupby('gene').agg(pool_count=('run','size'),wins=('selected','sum'),
            median_train_p=('p_wald','median'),median_beta=('beta','median'),
            median_delta=('delta_'+stat,'median'),positive=('beta',lambda v:(v>0).mean()))
        s['direction_consistency']=np.maximum(s.positive,1-s.positive)
        s['successful_runs']=len(hits)
        s['selection_frequency']=s.wins/len(hits)
        s.sort_values('wins',ascending=False).to_csv(out/'gene_stability.csv')
    return metrics
