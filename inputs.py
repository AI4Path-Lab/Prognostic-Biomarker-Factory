"""Read GDC and tidy data without silently multiplying patients."""
import csv
import gzip
import numpy as np
import pandas as pd

FIELDS = dict(
    case_id="cases.submitter_id submitter.case_id case_id", cohort="project.project_id cohort",
    uuid="cases.case_id", age="demographic.age_at_index age", age_days="diagnoses.age_at_diagnosis",
    sex="demographic.gender sex", birth="demographic.sex_at_birth",
    stage="diagnoses.ajcc_pathologic_stage stage", clinical_stage="diagnoses.ajcc_clinical_stage",
    figo="diagnoses.figo_stage", grade="diagnoses.tumor_grade diagnoses.grade grade",
    primary="diagnoses.diagnosis_is_primary_disease", classification="diagnoses.classification_of_tumor",
    vital="demographic.vital_status vital_status", death="demographic.days_to_death days_to_death",
    follow="diagnoses.days_to_last_follow_up days_to_last_follow_up", lost="cases.days_to_lost_to_followup",
    time="OS_time", event="OS_event", agent="treatments.therapeutic_agents therapeutic_agent agent",
    kind="treatments.treatment_type treatment_type", outcome="treatments.treatment_outcome treatment_outcome response",
    given="treatments.treatment_or_therapy")
NA = {"", "--", "not reported", "unknown", "not available", "not applicable", "[unknown]",
      "[not available]", "n/a", "na", "nan", "null"}
LABELS = dict.fromkeys(["complete response","partial response","cr","pr","responder","1"],1)
LABELS.update(dict.fromkeys(["stable disease","progressive disease","sd","pd","nonresponder","0"],0))


def header(path):
    with (gzip.open if str(path).endswith(".gz") else open)(path,"rt",encoding="utf-8-sig") as f:
        line=f.readline()
    sep="\t" if "\t" in line else ","
    cols=next(csv.reader([line],delimiter=sep))
    if len(cols)<2 or len(set(cols))!=len(cols):
        raise ValueError(f"{path}: expected distinct comma/tab-separated headers")
    return cols,sep


def clinical(path, mapping=None):
    cols,sep=header(path)
    mapped=mapping or {}
    if set(mapped)-set(FIELDS) or set(mapped.values())-set(cols):
        raise ValueError("Invalid clinical mapping key or missing mapped column")
    names={k:mapped.get(k,next((a for a in v.split() if a in cols),None)) for k,v in FIELDS.items()}
    if not any(names[k] for k in ("vital","event","outcome")):
        raise ValueError("No survival or response endpoint. Supply --map for custom headers.")
    if not names['case_id']:
        raise ValueError("Missing cases.submitter_id, submitter.case_id or case_id. Use --map.")
    raw=pd.read_csv(path,sep=sep,usecols=list(set(names.values())-{None}),dtype=str,na_filter=False)
    d=pd.DataFrame(index=raw.index)
    for k,col in names.items():
        s=raw[col].str.strip().str.lstrip("'").str.strip() if col else pd.Series('',index=d.index)
        d[k]=s.mask(s.str.lower().isin(NA))
    if not names["cohort"]:
        d["cohort"]="cohort"
    if d[["case_id","cohort"]].isna().any().any():
        raise ValueError("Missing patient ID or cohort")
    if d.groupby('case_id').cohort.nunique().max()>1 or d.groupby('case_id').uuid.nunique().max()>1:
        raise ValueError("ID maps to multiple cohorts or UUIDs")
    if d.groupby('uuid').case_id.nunique().max()>1:
        raise ValueError("Multiple patient identifiers for one UUID")
    for k in ('age','age_days','death','follow','lost','time','event'):
        d[k]=pd.to_numeric(d[k],errors='coerce').replace([np.inf,-np.inf],np.nan)
    d.age=d.age.fillna(d.age_days/365.25)
    d.age=d.age.where(d.age.between(0,120))
    d.sex=d.sex.astype('string').fillna(d.birth).str.lower().replace({'m':'male','f':'female'})
    for k in ['stage','clinical_stage','figo']:
        d[k]=d[k].astype('string').str.upper().str.extract(r'^(?:STAGE\s*)?(IV|III|II|I|[0-4])[ABC]?[0-9]?$',expand=False).replace(
            dict(zip('1234',['I','II','III','IV'])))
    d.grade=d.grade.str.upper().str.replace(r'^(GRADE|G)\s*(\d)$',r'G\2',regex=True).replace('GX',np.nan)
    d['priority']=(d.primary.str.lower().isin(['true','yes','1']).astype(int)*2+
                   d.classification.str.lower().eq('primary').astype(int))
    if not names["event"]:
        d["event"]=d.vital.str.lower().map({"alive":0,"dead":1})
    group=d.sort_values('priority',ascending=False,kind='stable').groupby('case_id',sort=True)
    c=group[['cohort','uuid','age','sex','stage','clinical_stage','figo','grade']].first()
    c.stage=c.stage.fillna(c.pop('clinical_stage')).fillna(c.pop('figo'))
    if names['time'] or names['event']:
        if not (names['time'] and names['event']):
            raise ValueError("Supply both OS_time and OS_event")
        e=group.event.first()
        t=group.time.max()
        conflict=group.event.nunique().gt(1) | (e.eq(1)&group.time.nunique().gt(1))
    else:
        e=group.event.first()
        t=group.death.max().where(e.eq(1),group.follow.max().fillna(group.lost.max()))
        conflict=group.event.nunique().gt(1) | (e.eq(1)&group.death.nunique().gt(1))
    c['event'],c['time']=e,t
    c['os_issue']=np.select([conflict,~e.isin([0,1]),~t.gt(0)],
                            ['conflicting_records','unknown_event','invalid_time'],'')
    c['covariate_conflict']=group[['age','sex','stage','grade']].nunique().gt(1).any(axis=1)
    d['response']=d.outcome.str.lower().map(LABELS)
    d['kind']=d.kind.fillna('unspecified').str.lower()
    d['agent']=d.agent.str.lower()
    radiation=d.kind.str.contains(r'radiation|radiotherapy|brachytherapy')
    d.loc[radiation & d.agent.isna(),'agent']='[modality]'
    d['reason']=np.select([~d.given.str.lower().isin(['yes','true','1']) if names['given'] else np.zeros(len(d),bool),
                           d.response.isna(),d.agent.isna()],['not_confirmed','unknown_response','no_agent'],'usable')
    audit=d.groupby(['cohort','kind','outcome','reason'],dropna=False).size().reset_index(name='rows')
    tr=d[d.reason.eq('usable')].groupby(['cohort','kind','agent','case_id']).response.agg(
        response='first',distinct='nunique',records='size').reset_index()
    tr.loc[tr.distinct.gt(1),'response']=np.nan
    return c,tr,audit,names


def expression(path):
    cols,sep=header(path)
    ids=pd.Index([s.strip() for s in cols[1:]])
    if ids.has_duplicates or '' in ids:
        raise ValueError('Blank or repeated sample ID. Supply one column per patient.')
    df=pd.read_csv(path,sep=sep,header=0,names=range(len(cols)),dtype={0:str,**{i:np.float32 for i in range(1,len(cols))}},keep_default_na=False,
                   na_values=['','NA','NaN','nan','N/A','--'])
    genes=df.pop(0).str.strip()
    if genes.isna().any() or genes.eq('').any() or genes.duplicated().any():
        raise ValueError('Missing or repeated gene name. Aggregate duplicate genes explicitly.')
    x=df.to_numpy(dtype=np.float32).T
    if np.isinf(x).any() or not len(genes):
        raise ValueError('Infinite values or no genes')
    return pd.DataFrame(x,index=ids,columns=genes.to_numpy())


def design(c,x,train,a):
    """Only training patients determine covariates, filtering, scaling and imputation."""
    cov={}
    for k in ['age','sex','stage','grade']:
        s=c[k]
        v=s.iloc[train].dropna()
        if len(v)<10 or v.nunique()<2:
            continue
        if k=='age':
            cov[k]=((s.fillna(v.median())-v.mean())/v.std()).to_numpy()
        else:
            counts=v.value_counts()
            for level in counts[counts>=3].index[1:]:
                cov[k+'='+str(level)]=s.eq(level).fillna(False).astype(float).to_numpy()
    z=pd.DataFrame(cov,index=c.index)
    u=x.to_numpy()
    if a.log:
        if np.any(u<0):
            raise ValueError('log1p requires nonnegative normalized expression')
        u=np.log1p(u)
    b=u[train]
    valid=np.isfinite(b).sum(0)
    keep=valid>=2
    if not a.scaled:
        keep &= (np.nansum(b,0)>a.mean*valid)|((b>a.detect).sum(0)>a.fraction*valid)
    idx=np.flatnonzero(keep)
    if len(idx):
        b=b[:,idx]
        med=np.nanmedian(b,axis=0)
        spread=np.nanvar(b,axis=0) if a.variance=='var' else np.nanmedian(abs(b-med),axis=0)
        ok=np.nanstd(b,axis=0)>1e-8
        idx=idx[ok]
        if len(idx):
            idx=idx[np.argsort(-spread[ok],kind='stable')[:int(np.ceil(a.top*len(idx)))]]
    if not len(idx):
        return z,pd.DataFrame(index=c.index)
    b=u[np.ix_(train,idx)].astype(float)
    g=(u[:,idx]-np.nanmean(b,0))/np.nanstd(b,0)
    return z,pd.DataFrame(np.nan_to_num(g),index=c.index,columns=x.columns[idx])
