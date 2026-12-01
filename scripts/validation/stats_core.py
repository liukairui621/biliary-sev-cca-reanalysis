"""Paired inference for fixed scores and separately validated probability mappings."""
import warnings

import numpy as np
import pandas as pd
from scipy import special, stats
from sklearn.metrics import roc_curve
import statsmodels.api as sm
from statsmodels.tools.sm_exceptions import PerfectSeparationError, PerfectSeparationWarning

from common import SEED

Z = stats.norm.ppf(.975)


def mrr(r1,r2,r12,n,official=False):
    if n<10 or not np.isfinite([r1,r2,r12]).all():
        return np.nan
    a,b=np.clip(np.abs([r1,r2]),0,1-1e-10)
    cross=abs(r12) if official else np.sign(r1)*np.sign(r2)*r12
    cross=np.clip(cross,-1+1e-10,1-1e-10)
    mean_sq=(a*a+b*b)/2
    f=min(1.,(1-cross)/(2*(1-mean_sq)))
    h=(1+(1 if official else -1)*f*mean_sq)/(1-mean_sq)
    z=(np.arctanh(a)-np.arctanh(b))*np.sqrt((n-3)/(2*(1-cross)*h))
    return float(2*stats.norm.sf(abs(z)))


def residual(y,x):
    x=np.asarray(x)
    y=np.asarray(y)
    return y-x@np.linalg.lstsq(x,y,rcond=None)[0]


def r(a,b):
    return np.corrcoef(a,b)[0,1] if np.std(a)>0 and np.std(b)>0 else np.nan


def contrast_auc(y,v):
    y=np.asarray(y,bool); v=np.asarray(v,float)
    a,b=v[y],v[~y]
    return (a[:,None]>b[None,:]).astype(float)+.5*(a[:,None]==b[None,:])


def stratified_indices(y,nboot=2000,seed=SEED):
    y=np.asarray(y,bool); rng=np.random.default_rng(seed)
    a=np.flatnonzero(y); b=np.flatnonzero(~y)
    return rng.choice(a,(nboot,len(a))),rng.choice(b,(nboot,len(b)))


def q95(x):
    return np.quantile(x,[.025,.975]).tolist()


def bootstrap_auc(difference, draws_pos, draws_neg):
    return difference[draws_pos[:,:,None],draws_neg[:,None,:]].mean(axis=(1,2))


def hanley_halfwidth(a,m,n):
    q1=a/(2-a); q2=2*a*a/(1+a)
    return Z*np.sqrt(max((a*(1-a)+(m-1)*(q1-a*a)+(n-1)*(q2-a*a))/(m*n),0))


def roc_summary(y, score, seed=SEED, exact=False, nboot=2000):
    y=np.asarray(y,bool); score=np.asarray(score,float)
    pos,neg=score[y],score[~y]; m,n=len(pos),len(neg)
    out={'n':m+n,'n_cases':m,'n_controls':n}
    if min(m,n)<2 or not np.isfinite(score).all():
        return out|{'status':'NOT_ESTIMABLE','auc':np.nan,'p':np.nan}
    mat=contrast_auc(y,score); a=mat.mean()
    variance=mat.mean(axis=1).var(ddof=1)/m+mat.mean(axis=0).var(ddof=1)/n
    hw=Z*np.sqrt(variance)
    fixed=np.r_[np.ones(m,bool),np.zeros(n,bool)]
    ia,ib=stratified_indices(fixed,nboot,seed)
    ci_b=q95(bootstrap_auc(mat,ia,ib-m))
    if exact:
        if len(np.unique(score))==m+n:
            p=stats.mannwhitneyu(pos,neg,method='exact',alternative='two-sided').pvalue
            method='exact_U_no_ties'
        else:
            # Exact conditional permutation for tied midranks, via a rank-sum count DP.
            ranks=np.rint(2*stats.rankdata(score)).astype(int)
            bound=int(ranks.sum())
            dp=np.zeros((m+1,bound+1),dtype=np.int64); dp[0,0]=1
            for i,k in enumerate(ranks):
                for j in range(min(i+1,m),0,-1):
                    dp[j,k:]+=dp[j-1,:bound+1-k]
            null=m*(len(score)+1)
            p=dp[m,np.abs(np.arange(bound+1)-null)>=abs(ranks[y].sum()-null)].sum()/dp[m].sum()
            method='exact_tie_conditional_rank_sum'
    else:
        u=stats.mannwhitneyu(pos,neg,method='asymptotic',alternative='two-sided')
        p=u.pvalue; method='tie_corrected_asymptotic_U'
    return out|{'status':'ESTIMATED','auc':a,'delong_se':np.sqrt(variance),
               'delong_lo':max(0,a-hw),'delong_hi':min(1,a+hw),'delong_halfwidth_unclipped':hw,
               'bootstrap_lo':ci_b[0],'bootstrap_hi':ci_b[1], 'bootstrap_B':nboot,
               'hanley_mcneil_halfwidth':hanley_halfwidth(a,m,n),'p':p,'U':a*m*n,'p_method':method}


def auc_difference(y,target,benchmark,seed=SEED,nboot=2000):
    a=contrast_auc(y,target); b=contrast_auc(y,benchmark); d=a-b
    m,n=d.shape
    estimate=float(d.mean()); var=d.mean(axis=1).var(ddof=1)/m+d.mean(axis=0).var(ddof=1)/n
    se=np.sqrt(var)
    fixed=np.r_[np.ones(m,bool),np.zeros(n,bool)]
    ia,ib=stratified_indices(fixed,nboot,seed)
    ci=q95(bootstrap_auc(d,ia,ib-m))
    return {'estimate':estimate,'se':se,'delong_lo':estimate-Z*se,'delong_hi':estimate+Z*se,
            'p':float(2*stats.norm.sf(abs(estimate)/se)) if se>0 else float(estimate==0),
            'bootstrap_lo':ci[0],'bootstrap_hi':ci[1],'bootstrap_B':nboot}


def op_points(y,sc,targets=(.85,.90)):
    fpr,tpr,ths=roc_curve(y,sc,drop_intermediate=False)
    out=[]
    for sp in targets:
        idx=np.flatnonzero(1-fpr>=sp-1e-12)
        k=idx[np.lexsort((1-fpr[idx],tpr[idx]))[-1]]
        out.append({'nominal_specificity':sp,'threshold':ths[k],'sensitivity':tpr[k],
                    'specificity':1-fpr[k],'FPR':fpr[k], 'LR_positive':tpr[k]/fpr[k] if fpr[k]>0 else np.inf if tpr[k]>0 else np.nan,
                    'LR_negative':(1-tpr[k])/(1-fpr[k]) if fpr[k]<1 else np.inf,
                    'tp':round(tpr[k]*np.sum(y)), 'fp':round(fpr[k]*np.sum(~y))})
    return out


def glm(y,x=None,offset=None):
    n=len(y)
    x=np.ones((n,1)) if x is None else np.c_[np.ones(n),np.asarray(x).reshape(n,-1)]
    if len(np.unique(y))<2 or np.linalg.matrix_rank(x)<x.shape[1]:
        return None
    try:
        with warnings.catch_warnings():
            warnings.simplefilter('error',PerfectSeparationWarning)
            fit=sm.GLM(y,x,offset=offset,family=sm.families.Binomial()).fit(maxiter=100)
        if fit.converged and np.isfinite(fit.bse).all() and abs(fit.params).max()<100:
            return fit
    except (PerfectSeparationWarning,PerfectSeparationError,np.linalg.LinAlgError,ValueError,RuntimeWarning):
        return None
    return None


def fit_term(fit,term):
    if fit is None:
        return {'status':'NOT_ESTIMABLE_RANK_OR_SEPARATION','OR':np.nan,'p':np.nan}
    a,b=fit.conf_int()[term]
    with np.errstate(over='ignore'):
        ci=np.exp([a,b])
    return {'status':'ESTIMATED','OR':np.exp(fit.params[term]),'or_lo':ci[0],'or_hi':ci[1],
            'p':fit.pvalues[term],'coef':fit.params[term]}


def nested_tests(y,s,ref,depth=None):
    base=glm(y,ref); full=glm(y,np.c_[ref,s]); alone=glm(y,s)
    lr=max(0,2*(full.llf-base.llf)) if base is not None and full is not None else np.nan
    out={'lrt':lr,'lrt_p':stats.chi2.sf(lr,1),'standalone':fit_term(alone,1),'nested_trio':fit_term(full,2)}
    if depth is not None:
        d=np.asarray(depth,float); d=(d-d.mean())/d.std(ddof=1)
        if np.isfinite(d).all():
            out['depth_only_adjusted_trio']=fit_term(glm(y,np.c_[s,d]),1)
            out['base_plus_depth_adjusted_trio']=fit_term(glm(y,np.c_[ref,d,s]),3)
    return out


def oof(y, x):
    x=np.asarray(x,float).reshape(len(y),-1)
    out=np.full(len(y),np.nan); priors=np.full(len(y),np.nan)
    for i in range(len(y)):
        take=np.arange(len(y))!=i
        fit=glm(y[take],x[take]); priors[i]=y[take].mean()
        if fit is not None:
            out[i]=special.expit(fit.params[0]+x[i]@fit.params[1:])
    return out,priors


def expit_shift(p,prior,target):
    return special.expit(special.logit(np.clip(p,1e-10,1-1e-10))+special.logit(target)-special.logit(prior))


def calibration(y,p,groups=8):
    if not np.isfinite(p).all():
        return {'status':'NOT_ESTIMABLE_OOF_SEPARATION','ok':False},[]
    logit=special.logit(np.clip(p,1e-10,1-1e-10))
    lit=glm(y,offset=logit); slope=glm(y,logit)
    if lit is None or slope is None:
        return {'status':'NOT_ESTIMABLE_CALIBRATION_FIT','ok':False},[]
    brier=np.mean((y-p)**2); null=np.mean((y-y.mean())**2)
    bins=pd.qcut(pd.Series(p),groups,duplicates='drop').cat.codes.to_numpy()
    points=[]
    hl=0.; expok=True
    for g in sorted(set(bins)):
        sel=bins==g; n=int(sel.sum()); o=int(y[sel].sum()); e=p[sel].sum()
        if 0<e<n:
            hl+=(o-e)**2/(e*(1-e/n))
        expok=expok and e>=5 and n-e>=5
        points.append({'bin':int(g)+1,'n':n,'mean_prediction':p[sel].mean(),'fraction_cases':o/n,'expected_cases':e})
    denom=np.sqrt(np.sum((1-2*p)**2*p*(1-p)))
    z=np.sum((y-p)*(1-2*p))/denom if denom>0 else np.nan
    intercept_ci=lit.conf_int()[0]; slope_ci=slope.conf_int()[1]
    p_sp=2*stats.norm.sf(abs(z))
    ok=bool(slope.params[1]>0 and intercept_ci[0]<=0<=intercept_ci[1] and slope_ci[0]<=1<=slope_ci[1]
            and p_sp>=.05 and brier<null)
    return {'status':'ESTIMATED','n':len(y),'brier':brier,'brier_null':null,
            'intercept_calibration_in_large':lit.params[0],'intercept_ci':intercept_ci,
            'slope':slope.params[1],'slope_ci':slope_ci,'hl':hl,'hl_df':max(0,len(points)-2),
            'hl_p':stats.chi2.sf(hl,len(points)-2) if len(points)>2 else np.nan,
            'hl_expected_cell_adequacy':expok,'spiegelhalter_z':z,'spiegelhalter_p':p_sp,'ok':ok},points


def reclassification(y,p0,p1,seed=SEED):
    if not np.isfinite(p0).all() or not np.isfinite(p1).all():
        return {'status':'NOT_ESTIMABLE_OOF_SEPARATION','p_cnri':np.nan,'p_idi':np.nan}
    a,b=stratified_indices(y,2000,seed)
    d=p1-p0; sg=np.sign(d)
    cnri=sg[y].mean()-sg[~y].mean(); idi=d[y].mean()-d[~y].mean()
    dist_cnri=sg[a].mean(axis=1)-sg[b].mean(axis=1); dist_idi=d[a].mean(axis=1)-d[b].mean(axis=1)
    def pval(x):
        return min(1,2*(1+min((x<=0).sum(),(x>=0).sum()))/(1+len(x)))
    return {'status':'ESTIMATED','cnri':cnri,'cnri_ci':q95(dist_cnri),'p_cnri':pval(dist_cnri),
            'idi':idi,'idi_ci':q95(dist_idi),'p_idi':pval(dist_idi),'bootstrap_B':len(a),
            'bootstrap_scope':'stratified patient resampling conditional on paired LOOCV predictions'}


def dca(y, series, prevalence):
    out=[]
    for p in np.arange(5,61)/100:
        odds=p/(1-p)
        for name,x in {**series,'treat_all':np.ones_like(y,float),'treat_none':np.zeros_like(y,float)}.items():
            if not np.isfinite(x).all():
                continue
            sel=x>=p
            sce=sel[y].mean(); fpr=sel[~y].mean()
            out.append({'method':name,'threshold_probability':p,'prevalence':prevalence,
                        'net_benefit':prevalence*sce-(1-prevalence)*fpr*odds,'tpr':sce,'fpr':fpr})
    return out
