"""Gate 3 PSC confirmation and Gate 4 stone support with the same locked score."""
from datetime import datetime, timezone
from pathlib import Path
import runpy
import sys

import numpy as np
import pandas as pd
from scipy import stats, special
from sklearn.metrics import roc_curve
import statsmodels.api as sm

from common import CONTROLS, FILES, ID, MARKERS, OFFICIAL, PANEL, PLOT, RES, ROOT, SEED, bh, digest, log_linear, scores, standardize, tsv, verify_freeze, write_json
from bile_io import profile_scope, psc_index, qc_and_aggregate, read_psc, read_stone
from stats_core import auc_difference, calibration, dca, expit_shift, fit_term, glm, mrr, nested_tests, oof, op_points, r, reclassification, residual, roc_summary

BIND=Path('./local_env')


def _label(index, case):
    return np.asarray(index.get_level_values('group')==case)


def scope_evaluation(s, case, cohort, scope, exact=False, tight=True):
    names=['Score_Trio','Score_EPCAM'] if tight else [*MARKERS,'Score_Trio','Score_EPCAM','Myeloid','CAF']
    o=[]
    for g in names:
        if g not in s:
            continue
        keep=s[g].notna()
        y=_label(s.index[keep],case); x=s.loc[keep,g].to_numpy()
        result=roc_summary(y,x,exact=exact)
        o.append({'cohort':cohort,'scope':scope,'feature':g}|result)
    p=s[['Score_Trio','Score_EPCAM']].dropna()
    y=_label(p.index,case)
    dd=auc_difference(y,p.Score_Trio,p.Score_EPCAM) if min(y.sum(),(~y).sum())>=2 else {'p':np.nan,'estimate':np.nan}
    return o,dd


def sensitivities(bundle, idx, case, cohort, exact=False):
    ev=[]; contrasts=[]; extras=[]
    obs=profile_scope(bundle,idx,'observed'); primary=profile_scope(bundle,idx)
    for name,z,allow in [('B1_raw_finite_complete_case',obs,False),('B1_raw_finite_available_target_mean',obs,True),
                         ('B2_midrank',primary,False)]:
        if name.endswith('complete_case'):
            z=z.dropna(subset=list(MARKERS))
        if allow:
            z=z.loc[z.EPCAM.notna()&z[list(PANEL)].notna().any(axis=1)]
        std,_=standardize(z,force_rank=name=='B2_midrank')
        scored=scores(std,available=allow)
        out,delta=scope_evaluation(scored,case,cohort,name,exact)
        ev.extend(out); contrasts.append({'cohort':cohort,'scope':name}|delta)
        extras.append({'scope':name,'raw_explicit_zero_policy':'numeric zero retained in B1; only author NA remains unavailable',
                      'n_paired':int(scored[['Score_Trio','Score_EPCAM']].notna().all(axis=1).sum())})
    q=primary[list(PANEL)].quantile(.75)
    y=_label(primary.index,case)
    for name,v in [('B2_detected_target_count',primary[list(PANEL)].gt(0).sum(axis=1)),
                   ('B2_above_unlabelled_q75_count',primary[list(PANEL)].gt(q,axis=1).sum(axis=1))]:
        ev.append({'cohort':cohort,'scope':name,'feature':'set_cover_count'}|roc_summary(y,v,exact=exact))
    return ev,contrasts,extras


def control_checks(sc, case, depth, cohort, scope):
    y=_label(sc.index,case); x=sc.Score_Trio.to_numpy()
    out=[]
    for key, genes in CONTROLS.items():
        present=[g for g in genes if g in sc]
        if key not in sc:
            out.append({'cohort':cohort,'scope':scope,'axis':key,'n':len(y),'n_cases':int(y.sum()),
                        'locked_gene_n':len(genes),'observed_gene_n':len(present),'observed_genes':','.join(present),
                        'status':'NOT_ESTIMABLE_INSUFFICIENT_FROZEN_CONTROL_PROTEINS','p':np.nan,
                        'cond_control_pass_raw':False})
            continue
        v=sc[key].to_numpy()
        delta=auc_difference(y,x,v) if min(y.sum(),(~y).sum())>=2 else {'p':np.nan}
        design=np.column_stack((np.ones(len(y)),depth.to_numpy()))
        a,b,c=(residual(q,design) for q in (y,x,v))
        n_eff=len(sc)-np.linalg.matrix_rank(design)+1
        rt,rc,rx=r(a,b),r(a,c),r(b,c)
        magnitude=abs(rt)-abs(rc)
        mp=mrr(rt,rc,rx,n_eff); mo=mrr(rt,rc,rx,n_eff,True)
        out.append({'cohort':cohort,'scope':scope,'axis':key,'n':len(y),'n_cases':int(y.sum()),
                    'r_trio':rt,'r_control':rc,'delta_abs_r':magnitude,'p':mp,'p_official_mrr':mo,
                    'locked_gene_n':len(genes),'observed_gene_n':len(present),'observed_genes':','.join(present),
                    'status':'ESTIMATED',
                    'cond_control_pass_raw':bool(rt>0 and magnitude>=.05 and mp<.05 and mo<.05),
                    'auc_control':roc_summary(y,v)['auc'],'delta_auc_vs_control':delta.get('estimate'),
                    'delta_auc_p':delta['p']})
    return out


def w050(bundle, idx, case, cohort):
    # Use the complete assay for label-free neighboring profiles and the exact target coordinates for inference.
    code=runpy.run_path(str(BIND))
    x=bundle['positive'].loc[list(idx)]
    y=_label(x.index,case)
    depths=bundle['depth'].loc[list(idx),['depth','median_intensity']]
    d=depths.apply(lambda c:(c-c.mean())/c.std(ddof=1)).to_numpy()
    b=code['bind_deconvolve_na'](x.to_numpy().T,k=10,gamma_th=3.0)
    rows_kept=x.columns[b['keep_rows']].tolist()
    positions={g:rows_kept.index(bundle['match'][g]) for g in MARKERS if bundle['match'][g] in rows_kept}
    r0=code['find_group_switch_markers'](list(positions),b['bio_na'][list(positions.values())],
                                         b['tech_na'][list(positions.values())],y,b['sample_detect_rate']) if positions else []
    rb={q['protein']:q for q in r0}
    rows=[]
    for g in MARKERS:
        observed=x[bundle['match'][g]].notna().to_numpy()
        a,bcount=int((y&observed).sum()),int((~y&observed).sum())
        p=stats.fisher_exact([[a,int(y.sum())-a],[bcount,int((~y).sum())-bcount]]).pvalue
        # A zero cell gives a quasi-separated unpenalized model for group.
        fit=glm(observed,np.c_[y,d]) if 0<a<y.sum() and 0<bcount<(~y).sum() else None
        f=fit_term(fit,1)
        q=rb.get(g,{})
        rows.append({'cohort':cohort,'gene':g,'accession':ID[g],'source_row':bundle['match'][g],
                     'n_cases':int(y.sum()),'n_controls':int((~y).sum()),'detected_cases':a,'detected_controls':bcount,
                     'p':p,'depth_median_adjusted_group_OR_detection':f['OR'],
                     'depth_median_adjusted_group_p':f['p'],'depth_median_adjusted_group_ci_low':f.get('or_lo'),
                     'depth_median_adjusted_group_ci_high':f.get('or_hi'),'adjusted_status':f['status'],
                     'BIND_status':'ESTIMATED' if g in positions else 'NOT_ESTIMABLE_HIGH_MISSING_FRACTION',
                     'BIND_bio_like_case_rate':q.get('bio_na_rate_target'),'BIND_bio_like_control_rate':q.get('bio_na_rate_ref'),
                     'BIND_technical_like_case_rate':q.get('tech_na_rate_target'),'BIND_technical_like_control_rate':q.get('tech_na_rate_ref'),
                     'BIND_fisher_p_rounded':q.get('fisher_p'),'BIND_loading_adjusted_p_rounded':q.get('loading_adj_p'),
                     'interpretation_scope':'Patient-level absence and loading-adjusted association; BIND heuristic labels do not identify MNAR/MAR causally'})
    df=pd.DataFrame(rows)
    df['q_family']=bh(df.p); df['adjusted_q_family']=bh(df.depth_median_adjusted_group_p)
    return df


def psc_boundaries(bundle, audit):
    bulk=[]; contrasts=[]
    for group in ('PSC to CCA','PSC-Dysplasia','PSC to Dysplasia','CCA only','AIH','overlap PSC/AIH'):
        # Use a timing-specific stratum and remove anything other than strict isolated PSC from comparators.
        key=audit.index.get_level_values('group')
        valid=(key==group)|(audit.strict_primary&(key=='PSC'))
        dx=profile_scope(bundle,audit.index[valid]); assert dx.index.get_level_values(0).is_unique
        score=scores(standardize(dx)[0]); name='B3_'+group
        props,delta=scope_evaluation(score,group,'PXD063290',name)
        for d in props:
            d['evidence_level']='boundary_only' if d['n_cases']>=10 else 'descriptive_small_group'
        bulk.extend(props); contrasts.append({'cohort':'PXD063290','scope':name}|delta)
    return bulk,contrasts


def psc_curves(sc,y):
    obs=y.mean()
    trio,px=oof(y,sc.Score_Trio)
    base,px2=oof(y,sc.Score_EPCAM)
    full,px3=oof(y,sc[['Score_EPCAM','Score_Trio']])
    assert np.array_equal(px,px2) and np.array_equal(px,px3)
    # Keep the held-out individual from changing their fold's risk prior while undoing fold prevalences.
    # For analysis at the observed cohort prevalence, quantify conditional cross-validated performance.
    series={g:expit_shift(v,px,obs) for g,v in [('Score_Trio',trio),('Score_EPCAM',base),('EPCAM_plus_Trio',full)]}
    curve=[]; cal={}
    for name in ('Score_Trio','Score_EPCAM'):
        f,t,k=roc_curve(y,sc[name],drop_intermediate=False)
        curve.extend({'record_type':'ROC','method':name,'fpr':a,'tpr':b,'threshold':c} for a,b,c in zip(f,t,k))
    for g,p in series.items():
        cal[g],points=calibration(y,p)
        curve.extend({'record_type':'calibration_bin','method':g,'prevalence':obs}|e for e in points)
    for prev in (obs,.20):
        pred={g:expit_shift(series[g],obs,prev) for g in ('Score_Trio','Score_EPCAM')}
        curve.extend({'record_type':'DCA'}|e for e in dca(y,pred,prev))
    pp={f'{g}_oof_observed':p for g,p in series.items()}
    pp.update({f'{g}_oof_prior20':expit_shift(p,obs,.20) for g,p in series.items()})
    # Target-prior Brier/calibration use prevalence reweighting rather than relabeling the cohort.
    sensitivity=[]
    w=np.where(y,.20/obs,.80/(1-obs))
    for g,p in series.items():
        v=expit_shift(p,obs,.20)
        if not np.isfinite(v).all():
            continue
        ll=special.logit(np.clip(v,1e-10,1-1e-10))
        inter=sm.GLM(y,np.ones((len(y),1)),offset=ll,family=sm.families.Binomial(),freq_weights=w).fit()
        slope=sm.GLM(y,sm.add_constant(ll),family=sm.families.Binomial(),freq_weights=w).fit()
        sensitivity.append({'method':g,'prior':.20,'prevalence_weighted_brier':np.average((y-v)**2,weights=w),
                            'weighted_calibration_intercept':inter.params[0],'weighted_calibration_slope':slope.params[1]})
    d= pd.DataFrame(curve)
    nd=d.loc[d.record_type.eq('DCA')].pivot(index=['prevalence','threshold_probability'],columns='method',values='net_benefit')
    gain=nd.Score_Trio-nd[['Score_EPCAM','treat_all','treat_none']].max(axis=1) if {'Score_Trio','Score_EPCAM'}.issubset(nd.columns) else pd.Series(dtype=float)
    dca_summary={'max_gain_over_benchmark_and_defaults':float(gain.max()) if len(gain) else None,
                 'positive_points_vs_max_alternative':int(gain.gt(0).sum()),
                 'number_of_evaluable_prior_threshold_points':len(gain),'observed_prevalence':obs}
    return d,cal,reclassification(y,series['Score_EPCAM'],series['EPCAM_plus_Trio']),pd.DataFrame(pp,index=sc.index),sensitivity,dca_summary


def psc_main():
    verify_freeze()
    t0=datetime.now(timezone.utc).isoformat()
    meta,mat,ids=read_psc(); b=qc_and_aggregate(meta,mat,ids,'pxd063290'); aud=psc_index(b)
    key=aud.index[aud.strict_primary]; incl=aud.index[aud.group_unique_primary]
    case='PSC-CCA'; name='PXD063290'
    x=profile_scope(b,key); z,settings=standardize(x); sc=scores(z); y=_label(sc.index,case)
    assert sc.index.get_level_values(0).is_unique and tuple((int(y.sum()),int((~y).sum())))==(16,57)
    rows,delta=scope_evaluation(sc,case,name,'strict_primary',tight=False)
    primary=next(a for a in rows if a['feature']=='Score_Trio')
    inc_score=scores(standardize(profile_scope(b,incl))[0]); rows_inc,delta_inc=scope_evaluation(inc_score,case,name,'B3_group_unique_inclusive')
    boundary,bdelta=psc_boundaries(b,aud)
    sens,sdelta,smeta=sensitivities(b,key,case,name)
    c3=control_checks(sc,case,b['depth'].loc[key,'depth'],name,'strict_primary')
    model=nested_tests(y,sc.Score_Trio,sc.Score_EPCAM,b['depth'].loc[key,'depth'])
    curve,cal,nri,prob,p20,dinfo=psc_curves(sc,y)
    operating=[]
    for g in ('Score_Trio','Score_EPCAM'):
        operating.extend({'feature':g,'scope':'strict_primary'}|q for q in op_points(y,sc[g]))
    selected=aud.index[aud.reset_index()['group'].to_numpy()==aud.projected_index_group.to_numpy()]
    zz,_=standardize(profile_scope(b,selected),reference=x)
    p=aud.loc[selected].join(profile_scope(b,selected).add_prefix('log_LOD_')).join(scores(zz)).join(b['depth'].drop(columns='n_runs')).join(prob)
    p=p.join(profile_scope(b,selected,'positive')[list(MARKERS)].isna().add_prefix('non_detect_'))
    assert p.index.get_level_values('patient_id').is_unique and len(p)==128
    tsv(p.reset_index(),'pxd063290_patient_level_scores.tsv',PLOT)
    tsv(curve,'pxd063290_roc_calibration_dca_curves.tsv',PLOT)
    tsv(pd.DataFrame(rows),'pxd063290_primary_inference.tsv')
    tsv(pd.DataFrame([*rows_inc,*boundary,*sens]),'pxd063290_type_b_inference.tsv')
    tsv(pd.DataFrame([{'cohort':name,'scope':'strict_primary'}|delta,{'cohort':name,'scope':'B3_group_unique_inclusive'}|delta_inc,
                      *bdelta,*sdelta]),'pxd063290_paired_auc.tsv')
    tsv(pd.DataFrame(operating),'pxd063290_operating_points.tsv')
    tsv(pd.DataFrame(c3),'pxd063290_c3.tsv')
    tsv(settings,'pxd063290_frozen_scaling.tsv')
    tsv(w050(b,key,case,name),'pxd063290_w050_missingness_audit.tsv')
    tsv(pd.DataFrame([{'method':g}|i for g,i in cal.items()]),'pxd063290_calibration.tsv')
    tsv(pd.DataFrame(p20),'pxd063290_calibration_prior20.tsv')
    a=pd.DataFrame([{**{'model_term':g},**v} for g,v in model.items() if isinstance(v,dict)] +
                   [{'model_term':'EPCAM_plus_trio_LRT','p':model['lrt_p'],'chi_square':model['lrt']}])
    tsv(a,'pxd063290_incremental_models.tsv')
    w=pd.DataFrame([{'feature':'cNRI','p':nri['p_cnri'],'estimate':nri.get('cnri'),'ci':nri.get('cnri_ci')},
                    {'feature':'IDI','p':nri['p_idi'],'estimate':nri.get('idi'),'ci':nri.get('idi_ci')}])
    tsv(w,'pxd063290_reclassification.tsv')
    status={'cohort':name,'contact_history':'used_for_validation','input_opened_utc':t0,'input_sha256':digest(FILES['PSC']),
            'base_design':{'paper_controls':52,'paper_cases':14,'publication_ID_flag_available':False,
              'raw_groupwise_controls':58,'raw_groupwise_cases':18,'raw_groupwise_duplicate_IDs_between_primary_groups':1},
            'strict_primary':primary,'primary_benchmark':next(a for a in rows if a['feature']=='Score_EPCAM'),
            'inclusive':rows_inc,'inclusive_delta':delta_inc,'delta_auc':delta,'models':model,'calibration':cal,'reclassification':nri,
            'dca':dinfo,'c3':c3,'C1':{'passing_runs':int(b['run_qc'].qc_pass.sum()),'total_runs':len(meta),
                                      'min_nonzero_proteins':int(b['run_qc'].detected_proteins.min()),
                                      'positive_controls':b['feature_qc'].set_index('gene').loc[['KRT19','ALB','ANXA2'],'passes'].to_dict()},
            'C8':{'unique_patients':128,'recorded_patient_group_pairs':len(aud),'cross_group_patients':7,
                  'strict_primary_unique':len(key),'inclusive_unique':len(incl)},'B1_B2_details':smeta}
    write_json(RES/'psc_gate_checkpoint.json',status)
    print({'primary':primary,'delta':delta,'calibration_ok':cal['Score_Trio']['ok'],'lrt':model['lrt_p'],'c3':c3},flush=True)


def effect_sizes(y,x):
    a,b=np.asarray(x)[y],np.asarray(x)[~y]
    d=len(a)+len(b)-2
    pooled=np.sqrt(((len(a)-1)*a.var(ddof=1)+(len(b)-1)*b.var(ddof=1))/d)
    return {'cliff_delta':2*roc_summary(y,x,exact=True)['auc']-1,
            'hedges_g':(1-3/(4*d-1))*(a.mean()-b.mean())/pooled if pooled>0 else np.nan}


def stone_main():
    verify_freeze()
    t0=datetime.now(timezone.utc).isoformat()
    meta,norm,raw,ids,mapping=read_stone()
    c1=qc_and_aggregate(meta,norm,ids,'pxd020349')
    raw_agg=qc_and_aggregate(meta,raw,ids,'pxd020349_raw')
    tsv(mapping,'pxd020349_replicate_concordance.tsv')
    expected=mapping.groupby('scale').top_two_both_expected.sum().astype(int).to_dict()
    if min(expected.values())<54:
        raise ValueError(f'C8: deposited F-number triplets unsupported by complete-proteome concordance: {expected}')
    assert c1['primary'].index.get_level_values(0).is_unique and len(c1['primary'])==20
    name='PXD020349'; case='Cancer'; idx=c1['primary'].index
    s=scores(standardize(profile_scope(c1,idx))[0]); r0=scores(standardize(profile_scope(raw_agg,idx))[0]); y=_label(idx,case)
    rows,delta=scope_evaluation(s,case,name,'patient_normalized_primary',exact=True,tight=False)
    rr,dd=scope_evaluation(r0,case,name,'raw_technical_comparison',exact=True)
    b,d,e=sensitivities(c1,idx,case,name,True)
    c3=control_checks(s,case,c1['depth'].depth,name,'patient_normalized_primary')
    model=nested_tests(y,s.Score_Trio,s.Score_EPCAM)
    for q in rows:
        q.update(effect_sizes(y,s[q['feature']]))
    op=[]
    for k in ('Score_Trio','Score_EPCAM'):
        op.extend({'feature':k,'scope':'within_support_ROC_operating_points'}|e for e in op_points(y,s[k]))
    tsv(pd.DataFrame(rows),'pxd020349_support_inference.tsv')
    tsv(pd.DataFrame([*rr,*b]),'pxd020349_type_b_inference.tsv')
    tsv(pd.DataFrame([{'cohort':name,'scope':'patient_normalized_primary'}|delta,
                      {'cohort':name,'scope':'raw_technical_comparison'}|dd,*d]),'pxd020349_paired_auc.tsv')
    tsv(pd.DataFrame(c3),'pxd020349_c3.tsv')
    tsv(pd.DataFrame(op),'pxd020349_operating_points.tsv')
    tsv(pd.DataFrame([{'model_term':g}|v for g,v in model.items() if isinstance(v,dict)]+
                     [{'model_term':'EPCAM_plus_trio_LRT','p':model['lrt_p'],'chi_square':model['lrt']}]),'pxd020349_incremental_models.tsv')
    tsv(w050(c1,idx,case,name),'pxd020349_w050_missingness_audit.tsv')
    w=s.join(profile_scope(c1,idx).add_prefix('log_LOD_')).join(profile_scope(c1,idx,'positive')[list(MARKERS)].isna().add_prefix('non_detect_'))
    w=w.join(raw_agg['depth'].add_prefix('raw_')).join(c1['depth'].add_prefix('normalized_')).reset_index()
    w['record_type']='patient'
    rn=log_linear(norm[list(c1['match'].values())]).rename(columns={j:g for g,j in c1['match'].items()})
    ra=log_linear(raw[list(c1['match'].values())]).rename(columns={j:g for g,j in c1['match'].items()})
    runs=meta.join(rn[list(MARKERS)].fillna(0).add_prefix('log_LOD_')).join(ra[list(MARKERS)].add_prefix('raw_log_'))
    runs=runs.join(rn[list(MARKERS)].add_prefix('normalized_log_observed_'))
    runs=runs.join((rn[list(MARKERS)].isna() | rn[list(MARKERS)].eq(0)).add_prefix('non_detect_')).reset_index()
    runs['record_type']='technical_run'; runs['mapping_resolution']='anonymous F-number triplet with proteome concordance; no F-to-Y identifier key'
    tsv(pd.concat([w,runs],ignore_index=True),'pxd020349_patient_and_replicate_scores.tsv',PLOT)
    status={'cohort':name,'tier':'supporting','contact_history':'used_for_validation','input_opened_utc':t0,'input_sha256':digest(FILES['Stone']),
            'primary':next(a for a in rows if a['feature']=='Score_Trio'),'benchmark':next(a for a in rows if a['feature']=='Score_EPCAM'),
            'delta_auc':delta,'models':model,'c3':c3,'operating_points':op,'type_b_mapping':e,'C1':{'passing_runs':60},
            'C8':{'n_patients':20,'runs':60,'runs_per_patient':3,'proteome_top_two_same_triplet':expected,
                  'resolution':'F-number blocks validated against outcome-independent proteome similarity; Y identifier link unavailable'}}
    write_json(RES/'stone_gate_checkpoint.json',status)
    print({'primary':status['primary'],'mapping':status['C8']},flush=True)


if __name__=='__main__':
    {'psc':psc_main,'stone':stone_main}[sys.argv[1]]()
