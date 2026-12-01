"""Exact Gate 2 baseline of the locked trio, computed independently of both bile cohorts."""
import numpy as np
import pandas as pd
import statsmodels.api as sm

from common import CAF, MARKERS, MYELOID, PANEL, PLOT, SEED, V2, bh, scores, standardize, table, tsv
from stats_core import mrr, r, residual


def z(x):
    return (x-x.mean())/x.std(ddof=1)


def tumor_data():
    clinical=table('zenodo_patient_linkage.tsv',dtype={'Protein_T':str,'patient_id':str}).set_index('patient_id')
    abundance=table('zenodo_tumor_protein_features.tsv',index_col='gene')
    x=abundance.loc[:,clinical.Protein_T].T.set_axis(clinical.index)
    assert len(clinical)==217 and clinical.strict.sum()==177
    return clinical,x


def run_discovery():
    cl,x=tumor_data()
    obs=np.log2(x.where(x>0))
    zall=obs.apply(z)
    a=zall[['KRT7','KRT19']].mean(axis=1,skipna=False)
    neg={k:zall[[g for g in genes if g in zall]].mean(axis=1,skipna=False)
         for k,genes in (('Myeloid',MYELOID),('CAF',CAF))}
    robust,scaling=standardize(obs[list(MARKERS)])
    panel=scores(robust)['Score_Trio']
    cn=pd.DataFrame({'TBIL':np.log1p(cl.TBIL),'GGT':np.log1p(cl.GGT),'Jaundice':cl.Jaundice.eq('Yes'),
                     'stone':cl.Cholelithiasis.eq('Yes'),'eCCA':cl.Anatomy.eq('eCCA')},index=cl.index).astype(float)
    estimates=[]; long=[]
    for name,ix,design in (('clinical',cl.strict,cn),('clinical_histology',cl.strict & cl.Histology_cellularity.notna(),
                                                     cn.assign(histology_cellularity=cl.Histology_cellularity))):
        ok=ix&design.notna().all(axis=1)&a.notna()&panel.notna()
        m=sm.add_constant(design.loc[ok].assign(epithelial=a.loc[ok]),has_constant='add')
        fit=sm.OLS(panel.loc[ok],m).fit(cov_type='HC3')
        ci=fit.conf_int().loc['epithelial'].tolist()
        estimates.append({'scope':name,'metric':'epithelial_HC3','feature':'Score_Trio','n':int(ok.sum()),
                          'estimate':fit.params.epithelial,'lo':ci[0],'hi':ci[1],'p':fit.pvalues.epithelial})
        for key,v in neg.items():
            co=ok & v.notna()
            d=sm.add_constant(design.loc[co],has_constant='add')
            y=residual(a.loc[co],d); target=residual(panel.loc[co],d); nc=residual(v.loc[co],d)
            rt,rn,rx=r(y,target),r(y,nc),r(target,nc)
            ne=int(co.sum())-np.linalg.matrix_rank(d)+1
            estimates.append({'scope':name,'metric':'C3_delta_abs_r','feature':key,'n':int(co.sum()),
                              'r_trio':rt,'r_control':rn,'r_cross':rx,'estimate':abs(rt)-abs(rn),
                              'p':mrr(rt,rn,rx,ne),'official_formula_p':mrr(rt,rn,rx,ne,True),'effective_n':ne})
            long.extend({'record_type':'C3_patient','scope':name,'feature':key,'patient_id':pid,'n':int(co.sum()),
                         'trio_residual':b,'epithelial_residual':h,'control_residual':c}
                        for pid,b,h,c in zip(cl.index[co],target,y,nc))
        if name=='clinical_histology':
            ok &= neg['Myeloid'].notna()&neg['CAF'].notna()
            m=m.loc[ok.loc[m.index]].assign(myeloid=neg['Myeloid'].loc[ok],caf=neg['CAF'].loc[ok])
            fit=sm.OLS(panel.loc[ok],m).fit(cov_type='HC3')
            ci=fit.conf_int().loc['epithelial'].tolist()
            estimates.append({'scope':name,'metric':'epithelial_HC3_with_cell_programs','feature':'Score_Trio',
                              'n':int(ok.sum()),'estimate':fit.params.epithelial,'lo':ci[0],
                              'hi':ci[1],'p':fit.pvalues.epithelial})
    # Reuse the Gate 2 pre-outcome W27 NAT reference. Paired outcome resampling is by patient.
    base=table('W27_paired_native_screen.tsv',index_col='gene').RNA_NAT_ref_threshold
    paired=table('zenodo_paired_rna_patient_long.tsv',folder=V2.parents[1]/'plot_data/gate2')
    x=paired.pivot(index='patient_id',columns='gene',values='tumor_value')[list(MARKERS)]
    assert x.shape==(126,4)
    fired=np.log2(x+1).gt(base.loc[list(MARKERS)],axis=1)
    flags=pd.DataFrame({'Trio_any':fired[list(PANEL)].any(axis=1),'PROM1':fired.PROM1,'EPCAM':fired.EPCAM})
    draw=np.random.default_rng(SEED).integers(len(x),size=(1000,len(x)))
    b={g: flags[g].to_numpy()[draw].mean(axis=1) for g in flags}
    for k in (*flags,'Trio_minus_PROM1','Trio_minus_EPCAM'):
        if k in flags:
            f=flags[k]; boot=b[k]; n_positive=int(f.sum()); value=f.mean()
        else:
            k0=k.partition('_minus_')[2]; boot=b['Trio_any']-b[k0]; n_positive=np.nan
            value=flags.Trio_any.mean()-flags[k0].mean()
        lo,hi=np.quantile(boot,[.025,.975]); estimates.append({'scope':'paired_RNA_W27_NAT','metric':'patient_coverage',
            'feature':k,'n':len(x),'n_positive':n_positive,'estimate':value,'lo':lo,'hi':hi,'bootstrap_B':1000})
        if k in flags:
            long.extend({'record_type':'coverage_patient','scope':'paired_RNA_W27_NAT','feature':k,
                         'patient_id':i,'n':len(x),'value':int(v)} for i,v in flags[k].items())
        long.extend({'record_type':'coverage_bootstrap','scope':'paired_RNA_W27_NAT','feature':k,
                     'n':len(x),'value':v,'bootstrap_id':i} for i,v in enumerate(boot,1))
    s=pd.DataFrame(estimates); s['q_family']=s.groupby('metric').p.transform(bh); s['q_gate']=bh(s.p)
    tsv(s,'discovery_frozen_trio_summary.tsv')
    tsv(pd.DataFrame(long),'discovery_trio_coverage_and_c3.tsv',PLOT)
    tsv(scaling,'discovery_trio_protein_scaling.tsv')
    return s


if __name__=='__main__':
    print(run_discovery()[['scope','feature','n','estimate','p']].to_string(index=False),flush=True)
