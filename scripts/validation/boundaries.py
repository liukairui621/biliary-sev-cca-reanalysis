"""Gate 5 cancer-only CA19-9 coverage and donor-wise brushing dilution."""
from datetime import datetime, timezone
import math
import re

import numpy as np
import pandas as pd
from scipy import stats

from common import FILES, ID, MARKERS, PANEL, PLOT, RES, ROOT, SEED, Workbook, bh, boot_fraction, digest, flt, scores, standardize, table, tsv, verify_freeze, write_json
from discovery import tumor_data


def fu_data():
    b=Workbook(FILES['FU']); rows=iter(b.rows('S1A. Clinical info'))
    next(rows); header=b.cells(next(rows)); assert header['Q'].startswith('CA19-9') and header['U']=='TNM stage'
    clin=[]
    for i,row in enumerate(rows,3):
        d=b.cells(row)
        if re.fullmatch(r'\d+',d.get('A','')):
            clin.append({'patient_id':d['A'],'ca19_raw':d['Q'],'ca19_exact':flt(d['Q']),
                         'tnm':d['U'],'anatomy':'iCCA','cholelithiasis':d['G'], 'clinical_source_row':i})
    cl=pd.DataFrame(clin).set_index('patient_id'); assert len(cl)==262 and cl.index.is_unique
    cl['normal_CA19']=cl.ca19_exact.lt(37); cl['high_CA19']=cl.ca19_exact.ge(37)
    cl['early']=cl.tnm.str.fullmatch(r'I{1,2}[A-C]?'); cl['tnm_evaluable']=cl.tnm.ne('')
    assays={}
    for kind,sheet in [('protein','S1D. proteins expression'),('RNA','S1C. mRNA expression')]:
        rows=iter(b.rows(sheet)); next(rows); next0=b.cells(next(rows)); rawhead=b.cells(next(rows)) if kind=='protein' else next0
        members={k:v for k,v in rawhead.items() if v in cl.index}
        assert len(members)==(214 if kind=='protein' else 255) and len(set(members.values()))==len(members)
        values={}; coords={}
        for i,row in enumerate(rows,4 if kind=='protein' else 3):
            x=b.cells(row,{'A','B'} if kind=='protein' else {'A'},limit=2)
            g=x.get('A','')
            if g not in MARKERS or (kind=='protein' and x.get('B')!=ID[g]):
                continue
            if g in values:
                raise ValueError(f'{sheet}: duplicate exact gene/accession {g}')
            d=b.cells(row,set(members)); values[g]=[flt(d.get(k)) for k in members]; coords[g]=i
        assert set(values)==set(MARKERS),(sheet,values.keys())
        a=pd.DataFrame(values,index=list(members.values())).rename_axis('patient_id')
        assays[kind]=(cl.loc[a.index].copy(),a,coords)
    return assays


def zenodo_data():
    old,protein=tumor_data()
    cl=pd.DataFrame({'ca19_raw':old.CA19_9_raw,'ca19_exact':old.CA19_9,'anatomy':old.Anatomy,
        'anatomy_detail':old.Anatomy_source,'clinical_source_row':old.clinical_source_row,'cholelithiasis':old.Cholelithiasis,
        'tnm':old.iCCA_stage.where(old.Anatomy.eq('iCCA'),old.eCCA_stage),'early':old.early},index=old.index)
    cl['normal_CA19']=cl.ca19_exact.lt(37)|cl.ca19_raw.str.replace(' ','').eq('<0.6')
    cl['high_CA19']=cl.ca19_exact.ge(37)
    cl['tnm_evaluable']=cl.tnm.notna() & cl.tnm.astype(str).str.match(r'^(I|II|III|IV)[ABC]?$',case=False)
    r=table('zenodo_paired_rna_patient_long.tsv',folder=ROOT/'plot_data/gate2')
    tr=r.pivot(index='patient_id',columns='gene',values='tumor_value')[list(MARKERS)]
    nt=r.pivot(index='patient_id',columns='gene',values='nat_value')[list(MARKERS)]
    pcoords={g:int(i) for g,i in table('W050_source_qualification.tsv').set_index('gene').T1_6_row.dropna().items() if g in MARKERS}
    rcoords=r.drop_duplicates('gene').set_index('gene').source_row.loc[list(MARKERS)].astype(int).to_dict()
    assert len(cl)==217 and len(tr)==126 and set(tr.index)==set(nt.index)
    return {'protein':(cl,protein[list(MARKERS)],pcoords), 'RNA':(cl.loc[tr.index],tr,rcoords)},nt


def classify(x,clinical,nat=None):
    if nat is None:
        threshold=x.quantile(.75)
        state=x.gt(threshold,axis=1).where(x.notna())
        name='unlabelled_within_assay_q75'
    else:
        threshold=nat.quantile(.95)
        state=x.gt(threshold,axis=1).where(x.notna()&nat.notna())
        name='paired_RNA_NAT_q95'
    cov=pd.DataFrame(index=x.index)
    for g in MARKERS:
        cov[g]=state[g].astype('float64')
    m=cov[list(PANEL)]
    cov['Trio_any']=m.eq(1).any(axis=1).astype(float).where(m.eq(1).any(axis=1)|m.notna().all(axis=1))
    return cov, threshold, name


def coverage_rows(cl,cov,cohort,assay,rule):
    strata={'all':pd.Series(True,index=cl.index), 'CA19_lt37':cl.normal_CA19,'CA19_ge37':cl.high_CA19,
            'early_CA19_lt37':cl.normal_CA19&cl.early,'TNM_I_II':cl.early,
            'stone_yes':cl.cholelithiasis.eq('Yes')}
    if cohort=='Zenodo':
        strata.update({'eCCA':cl.anatomy.eq('eCCA'),'iCCA':cl.anatomy.eq('iCCA')})
    out=[]
    for s,mask in strata.items():
        for g in cov:
            z=cov.loc[mask,g].dropna()
            val,l,h=boot_fraction(z)
            out.append({'cohort':cohort,'assay':assay,'stratum':s,'feature':g,'threshold_rule':rule,
                        'n_eligible':int(mask.sum()),'n_evaluable':len(z),'n_positive':int(z.sum()),
                        'estimate':val,'lo':l,'hi':h,'bootstrap_repeats':1000})
        for bench in ('PROM1','EPCAM'):
            t=cov.loc[mask,['Trio_any',bench]].dropna()
            if not len(t):
                continue
            d=t.Trio_any.to_numpy()-t[bench].to_numpy()
            idx=np.random.default_rng(SEED).integers(len(d),size=(1000,len(d)))
            lo,hi=np.quantile(d[idx].mean(axis=1),[.025,.975]); positives=int((d==1).sum()); negatives=int((d==-1).sum())
            p=stats.binomtest(positives,positives+negatives,.5).pvalue if positives+negatives else 1.
            out.append({'cohort':cohort,'assay':assay,'stratum':s,'feature':'Trio_minus_'+bench,'threshold_rule':rule,
                'n_eligible':int(mask.sum()),'n_evaluable':len(t),'n_positive':np.nan,'estimate':d.mean(),'lo':lo,'hi':hi,
                'bootstrap_repeats':1000,'p':p,'discordant_trio_only':positives,'discordant_benchmark_only':negatives})
    return out


def boundaries():
    t0=datetime.now(timezone.utc).isoformat()
    ze,nat=zenodo_data(); fu=fu_data()
    long=[]; res=[]; sr=[]; thresh=[]; counts=[]
    for cohort,items in [('FU-iCCA',fu),('Zenodo',ze)]:
        for assay,(cl,a,loc) in items.items():
            paired=nat if cohort=='Zenodo' and assay=='RNA' else None
            cv,q,rule=classify(a,cl,paired)
            if cohort=='FU-iCCA' and assay=='protein':
                # Author log-scale centered proteome. Negative and zero finite values are observed.
                v=a.copy()
                scale='author_centered_log2_protein'
            else:
                if a.lt(0).any().any():raise ValueError('Negative value in expected linear molecular matrix')
                v=np.log2(a+1)
                scale='log2_linear_plus_one'
            score=scores(standardize(v)[0])
            coords=[{'cohort':cohort,'assay':assay,'feature':g,'threshold':q[g], 'definition':rule,
                     'source_row':loc.get(g), 'source_abundance_scale':scale} for g in MARKERS]
            thresh.extend(coords)
            res.extend(coverage_rows(cl,cv,cohort,assay,rule))
            if paired is not None:
                pos=np.log2(a+1)-np.log2(paired+1)
                c2=pos.gt(1).astype(float).where(pos.notna()); c2['Trio_any']=c2[list(PANEL)].eq(1).any(axis=1).astype(float)
                res.extend(coverage_rows(cl,c2,cohort,assay,'paired_log2_one_plus_T_minus_NAT_gt1'))
            f=cl.join(a.add_prefix('raw_')).join(cv.add_prefix('positive_')).join(score[['Score_Trio','Score_EPCAM']])
            f['cohort']=cohort; f['assay']=assay; f['threshold_rule']=rule
            f['ca19_group']=np.select([f.normal_CA19,f.high_CA19],['lt37','ge37'],'not_evaluable')
            f['tumor_sampling_unit']='individual_patient'
            long.append(f.reset_index())
            main=score.Score_Trio
            low=main.loc[cl.normal_CA19].dropna().to_numpy(); high=main.loc[cl.high_CA19].dropna().to_numpy()
            if min(len(low),len(high))>=3:
                u=stats.mannwhitneyu(low,high,alternative='two-sided')
                rng=np.random.default_rng(SEED)
                dist=np.median(rng.choice(low,size=(1000,len(low))),axis=1)-np.median(rng.choice(high,size=(1000,len(high))),axis=1)
                lo,hi=np.quantile(dist,[.025,.975])
                sr.append({'cohort':cohort,'assay':assay,'metric':'normal_minus_high_CA19_median','n':len(low)+len(high),
                           'n_normal':len(low),'n_high':len(high),'estimate':np.median(low)-np.median(high),
                           'lo':lo,'hi':hi,'p':u.pvalue,'cliff_delta':2*u.statistic/(len(low)*len(high))-1})
            eligible=cl.ca19_exact.gt(0)&main.notna()
            a0=main.loc[eligible].to_numpy(); ca=np.log10(cl.ca19_exact.loc[eligible].to_numpy())
            sp=stats.spearmanr(a0,ca)
            rng=np.random.default_rng(SEED); ds=rng.integers(len(ca),size=(1000,len(ca)))
            rank0=stats.rankdata(a0[ds],axis=1); rank1=stats.rankdata(ca[ds],axis=1)
            rank0-=rank0.mean(axis=1,keepdims=True); rank1-=rank1.mean(axis=1,keepdims=True)
            rs=(rank0*rank1).sum(axis=1)/np.sqrt((rank0**2).sum(axis=1)*(rank1**2).sum(axis=1))
            lo,hi=np.nanquantile(rs,[.025,.975]); sr.append({'cohort':cohort,'assay':assay,'metric':'continuous_log10_CA19_Spearman',
                'n':int(eligible.sum()),'estimate':sp.statistic,'lo':lo,'hi':hi,'p':sp.pvalue})
            counts.append({'cohort':cohort,'assay':assay,'n':len(cl),'normal':int(cl.normal_CA19.sum()),
                           'high':int(cl.high_CA19.sum()),'early_normal':int((cl.normal_CA19&cl.early).sum()),
                           'stage_available':int(cl.tnm_evaluable.sum()), 'early_all':int(cl.early.sum()),
                           'eCCA':int(cl.anatomy.eq('eCCA').sum()),'stone':int(cl.cholelithiasis.eq('Yes').sum()),
                           'complete_score_n':int(main.notna().sum())})
    cs=pd.DataFrame(counts); assert cs.normal.tolist()==[95,112,71,44],cs
    tsv(pd.concat(long,ignore_index=True),'ca199_normal_dual_cohort_patient_long.tsv',PLOT)
    tsv(cs,'ca199_denominators.tsv')
    tsv(pd.DataFrame(thresh),'ca199_coverage_thresholds.tsv')
    tsv(pd.DataFrame(res),'ca199_coverage_and_contrasts.tsv')
    tsv(pd.DataFrame(sr),'ca199_stability_and_spearman.tsv')
    return counts, {'FU_workbook_opened_utc':t0,'FU_source_sha256':digest(FILES['FU'])}


def brushing():
    t=table('GSE151530_donor_lineage_candidate_long.tsv',folder=ROOT/'plot_data/gate2')
    genes=[*MARKERS,'CLIC1']; levels=[0,.05,.10,.15,.30,.50,1.]
    t=t.loc[t.lineage.isin(['Malignant cells','TAMs','CAFs']) & t.gene.isin(genes)]
    a=t.pivot(index='donor_id',columns=['lineage','gene'],values='cpm').dropna()
    assert len(a)==9 and a.index.is_unique
    bg=(a['TAMs']+a['CAFs'])/2
    frame=pd.concat([pd.DataFrame((1-f)*bg+f*a['Malignant cells']).assign(malignant_fraction=f) for f in levels])
    frame=frame.reset_index().set_index(['donor_id','malignant_fraction']).sort_index()
    z,settings=standardize(np.log2(frame[genes]+1)); s=scores(z)[['Score_Trio','Score_EPCAM','CLIC1']]
    base=s.xs(0,level='malignant_fraction')
    sd=base.std(ddof=1).replace(0,np.nan)
    d=s-base.reindex(s.index.get_level_values(0)).set_axis(s.index)
    w=s.stack().rename('score').to_frame().join(d.stack().rename('delta_vs_0')).join((d/sd).stack().rename('delta_over_between_donor_baseline_sd'))
    w=w.reset_index().rename(columns={'level_2':'feature'})
    assert len(w)==189
    tsv(w,'gse151530_brushing_dilution_donor_curves.tsv',PLOT)
    tsv(settings,'gse151530_brushing_score_scaling.tsv')
    res=[]
    for (f,g),sub in w.groupby(['malignant_fraction','feature']):
        z=sub.delta_vs_0.to_numpy()
        p=stats.wilcoxon(z,alternative='two-sided').pvalue if np.any(z!=0) else 1.
        d=np.random.default_rng(SEED).choice(z,size=(1000,len(z))); low,hi=np.quantile(np.median(d,axis=1),[.025,.975])
        res.append({'fraction':f,'feature':g,'n_donors':len(z),'nonzero_pairs':int((z!=0).sum()),'p':p if f else np.nan,
                    'median_paired_delta':np.median(z),'lo':low,'hi':hi,
                    'median_delta_over_baseline_SD':sub.delta_over_between_donor_baseline_sd.median(),
                    'n_positive_donor_differences':int((z>0).sum()),
                    'model':'within donor CPM mixture with equal contributions of TAM and CAF to background'})
    rr=pd.DataFrame(res);rr['q_family']=rr.groupby('feature').p.transform(bh);rr['q_gate']=bh(rr.p)
    tsv(rr,'gse151530_low_purity_brushing_simulation.tsv')
    return rr.loc[rr.fraction.isin([.10,.15])].to_dict('records')


if __name__=='__main__':
    verify_freeze()
    counts,contact=boundaries()
    brush=brushing()
    write_json(RES/'boundaries_gate_checkpoint.json',{'ca19_denominators':counts,'brushing_10_15':brush,
        'FU_new_gate_contact':contact,'FU_prior_contact_history':'scouted_outcome','FU_current_use':'boundary_coverage',
        'interpretation':'Cancer-only molecular expression coverage and donor pseudobulk simulation.'})
    print('Gate 5 clinical boundary denominators:',counts,flush=True)
