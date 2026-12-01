"""Gate 2 tissue and paired RNA analyses, isolated from external cohort data."""
import math
import os
from pathlib import Path
import re

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

from shared import CAND, PROTEINS, NEG, CONFIG, RAW, ROOT, RES, PLOT, as_float, bh, digest, record, tsv
from sheetdata import Workbook

T1 = RAW / "zenodo_7708351/Supplementary_Table_1.xlsx"
T3 = RAW / "zenodo_7708351/Supplementary_Table_3.xlsx"
CLIN = "1. Clinical_information"
RNA = "5. RNA_Seq (FPKM)"
MASS = "6. Protein_profiling"
HMAP = "2. CCAs_NATs_heatmap"
SUM = "12. Protein_TN_del30%_TN_diff"
ANCHORS = tuple(CONFIG["tissue_C3_reference"])
CONTROLS = tuple(g for rows in NEG.values() for g in rows)
ORTHOGONAL = ("ALB","KRT8","KRT18","PTPRC","VIM","PECAM1","CD68","EPCAM")
WANTED = set(CAND + CONTROLS + ANCHORS + ORTHOGONAL)
POOL_SCORE = "Locked_6_protein_pool"
NAT = "NAT"

def get_table(book, sheet, genes=WANTED, start=2, excluded_ambiguous=None):
    it = iter(book.rows(sheet))
    head = book.cells(next(it))
    columns = {k:v.strip() for k,v in head.items() if k != 'A' and v.strip()}
    if len(set(columns.values())) != len(columns):
        raise ValueError(f"Duplicate sample headers in {sheet}")
    out = {}
    coords = {}
    total = 0
    for i,row in enumerate(it,2):
        if i < start:
            continue
        g = book.cells(row, {'A'}, limit=1).get("A","").strip()
        if not g or g.startswith("HALLMARK_"):
            continue
        total += 1
        if g not in genes:
            continue
        if excluded_ambiguous is not None and g in excluded_ambiguous:
            continue
        if g in out:
            if excluded_ambiguous is None:
                raise ValueError(f"Ambiguous identifier {g} in {sheet}")
            excluded_ambiguous.add(g)
            del out[g]
            del coords[g]
            continue
        d = book.cells(row, set(columns))
        out[g] = [as_float(d.get(k)) for k in columns]
        coords[g] = i
    df = pd.DataFrame.from_dict(out, orient="index",columns=list(columns.values()))
    df.index.name="gene"
    return df, coords, total

def read_clin(book):
    it=iter(book.rows(CLIN))
    head=book.cells(next(it))
    fields={"A":"patient_id","B":"Sex","C":"Age","H":"Anatomy_source","I":"Anatomy","M":"RNA_T","N":"RNA_NAT",
            "O":"Protein_T","P":"Protein_NAT","X":"CA19_9_raw","Y":"CEA_raw","AA":"TBIL","AC":"GGT","AE":"TBA_raw",
            "AH":"Cholelithiasis","AI":"Jaundice","AR":"eCCA_stage","AS":"iCCA_stage","AX":"ABSOLUTE_cellularity",
            "AY":"Histology_cellularity"}
    data=[]
    for i,row in enumerate(it,2):
        d=book.cells(row,set(fields))
        if not d.get("A","").strip():
            continue
        v={k:d.get(c,"").strip() for c,k in fields.items()}
        v["clinical_source_row"]=i
        data.append(v)
    clin=pd.DataFrame(data).set_index("patient_id")
    if len(clin)!=217 or not clin.index.is_unique:
        raise ValueError("Clinical identifier count")
    for f in ("Age","TBIL","GGT","Histology_cellularity","ABSOLUTE_cellularity"):
        clin[f]=clin[f].map(as_float)
    for f in ("CA19_9","CEA","TBA"):
        clin[f]=clin[f+"_raw"].map(as_float)
    token=clin.TBA_raw.str.extract(r"^>\s*(\d+(?:\.\d+)?)$",expand=False).map(as_float)
    clin["TBA_right_censored"]=token.notna()
    clin["TBA_value_or_bound"]=clin.TBA.fillna(token)
    clin["known_binary"]=(clin.Cholelithiasis.isin(["Yes","No"]) & clin.Jaundice.isin(["Yes","No"]))
    clin["five_complete"]=clin.known_binary & clin.Anatomy.isin(["eCCA","iCCA"]) & clin[["TBIL","GGT"]].notna().all(axis=1)
    clin["strict"]=clin.five_complete & clin.CA19_9.notna()
    clin["CA19_9_qualifies_as_interval"]=clin.CA19_9.notna() | clin.CA19_9_raw.str.fullmatch(r"[<>]\s*\d+(?:\.\d+)?")
    clin["early"]=clin.eCCA_stage.where(clin.Anatomy=="eCCA",clin.iCCA_stage).isin(["I","IA","IB","II","IIA","IIB"])
    return clin, head

def paired_table(matrix,pairs,coords,assay):
    rows=[]
    distributions=[]
    for g in CAND:
        if g not in matrix.index:
            continue
        t=matrix.loc[g,pairs[:,1]].to_numpy()
        n=matrix.loc[g,pairs[:,2]].to_numpy()
        d=t-n
        for j,pair in enumerate(pairs):
            distributions.append({"gene":g,"patient_id":pair[0],"anatomy":pair[3],
                                  "tumor_id":pair[1],"nat_id":pair[2],"tumor_value":t[j],
                                  "nat_value":n[j],"difference_T_minus_NAT":d[j],"assay":assay,
                                  "source_row":coords[g]})
        for group in ("ALL","iCCA","eCCA"):
            select=np.ones(len(t),dtype=bool) if group=="ALL" else pairs[:,3]==group
            use=select & np.isfinite(d)
            dd=d[use]
            if len(dd) and np.any(dd!=0):
                stat,p=stats.wilcoxon(dd,zero_method="wilcox",correction=False,method="approx")
            else:
                stat,p=(0.,1.) if len(dd) else (np.nan,np.nan)
            rows.append({"analysis_id":f"{assay}_{group}_{g}","family":f"{assay}_{group}","gene":g,
                         "anatomy":group,"n_pairs":int(use.sum()),"n_nonzero_differences":int(np.sum(dd!=0)),
                         "median_difference":np.median(dd) if len(dd) else np.nan,
                         "median_tumor":np.median(t[use]) if len(dd) else np.nan,
                         "median_nat":np.median(n[use]) if len(dd) else np.nan,
                         "positive_pairs_n":int((dd>0).sum()),"ties_n":int((dd==0).sum()),
                         "positive_fraction":float(np.mean(dd>0)) if len(dd) else np.nan,
                         "wilcoxon_statistic":stat,"p":p,"source_row":coords[g]})
    return pd.DataFrame(rows),pd.DataFrame(distributions)

def author_summary(book, paired_matrix, mass):
    iterator=iter(book.rows(SUM))
    header=book.cells(next(iterator))
    if [header[c] for c in "ACEFGH"] != ["Gene","wilcox_stat_pval","NAT","Tumor","FC","Log FC"]:
        raise ValueError("Author summary headers changed")
    rows=[]
    for i,row in enumerate(iterator,2):
        d=book.cells(row,set("ABCDEFGH"))
        if not d.get("A",""):
            continue
        item={"gene":d["A"],"source_row":i,"author_wilcoxon_W":as_float(d["B"]),
              "author_p":as_float(d["C"]),"author_BH":as_float(d["D"]),
              "NAT_author_mean":as_float(d["E"]),"T_author_mean":as_float(d["F"]),
              "author_FC_NAT_over_T":as_float(d["G"]),"author_log2_FC_NAT_over_T":as_float(d["H"])}
        rows.append(item)
    frame=pd.DataFrame(rows)
    frame["BH_recalculated_testable_only"]=bh(frame.author_p)
    frame["BH_recalculated_6991"]=np.minimum(1.0,frame.BH_recalculated_testable_only*
                                              len(frame)/frame.author_p.notna().sum())
    frame["BH_absolute_difference"]=abs(frame.author_BH-frame.BH_recalculated_6991)
    frame["fold_T_over_NAT"]=frame.T_author_mean/frame.NAT_author_mean
    frame["log2fold_T_over_NAT"]=np.log2(frame.fold_T_over_NAT.where(frame.fold_T_over_NAT>0))
    frame["fold_recalculation_abs_log2diff"]=abs(frame.log2fold_T_over_NAT+frame.author_log2_FC_NAT_over_T)
    out=frame[frame.gene.isin(CAND)].copy()
    out["author_p_BH_within_6"]=bh(out.author_p)
    out["same_gene_individual_matrix_available"]=out.gene.isin(paired_matrix.index)
    out["individual_wilcoxon_recalculation_status"]=np.where(out.same_gene_individual_matrix_available,"PAIRED_STAT_IN_SEPARATE_TABLE","NOT_ESTIMABLE_NO_INDIVIDUAL_FEATURE_ROW")
    out["T1_6_arithmetic_mean_217"]=out.gene.map(mass.mean(axis=1))
    out["summary_tumor_mean_alignment_fraction"]=abs(out.T1_6_arithmetic_mean_217-out.T_author_mean)/out.T_author_mean
    return frame,out

def z(x):
    sd=x.std(ddof=1)
    return (x-x.mean())/sd if sd>1e-10 else x*np.nan

def regress(y, x):
    if len(y)<=x.shape[1]+2 or np.linalg.matrix_rank(x)<x.shape[1]:
        return None
    return sm.OLS(y, x).fit(cov_type="HC3")

def residual(y,x):
    return y-x@np.linalg.lstsq(x,y,rcond=None)[0]

def corr(a,b):
    if np.std(a)<1e-10 or np.std(b)<1e-10:
        return np.nan
    return float(np.corrcoef(a,b)[0,1])

def dependent_p(r1, r2, r_cross, n_effective, official=False):
    if not np.isfinite([r1,r2,r_cross]).all() or n_effective < 10:
        return np.nan
    r1a,r2a=np.clip(np.abs([r1,r2]),0,.999999)
    orientation=(1 if r1>=0 else -1)*(1 if r2>=0 else -1)
    r12=np.clip(abs(r_cross) if official else orientation*r_cross,-.999999,.999999)
    rbar=(r1a*r1a+r2a*r2a)/2
    f=min(1.,(1-r12)/(2*(1-rbar)))
    h=(1+(1 if official else -1)*f*rbar)/(1-rbar)
    stat=(np.arctanh(r1a)-np.arctanh(r2a))*math.sqrt((n_effective-3)/(2*(1-r12)*h))
    return float(2*stats.norm.sf(abs(stat)))

def analyze_clin(clin,mass):
    mf=mass.T.reindex(clin.Protein_T).set_axis(clin.index)
    long=mf.loc[:,list(PROTEINS)].reset_index().melt(id_vars="patient_id",var_name="gene",value_name="author_abundance")
    long=long.merge(clin.reset_index().drop(columns=["RNA_T","RNA_NAT"]),on="patient_id",validate="many_to_one")
    v=mf.where(mf>0)
    expr=np.log2(v)
    cov=pd.DataFrame({"log1p_TBIL":np.log1p(clin.TBIL.where(clin.TBIL>=0)),
                      "log1p_GGT":np.log1p(clin.GGT.where(clin.GGT>=0)),
                      "Jaundice_yes":clin.Jaundice.eq("Yes").astype(float),
                      "Stone_yes":clin.Cholelithiasis.eq("Yes").astype(float),
                      "Site_eCCA":clin.Anatomy.eq("eCCA").astype(float)},index=clin.index)
    if not set(ANCHORS).issubset(expr):
        raise ValueError("Prespecified epithelial reference markers are missing")
    pre_standardized=expr.apply(z)
    anchors=pre_standardized.loc[:,list(ANCHORS)].mean(axis=1,skipna=False)
    scores=pd.DataFrame(index=expr.index)
    measured={}
    for name, genes in NEG.items():
        available=[g for g in genes if g in expr]
        if len(available)<2:
            raise ValueError(f"Insufficient registered control rows for {name}")
        scores[name]=pre_standardized.loc[:,available].mean(axis=1,skipna=False)
        measured[name]={"measured":available,"unmeasured":sorted(set(genes)-set(available))}
    expr[POOL_SCORE]=pre_standardized.loc[:,list(PROTEINS)].mean(axis=1,skipna=False)
    base=cov.assign(Epithelial_Anchor=anchors)
    specs=[
      ("main_strict",clin.strict,base,False),
      ("five_covariates",clin.five_complete,base,False),
      ("TypeB1_TBA_exact",clin.strict & clin.TBA.notna(),base.assign(log1p_TBA=np.log1p(clin.TBA)),False),
      ("TypeB1_TBA_bound",clin.five_complete & clin.CA19_9_qualifies_as_interval & clin.TBA_value_or_bound.notna(),base.assign(
          log1p_TBA=np.log1p(clin.TBA_value_or_bound),TBA_right_censored=clin.TBA_right_censored.astype(float)),False),
      ("TypeB2_rank",clin.strict,base,True),
      ("TypeB3_Epithelial_by_site",clin.strict,base.assign(Interaction=anchors*cov.Site_eCCA),False),
      ("TypeB3_iCCA",clin.strict & clin.Anatomy.eq("iCCA"),base.drop(columns="Site_eCCA"),False),
      ("TypeB3_eCCA",clin.strict & clin.Anatomy.eq("eCCA"),base.drop(columns="Site_eCCA"),False)
    ]
    fits=[]
    for spec,mask,x,rank in specs:
        for g in (*PROTEINS,POOL_SCORE):
            use=mask & x.notna().all(axis=1) & expr[g].notna()
            zfull=x.loc[use].copy()
            outcome=expr.loc[use,g]
            if rank:
                zfull=zfull.rank()
                outcome=outcome.rank()
            dropped=[]
            if spec in {"TypeB3_iCCA", "TypeB3_eCCA"}:
                dropped=[c for c in zfull if c != "Epithelial_Anchor" and zfull[c].nunique() == 1]
                zfull=zfull.drop(columns=dropped)
            zfull["Epithelial_Anchor"]=z(zfull.Epithelial_Anchor)
            if spec=="TypeB3_Epithelial_by_site":
                zfull["Interaction"]=zfull.Epithelial_Anchor*zfull.Site_eCCA
            xv=sm.add_constant(zfull,has_constant="add")
            fit=regress(outcome,xv)
            tested="Interaction" if spec=="TypeB3_Epithelial_by_site" else "Epithelial_Anchor"
            out=dict(analysis_id=f"protein_{spec}_{g}",family=f"protein_{spec}",specification=spec,gene=g,
                     n_clinically_eligible=int(mask.sum()),n_patient=int(use.sum()),
                     estimated_term=tested,model="rank_HC3" if rank else "OLS_HC3",
                     design_rank=int(np.linalg.matrix_rank(xv)),constant_stratum_covariates=",".join(dropped),
                     coefficient=np.nan,ci_low=np.nan,ci_high=np.nan,p=np.nan)
            if fit is not None:
                out.update(coefficient=fit.params[tested],ci_low=fit.conf_int().loc[tested,0],
                           ci_high=fit.conf_int().loc[tested,1],p=fit.pvalues[tested])
            fits.append(out)
    pairs=[]
    rich=[]
    for scope,m0,x in (
      ("clinical_strict",clin.strict,cov),
      ("clinical_plus_histology_purity",clin.strict & clin.Histology_cellularity.notna(),cov.assign(histology_cellularity=clin.Histology_cellularity))
    ):
        for g in (*PROTEINS,POOL_SCORE):
            for axis in NEG:
                use=m0 & x.notna().all(axis=1) & anchors.notna() & expr[g].notna() & scores[axis].notna()
                matr=sm.add_constant(x.loc[use],has_constant="add").to_numpy()
                n=int(use.sum())
                if n<10:
                    continue
                rank=int(np.linalg.matrix_rank(matr))
                e_y=residual(anchors.loc[use].to_numpy(),matr)
                e_g=residual(expr.loc[use,g].to_numpy(),matr)
                e_c=residual(scores.loc[use,axis].to_numpy(),matr)
                rho=corr(e_y,e_g)
                rhoc=corr(e_y,e_c)
                r12=corr(e_g,e_c)
                ne=n-rank+1
                p=dependent_p(rho,rhoc,r12,ne)
                pa=dependent_p(rho,rhoc,r12,ne,official=True)
                dd=abs(rho)-abs(rhoc)
                primary=regress(expr.loc[use,g],sm.add_constant(x.loc[use].assign(Epithelial_Anchor=anchors.loc[use]),has_constant="add"))
                pp=primary.pvalues["Epithelial_Anchor"] if primary is not None else np.nan
                pairs.append({"analysis_id":f"C3_{scope}_{g}_{axis}","family":f"C3_{scope}_{axis}","scope":scope,
                              "gene":g,"negative_control":axis,"n_patient":n,"covariate_rank":rank,"effective_n":ne,
                              "r_target":rho,"r_neg":rhoc,"r_target_neg":r12,"delta_abs_r":dd,"p":p,
                              "official_formula_p":pa,"p_primary_hc3":pp,
                              "strict_C3":bool(dd>=.05 and p<.05 and rho>0),
                              "strict_C3_official_formula":bool(dd>=.05 and pa<.05 and rho>0)})
                rich.extend({"scope":scope,"gene":g,"control":axis,"patient_id":k,
                             "residual_epithelial_score":a,"residual_target":b,"residual_control":c}
                             for k,a,b,c in zip(clin.index[use],e_y,e_g,e_c))
    return long,pd.DataFrame(fits),pd.DataFrame(pairs),pd.DataFrame(rich),measured

def main():
    path=T1 if T1.is_file() else Path(os.environ["GATE2_PROVISIONAL_T1"])
    book=Workbook(path)
    sup=Workbook(T3)
    clin,columns=read_clin(book)
    rna,rc,nr=get_table(book,RNA)
    mass,mc,nm=get_table(book,MASS)
    paired_prot,pc,nh=get_table(sup,HMAP,start=3)
    right=set(paired_prot.columns)
    if len(right)!=414:
        raise ValueError("Paired heatmap column count changed")
    for c in ("RNA_T","RNA_NAT"):
        clin[c]=clin[c].str.replace("_","-",regex=False)
    rsel=clin.RNA_T.isin(rna.columns)&clin.RNA_NAT.isin(rna.columns)
    psel=clin.Protein_T.isin(right)&clin.Protein_NAT.isin(right)&clin.Protein_NAT.ne("")
    if rsel.sum()!=126 or psel.sum()!=197 or not clin.Protein_T.isin(mass.columns).all():
        raise ValueError("Discovery sample mapping did not reconcile")
    pairs=clin.loc[rsel,["RNA_T","RNA_NAT","Anatomy"]].reset_index().to_numpy()
    pro_pairs=clin.loc[psel,["Protein_T","Protein_NAT","Anatomy"]].reset_index().to_numpy()
    rstats,rdist=paired_table(rna,pairs,rc,"paired_rna")
    pst,pdist=paired_table(paired_prot,pro_pairs,pc,"paired_proteome")
    sums,cand_sums=author_summary(sup,paired_prot,mass)
    long,fit,c3,rich,measured=analyze_clin(clin,mass)
    tsv(rstats,"zenodo_paired_rna.tsv")
    tsv(rdist,"zenodo_paired_rna_patient_long.tsv",PLOT)
    if len(pst):
        tsv(pst,"zenodo_paired_protein.tsv")
        tsv(pdist,"zenodo_paired_protein_patient_long.tsv",PLOT)
    tsv(sums,"zenodo_author_protein_bh.tsv")
    tsv(cand_sums,"zenodo_author_protein_candidates.tsv")
    tsv(long,"zenodo_tumor_protein_clinical_long.tsv",PLOT)
    tsv(fit,"zenodo_clinical_adjustment.tsv")
    tsv(c3,"zenodo_c3_specificity.tsv")
    tsv(rich,"zenodo_c3_residual_patient_long.tsv",PLOT)
    tsv(clin.reset_index(),"zenodo_patient_linkage.tsv")
    tsv(rna,"zenodo_rna_features.tsv",index=True)
    tsv(mass,"zenodo_tumor_protein_features.tsv",index=True)
    tsv(paired_prot,"zenodo_heatmap_features.tsv",index=True)
    positive=[]
    for gene,expect in (("KRT7","T"),("KRT19","T"),("ALB","NAT")):
        if gene not in rna.index:
            continue
        d=rna.loc[gene,pairs[:,1]].to_numpy()-rna.loc[gene,pairs[:,2]].to_numpy()
        med=float(np.nanmedian(d))
        positive.append({"gene":gene,"expected_higher":expect,"paired_n":int(np.isfinite(d).sum()),
                         "median_T_minus_NAT":med,"direction_pass":bool(med>0 if expect=="T" else med<0),"source_row":rc[gene]})
    tsv(pd.DataFrame(positive),"zenodo_c1_direction.tsv")
    deconvolution=[]
    for g in CAND:
        deconvolution.append({"gene":g,"T1_6_row":mc.get(g),"T3_2_row":pc.get(g),"n_T1_6_numeric":int(mass.loc[g].notna().sum()) if g in mass.index else 0,
          "n_T1_6_explicit_zeros":int(mass.loc[g].eq(0).sum()) if g in mass.index else 0,
          "W050_status":"NOT_ESTIMABLE_NO_PAIRED_CANDIDATE_NAT_MISSINGNESS_MASK" if g not in paired_prot.index else "REQUIRES_AUTHOR_MASK_VERIFICATION"})
    tsv(pd.DataFrame(deconvolution),"W050_source_qualification.tsv")
    den={}
    for key,mask in (("tumor",pd.Series(True,index=clin.index)),("paired_protein_ids",psel),("joint_rna_and_protein_ids",psel&rsel)):
        den[key]={"structural":int(mask.sum()),"strict":int((mask&clin.strict).sum()),
                  "five_covariates":int((mask&clin.five_complete).sum()),
                  "TBA_exact":int((mask&clin.strict&clin.TBA.notna()).sum()),
                  "TBA_with_bounds_exact_CA19":int((mask&clin.strict&clin.TBA_value_or_bound.notna()).sum()),
                  "TBA_with_bounds_CA19_interval_ok":int((mask&clin.five_complete&clin.CA19_9_qualifies_as_interval&clin.TBA_value_or_bound.notna()).sum()),
                  "anatomy":clin.loc[mask,"Anatomy"].value_counts().to_dict()}
    record({"source_T1":str(path),"source_T1_sha256":digest(path),"T1_provisional":path!=T1,
            "source_T3_sha256":digest(T3),"clinical_headers":columns,"missingness_basis":"author processed matrix, no independently verified paired candidate NA mask",
            "n_rna":len(pairs),"n_T1_6":len(mass.columns),"n_protein_pairs_by_headers":len(pro_pairs),
            "rna_feature_rows":nr,"tumor_protein_feature_rows":nm,"heatmap_feature_rows_excluding_hallmark_labels":nh,
            "author_p_family_n":int(sums.author_p.notna().sum()),
            "author_BH_max_abs_difference":float(sums.BH_absolute_difference.max()),
            "per_layer_candidate_hit":{"RNA":list(rna.index.intersection(CAND)),"T1_6":list(mass.index.intersection(CAND)),
                "T3_2":list(paired_prot.index.intersection(CAND)),"T3_12":cand_sums.gene.tolist()},
            "denominators":den,"C3_control_coverage":measured,
            "C1_pos_controls":positive},"tissue_state.json")
    print("Tissue outputs written",den,"C1 direction",[(p["gene"],p["direction_pass"]) for p in positive],flush=True)

if __name__=="__main__":
    main()
