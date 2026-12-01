"""Prespecified rescue comparator scan within the historical 1,213 ID intersection."""
from pathlib import Path
import re
import shutil

import numpy as np
import pandas as pd
from scipy import stats

from shared import CAND, CONFIG, NEG, RAW, RES, ROOT, bh, digest, record, tsv
from sheetdata import Workbook
import tissue

def main():
    refs=RAW/"gate2_references"
    u=refs/"uniprot_human_curated.tsv.gz"
    if not u.exists():
        shutil.copyfile("/private/tmp/cca-gate2.7708351/human_reviewed_uniprot.gz",u)
    up=pd.read_csv(u,sep="\t",dtype=str).fillna("")
    features=pd.read_csv(RES/"bile_feature_identity_only.tsv",sep="\t")
    d=features[features.in_both_bile_platforms & features.prior_FU_S1D_feature_id]
    if len(d)!=1213:
        raise ValueError("Historical intersection size not matched")
    mapped=up.loc[up.Entry.isin(d.accession)].copy()
    mapped["gene"]=mapped["Gene Names (primary)"]
    mapped=mapped.loc[mapped.gene.ne("")]
    mapped["surface"]=(mapped["Topological domain"].str.contains('/note="Extracellular',case=False,regex=False)
        & (mapped["Subcellular location [CC]"]+" "+mapped["Gene Ontology (cellular component)"]).str.contains("Cell membrane|Plasma membrane",case=False,regex=True))
    comparison=mapped.loc[mapped.surface & ~mapped.gene.isin(CAND)].drop_duplicates("gene").set_index("gene")
    t1=Workbook(tissue.T1); cl,_=tissue.read_clin(t1)
    rna_duplicates=set()
    protein_duplicates=set()
    rna,rr,_=tissue.get_table(t1,tissue.RNA,genes=set(comparison.index),excluded_ambiguous=rna_duplicates)
    w,mr,_=tissue.get_table(t1,tissue.MASS,genes=set(comparison.index)|set(CAND)|set(tissue.ANCHORS)|set(tissue.CONTROLS),excluded_ambiguous=protein_duplicates)
    if protein_duplicates & (set(CAND)|set(tissue.ANCHORS)|set(tissue.CONTROLS)):
        raise ValueError("Locked candidate/control identifier ambiguous")
    author_summary=pd.read_csv(RES/"zenodo_author_protein_bh.tsv",sep="\t")
    author_duplicates=set(author_summary.loc[author_summary.gene.duplicated(keep=False),"gene"])
    s=author_summary.drop_duplicates("gene",keep=False).set_index("gene")
    genes=sorted(set(rna.index)&set(w.index)&set(s.index)&set(comparison.index))
    for k in ("RNA_T","RNA_NAT"):cl[k]=cl[k].str.replace("_","-",regex=False)
    j=cl.RNA_T.isin(rna.columns)&cl.RNA_NAT.isin(rna.columns)
    if int(j.sum())!=126:
        raise ValueError("Rescue pair linkage changed")
    hpa=refs/"hpa26_rna_tissue_consensus.zip"
    h=pd.read_csv(hpa,sep="\t",usecols=["Gene name","Tissue","nTPM"])
    h=h[h["Gene name"].isin(genes)&h.Tissue.str.casefold().isin(CONFIG["W27_reference_tissues"])]
    aa=h.groupby("Gene name").agg(organ_n=("Tissue","nunique"),organ_max_ntpm=("nTPM","max"))
    bp=pd.read_csv(ROOT/"plot_data/gate2/GSE151530_donor_lineage_pseudobulk_cpm.tsv",sep="\t",index_col="gene")
    units=pd.read_csv(RES/"GSE151530_pseudobulk_sample_units.tsv",sep="\t")
    clstrict=cl[cl.strict]
    cx=pd.DataFrame({"constant":1., "TBIL":np.log1p(clstrict.TBIL), "GGT":np.log1p(clstrict.GGT),
        "stone":clstrict.Cholelithiasis.eq("Yes").astype(float),"jaundice":clstrict.Jaundice.eq("Yes").astype(float),
        "site":clstrict.Anatomy.eq("eCCA").astype(float)},index=clstrict.index)
    bulk=w.T.reindex(clstrict.Protein_T).set_axis(clstrict.index)
    expr=np.log2(bulk.where(bulk>0))
    scaled=expr.apply(tissue.z)
    anchor=scaled[list(tissue.ANCHORS)].mean(axis=1,skipna=False)
    controls={axis:scaled[[g for g in ids if g in scaled]].mean(axis=1,skipna=False) for axis,ids in NEG.items()}
    out=[]
    for g in genes:
        tv=np.log2(1+rna.loc[g,cl.loc[j,"RNA_T"]].to_numpy())
        nv=np.log2(1+rna.loc[g,cl.loc[j,"RNA_NAT"]].to_numpy())
        diff=tv-nv
        finite=np.isfinite(diff)
        dif=diff[finite]
        p=float(stats.wilcoxon(dif,method="approx").pvalue) if np.any(dif!=0) else 1.
        hv=aa.loc[g] if g in aa.index else None
        r={"gene":g,"uniprot":comparison.loc[g,"Entry"],"source_T1_5_row":rr[g],"source_T1_6_row":mr[g],
           "source_T3_12_row":int(s.loc[g,"source_row"]),"n_rna_pairs":int(finite.sum()),"log2_RNA_mean_difference":np.mean(dif),
           "RNA_p":p,"RNA_NAT_q95_log2":np.quantile(nv[finite],.95) if finite.any() else np.nan,
           "HPA_organs_n":int(hv.organ_n) if hv is not None else 0,
           "HPA_organs_max_log2":float(np.log2(1+hv.organ_max_ntpm)) if hv is not None else np.nan,
           "protein_author_FDR":s.loc[g,"author_BH"],"protein_NAT_author_mean":s.loc[g,"NAT_author_mean"],
           "protein_T_over_NAT":s.loc[g,"fold_T_over_NAT"]}
        if g in bp.index:
            a=units.assign(v=np.log2(1+bp.loc[g,units.pseudobulk_id].to_numpy()))
            a=a[a.lineage.isin(["Malignant cells","TAMs","CAFs"])]
            pairs=a.pivot(index="donor_id",columns="lineage",values="v")
            for k in ("TAMs","CAFs"):
                z=(pairs["Malignant cells"]-pairs[k]).dropna()
                r[k+"_n"]=len(z)
                r[k+"_median_delta"]=float(z.median())
        for k,negative in controls.items():
            ix=anchor.notna()&negative.notna()&expr[g].notna()
            n=int(ix.sum())
            x=cx.loc[ix].to_numpy()
            y=tissue.residual(anchor.loc[ix].to_numpy(),x)
            a=tissue.residual(expr.loc[ix,g].to_numpy(),x)
            b=tissue.residual(negative.loc[ix].to_numpy(),x)
            ra,rb,rc=tissue.corr(a,y),tissue.corr(b,y),tissue.corr(a,b)
            r[k+"_n"]=n
            r[k+"_delta"]=abs(ra)-abs(rb)
            r[k+"_p_diff"]=tissue.dependent_p(ra,rb,rc,n-np.linalg.matrix_rank(x)+1)
            r[k+"_strict"]=bool(ra>0 and r[k+"_delta"]>=.05 and r[k+"_p_diff"]<.05)
        out.append(r)
    f=pd.DataFrame(out)
    f["RNA_BH_reference_family"]=bh(f.RNA_p)
    # Unchanged shared W27 native tissue thresholds plus two lineage and two control checks.
    f["window_RNA_topology_EV_normal"]=((f.log2_RNA_mean_difference>=1)&(f.RNA_BH_reference_family<.05)&(f.RNA_NAT_q95_log2<=4)&
            f.HPA_organs_n.eq(len(CONFIG["W27_reference_tissues"]))&(f.HPA_organs_max_log2<=5)&
            (f.protein_author_FDR<.05)&(f.protein_T_over_NAT>=2))
    f["source_pass"]=(f.TAMs_n.ge(3)&f.CAFs_n.ge(3)&f.TAMs_median_delta.gt(0)&f.CAFs_median_delta.gt(0))
    f["strict_C3_both"]=f[[k+"_strict" for k in NEG]].all(axis=1)
    f["comparison_reference_all_gates"]=f.window_RNA_topology_EV_normal & f.source_pass & f.strict_C3_both
    tsv(f,"shared_1213_reference_funnel.tsv")
    record({"historical_ID_universe":len(d),"reviewed_human_IDs":int(mapped.Entry.nunique()),
       "extracellular_topology_distinct_nonregistered_genes":len(comparison),"four_matching_discovery_sheets":len(f),
       "exact_symbol_ambiguities_excluded":{"T1.5":sorted(rna_duplicates),"T1.6":sorted(protein_duplicates),
           "T3.12":sorted(author_duplicates & set(comparison.index))},
       "passing_native_like_window":int(f.window_RNA_topology_EV_normal.sum()),
       "passing_all_comparison_rules":f.loc[f.comparison_reference_all_gates,"gene"].tolist(),
       "uniprot_source_file":str(u.relative_to(ROOT)),"source_reviewed_uniprot_sha256":digest(u),
       "scope":"Additional comparators only. No ENTITY_PANEL_LOCK modification and no outcome use."},"reference_funnel_state.json")
    print("Reference funnel",len(f),int(f.window_RNA_topology_EV_normal.sum()),int(f.comparison_reference_all_gates.sum()),flush=True)
if __name__=="__main__":
    main()
