"""Patient-level coverage, multiplicity accounting, and orthogonal discovery diagnostics."""
from itertools import combinations
import json
import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

from shared import CAND, CONFIG, NEG, PROTEINS, RES, PLOT, bh, record, tsv
from tissue import ANCHORS, corr, regress, residual, z

N_BOOT=CONFIG["bootstrap_n"]
SEED=CONFIG["bootstrap_seed"]

def read(name, **kwargs):
    return pd.read_csv(RES/name,sep="\t",**kwargs)

def fold_ci(k, n):
    lo,hi=stats.binomtest(k,n).proportion_ci(confidence_level=.95,method="wilson")
    return float(lo),float(hi)

def multiple_testing():
    names=("zenodo_paired_rna.tsv","zenodo_clinical_adjustment.tsv","zenodo_c3_specificity.tsv","GSE151530_donor_lineage_contrasts.tsv")
    values=[]
    for source in names:
        f=read(source)
        f["q_family"]=f.groupby("family",sort=False).p.transform(bh)
        values.append(f[["analysis_id","family","p","q_family"]].assign(source_table=source))
    out=pd.concat(values,ignore_index=True)
    if out.analysis_id.duplicated().any():
        raise ValueError("Repeated test identity")
    out["q_gate"]=bh(out.p)
    tsv(out,"multiplicity_index.tsv")
    lookup=out.set_index("analysis_id")
    for nm in names:
        f=read(nm)
        for q in ("q_family","q_gate"):f[q]=f.analysis_id.map(lookup[q])
        tsv(f,nm)
    return out

def optimize(boolean,names):
    positive=boolean.loc[:,names].astype(bool)
    ap=np.asarray(positive).T
    idxs={g:i for i,g in enumerate(names)}
    # Use all same-size combinations for the maximal empirical coverage reference;
    # tie-breaking is reproducible and gives no weight to external evidence.
    ans=[]
    for k in range(1,min(4,len(names))+1):
        pools=list(combinations(sorted(names),k))
        group=max(pools,key=lambda s:(ap[[idxs[j] for j in s]].any(axis=0).sum(),tuple(sorted(s,reverse=True))))
        c=ap[[idxs[j] for j in group]].any(axis=0)
        ans.append((group,c))
    return ans

def greedy(boolean,names):
    selected=[]
    covered=np.zeros(len(boolean),dtype=bool)
    for k in range(min(4,len(names))):
        remaining=sorted(set(names)-set(selected))
        g=max(remaining,key=lambda g:((boolean[g].to_numpy(dtype=bool)&~covered).sum(),g))
        selected.append(g)
        covered|=boolean[g].to_numpy(dtype=bool)
        yield tuple(selected),covered.copy()

def export_boot(assignments):
    dist=[]
    sums=[]
    fixed=[]
    for scope,m,alg,genes in assignments:
        n=len(m)
        if not n or not genes:continue
        draw=np.random.default_rng(SEED).integers(0,n,size=(N_BOOT,n))
        for members,covered in alg(m,genes):
            boot=covered[draw].mean(axis=1)
            design={"assay_scope":scope,"k":len(members),"members":"+".join(members),"n_patients":n}
            for i,b in enumerate(boot,1):dist.append(dict(design,bootstrap_id=i,covered_fraction=float(b)))
            for patient,cover in zip(m.index,covered):fixed.append(dict(design,patient_id=patient,covered=int(cover)))
            l,u=np.quantile(boot,[.025,.975])
            sums.append(dict(design,observed_covered=int(covered.sum()),observed_coverage=float(covered.mean()),
                bootstrap_ci_low=float(l),bootstrap_ci_high=float(u),B=N_BOOT))
    tsv(pd.DataFrame(dist),"W27_patient_coverage_bootstrap_long.tsv",PLOT)
    tsv(pd.DataFrame(fixed),"W27_patient_coverage_indicator_long.tsv",PLOT)
    tsv(pd.DataFrame(sums),"W27_patient_coverage_combinations.tsv")
    return sums

def paired_compartment_pass(sc,g):
    f=sc[(sc.gene==g)&sc.contrast.isin(["TAMs","CAFs"])]
    return len(f)==2 and bool((f.n_paired_donors>=3).all() and (f.median_paired_log2_delta>0).all())

def estimate_residual(matches,mass,rna):
    rna_idx=matches.RNA_T.astype(str)
    midx=matches.Protein_T.astype(str)
    x=pd.DataFrame({"const":1.0,"log1p_TBIL":np.log1p(matches.TBIL),"log1p_GGT":np.log1p(matches.GGT),
             "jaundice":matches.Jaundice.eq("Yes").astype(float),"stone":matches.Cholelithiasis.eq("Yes").astype(float),
             "site":matches.Anatomy.eq("eCCA").astype(float),"histology_cellularity":matches.Histology_cellularity},
             index=matches.index)
    tv=np.log2(mass.loc[:,midx].T.set_axis(matches.index).where(lambda df:df>0))
    ref=tv[list(ANCHORS)].apply(z).mean(axis=1,skipna=False)
    rows=[]
    for g in PROTEINS:
        rn=np.log2(rna.loc[g,rna_idx].set_axis(matches.index)+1)
        eligible=x.notna().all(axis=1)&rn.notna()&tv[g].notna()&ref.notna()
        if eligible.sum()<20:continue
        design=x.loc[eligible].assign(own_gene_RNA=rn.loc[eligible],epithelial_reference=ref.loc[eligible])
        fit=regress(tv.loc[eligible,g],design)
        if fit is None:continue
        rows.append({"gene":g,"n_patient":int(eligible.sum()),"own_RNA_beta":fit.params["own_gene_RNA"],
          "p_RNA":fit.pvalues["own_gene_RNA"],"epithelial_beta_after_own_RNA":fit.params["epithelial_reference"],
          "p_epithelial_after_own_RNA":fit.pvalues["epithelial_reference"]})
    df=pd.DataFrame(rows)
    if len(df):
        df["q_RNA"]=bh(df.p_RNA)
        df["q_epithelial_after_own_RNA"]=bh(df.p_epithelial_after_own_RNA)
    return df

def main():
    corrected=multiple_testing()
    native=read("W27_paired_native_screen.tsv")
    tissue=read("zenodo_c3_specificity.tsv")
    fit=read("zenodo_clinical_adjustment.tsv")
    sc=read("GSE151530_donor_lineage_contrasts.tsv")
    link=read("zenodo_patient_linkage.tsv",dtype={"patient_id":str,"Protein_T":str,"RNA_T":str})
    rna=read("zenodo_rna_features.tsv",index_col="gene")
    mass=read("zenodo_tumor_protein_features.tsv",index_col="gene")
    ur=link[link.RNA_T.isin(rna.columns)].set_index("patient_id")
    up=link.set_index("patient_id")
    rna_t=np.log2(rna.loc[list(CAND),ur.RNA_T].T.set_axis(ur.index)+1)
    rna_cut=native.set_index("gene").RNA_NAT_ref_threshold
    rna_flag=rna_t.gt(rna_cut.loc[list(CAND)],axis=1)
    pt=np.log2(mass.loc[list(PROTEINS),up.Protein_T].T.set_axis(up.index).where(lambda x:x>0))
    med=pt.median()
    mad=(pt-med).abs().median()*1.4826
    threshold=med+2*mad
    protein_flag=pt.gt(threshold,axis=1)
    record({"paired_RNA_thresholds_log2FPKM":rna_cut.to_dict(),"tumor_only_FOT_proxy_thresholds_log2":threshold.to_dict(),
        "rule_protein_proxy":"Median + 2 normalized MAD within 217 independent tumor specimens. Diagnostic upper-tail complement only; candidate paired NAT protein percentile unavailable.",
        "coverage_spec":"Donor/patient resampling conditional on each fixed combination. Family-wide top-coverage reference is exploratory."},"W27_coverage_rules.json")
    c3p=tissue[tissue.scope=="clinical_plus_histology_purity"]
    scorecard=json.loads((RES/"scorecard_exemption_C3.json").read_text())["per_entity"]
    all_eligible=[]
    gate=[]
    native_genes=native.loc[native.passes_quad_safety_window,"gene"].tolist()
    for g in CAND:
        co=c3p[c3p.gene==g]
        n=int(co.strict_C3.sum())
        n_official=int(co.strict_C3_official_formula.sum())
        exemption=scorecard.get(g,{}).get("verdict",{}).get("exemption_tags",[])
        exception="EXEMPT_C3_PLEIOTROPIC_CONTROL_PASS" in exemption
        passed_c3=n==2 or exception
        passed_w27=g in native_genes
        lineage=paired_compartment_pass(sc,g)
        selected=bool(g in PROTEINS and passed_w27 and lineage and passed_c3)
        if selected:all_eligible.append(g)
        gate.append({"gene":g,"T1_6_candidate_role":g in PROTEINS,
                     "native_paired_W27":passed_w27,"malignant_over_TAM_and_CAF_median_pair_shift":lineage,
                     "strict_C3_axis_n":n,"official_formula_axis_n":n_official,
                     "C3_single_control_exception_criteria":exception,"eligible_for_multitarget":selected})
    tsv(pd.DataFrame(gate),"candidate_gate_matrix.tsv")
    sums=export_boot([
         ("RNA_native_W27_protein_eligible_seed",rna_flag,greedy,[g for g in native_genes if g in PROTEINS]),
         ("RNA_strict_multigate",rna_flag,greedy,all_eligible),
         ("RNA_discovery_reference_all_six",rna_flag,optimize,list(PROTEINS)),
         ("FOT_tumor_only_high_expression_reference",protein_flag,optimize,list(PROTEINS))
    ])
    # Diagnostic 1: identifiable protein component beyond its own RNA in same-patient tumors.
    rs=estimate_residual(ur.loc[ur.strict],mass,rna)
    tsv(rs,"probe_protein_given_paired_RNA.tsv")
    # Diagnostic 3: no expansion of primary groups or external decisions.
    up["ca19_below37"]=(up.CA19_9.lt(37)|up.CA19_9_raw.eq("<0.6"))
    scope={"all":up.index,"ca19_below37":up.index[up.ca19_below37],
           "early_ca19_below37":up.index[up.ca19_below37 & up.early],
           "iCCA":up.index[up.Anatomy=="iCCA"],"eCCA":up.index[up.Anatomy=="eCCA"]}
    groups=[]
    for name,w in scope.items():
        for g in PROTEINS:
            z=protein_flag.loc[w,g]
            groups.append({"scope":name,"gene":g,"n_patient":len(z),"count_high_expression_proxy":int(z.sum()),
                           "fraction_high_expression_proxy":float(z.mean()),
                           "median_log2_FOT":float(pt.loc[w,g].median())})
    tsv(pd.DataFrame(groups),"probe_clinical_boundary.tsv")
    a=RES/"reference_funnel_state.json"
    ref=json.loads(a.read_text()) if a.exists() else {}
    trace=[
        {"rung":1,"unit":"patient","scope":"Same-patient tumor FOT with own RNA, clinical and histology covariates",
          "n":int(rs.n_patient.max()) if len(rs) else 0,"status":"RUN_DISCOVERY_DIAGNOSTIC",
          "evidence":"probe_protein_given_paired_RNA.tsv","not_resolved":"paired candidate NAT protein missingness remains unavailable"},
        {"rung":2,"unit":"donor","scope":"Pseudobulk malignant vs TAM and CAF, native safety window and finite pre-registered comparison universe",
          "n":12,"status":"RUN_DISCOVERY_DIAGNOSTIC","evidence":"GSE151530_donor_lineage_contrasts.tsv; W27_paired_native_screen.tsv; shared_1213_reference_funnel.tsv",
          "not_resolved":f"{len(all_eligible)} locked candidates meet joint gates. Strict comparison universe survivors: {len(ref['passing_all_comparison_rules']) if ref else 'not yet evaluated'}."},
        {"rung":3,"unit":"patient","scope":"Site interaction, clinically normal CA19-9 and early subgroup descriptive diagnostics",
          "n":len(scope["ca19_below37"]),"status":"RUN_DISCOVERY_DIAGNOSTIC","evidence":"zenodo_clinical_adjustment.tsv; probe_clinical_boundary.tsv",
          "not_resolved":"Selection eligibility and original safety thresholds stay fixed"},
        {"rung":4,"unit":"gate","scope":"Keep clinical endpoints and prior evidence with frozen population and control definitions",
          "n":None,"status":"NOT_APPLICABLE_NO_LATER_GATE_ENDPOINT_TESTED","evidence":"LOCKED_MASTER_PLAN_v1.md","not_resolved":"Downstream scope_salvage requires separately authorized results"}
    ]
    tsv(pd.DataFrame(trace),"paradox_probe_diagnostic.tsv")
    eligible=[s for s in sums if s["assay_scope"]=="RNA_strict_multigate" and s["k"]>=2]
    selected=min(eligible,key=lambda s:(-s["observed_coverage"],s["k"],s["members"])) if eligible else None
    spec={"schema_version":"1.0","phase":"Gate2 pre-reveal draft","holdout_contact":"metadata_only",
          "status":"FROZEN_DRAFT_PENDING_REVEAL" if selected else "NO_ELIGIBLE_2_TO_4_TARGET_PANEL",
          "eligible_targets":all_eligible,"targets":selected["members"].split("+") if selected else [],
          "EPCAM_benchmark":{"gene":"EPCAM","direction":1,"role":"Frozen single-indicator comparator from locked plan"},
          "score_rule_if_eligible":{"normalization":"Within assay per-feature median and 1.4826*MAD from finite unlabeled values. IQR/1.349 fallback if MAD=0. Feature unavailable if both scales = 0.",
               "missingness":"Require all selected targets and EPCAM for primary paired Delta AUC. Explicit NA is preserved; numerical zeros keep numeric meaning.",
               "panel":"Arithmetic mean of direction +1 normalized values with equal per-target weights. No outcome-tuned cutpoint or risk mapping."},
          "decision_context":{"n_native_paired_window":len(native_genes),"n_jointly_eligible":len(all_eligible),
            "comparators_have_no_automatic_panel_membership":True,"planned_external_scoring_ready":bool(selected)}}
    record(spec,"frozen_biliary_sev_panel_spec.json")
    head={"status":spec["status"],"gene":"EPCAM","role":"benchmark","direction":1,"weight":1.}
    entries=[head]+[{"status":spec["status"],"gene":g,"role":"candidate_member","direction":1,"weight":1./len(spec["targets"])} for g in spec["targets"]]
    tsv(pd.DataFrame(entries),"frozen_biliary_sev_panel_spec.tsv")
    record({"n_primary_multiplicity_tests":int(corrected.p.notna().sum()),"families":sorted(corrected.family.unique().tolist()),
            "n_native":len(native_genes),"n_joint":len(all_eligible),"ref_complete":bool(ref),
            "positive_C3_under_purity":[g for g in PROTEINS if c3p[c3p.gene==g].strict_C3.any()],
            "boot_replicates":N_BOOT,"boot_distribution_scopes":sorted({s["assay_scope"] for s in sums})},
           "gate2_quantitative_checkpoint.json")
    print("Patient coverage and rescue outputs completed:",len(native_genes),len(all_eligible),flush=True)

if __name__=="__main__":
    main()
