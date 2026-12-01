"""Calculate donor-level pseudobulk from GEO author counts and annotations."""
from collections import Counter
from pathlib import Path
import gzip
import re

import numpy as np
import pandas as pd
from scipy import sparse, stats
from scipy.io import mmread

from shared import RAW, ROOT, RES, PLOT, CAND, NEG, digest, record, tsv

G151=RAW/"gse151530"
G138=RAW/"gse138709"
CACHE=Path("/private/tmp/cca-stage1.gtuXV27r")
POS=("KRT7","KRT19","EPCAM","COL1A1","DCN","LST1","CD68","PTPRC","PTPRB")
TARGETS=set(CAND+tuple(g for a in NEG.values() for g in a)+POS)

def path(name):
    return G151/f"GSE151530_{name}.gz"

def read_source_index():
    # These two SOFT sources were verified in Scout. Cache only study design metadata.
    g151=G151/"GSE151530_sample_metadata.soft"
    g138=G138/"GSE138709_sample_metadata.soft"
    for obj, prior in ((g151,"GSE151530_gsm"),(g138,"geo138_gsm2")):
        if not obj.exists():
            obj.write_bytes((CACHE/prior).read_bytes())
    g151text=g151.read_text()
    sources={}
    for block in re.split(r"(?m)^\^SAMPLE\s*=\s*",g151text)[1:]:
        title=re.search(r"(?m)^!Sample_title = (.+)$",block)
        if title and "Intrahepatic" in block and "cholangiocarcinoma" in block:
            sources[title[1].strip()]=True
    if len(sources)!=14:
        raise ValueError("GEO metadata failed CCA sample identity")
    return set(sources),g151,g138

def contrasts(cpm, keys):
    long=[]
    with_gene=cpm.loc[cpm.index.intersection(TARGETS)]
    for label,col in with_gene.items():
        lab=keys.loc[label]
        for gene,val in col.items():
            long.append({"donor_id":lab.donor_id,"lineage":lab.lineage,
                "gene":gene,"cpm":val,"log2_cpm_plus1":np.log2(1+val),
                "n_cells_in_pseudobulk":lab.cells,"n_specimens_in_pseudobulk":lab.specimens})
    long=pd.DataFrame(long)
    runs=[]
    for label in ("TAMs","CAFs","T cells","B cells","TECs"):
        use=long[long.lineage.isin(["Malignant cells",label])]
        for g in sorted(TARGETS):
            rows=use[use.gene==g]
            if not len(rows):
                continue
            pairs=rows.pivot(index="donor_id",columns="lineage",values="log2_cpm_plus1")
            cols=["Malignant cells",label]
            if not set(cols).issubset(pairs):
                continue
            pairs=pairs.dropna(subset=cols)
            v=(pairs["Malignant cells"]-pairs[label]).to_numpy()
            if len(v)>=3 and np.any(v!=0):
                test=stats.wilcoxon(v,zero_method="wilcox",correction=False,method="auto")
                stat,p=float(test.statistic),float(test.pvalue)
            elif len(v)>=3:
                stat,p=0.,1.
            else:
                stat,p=np.nan,np.nan
            runs.append({"analysis_id":f"GSE151530_Malignant_vs_{label.replace(' ','_')}_{g}",
                         "family":f"GSE151530_Malignant_vs_{label}","gene":g,"contrast":label,
                         "n_paired_donors":len(v),"median_Malignant_log2_CPM":pairs["Malignant cells"].median(),
                         "median_control_log2_CPM":pairs[label].median(),"median_paired_log2_delta":np.median(v) if len(v) else np.nan,
                         "malignant_higher_donors":int((v>0).sum()),"stat":stat,"p":p})
    return long,pd.DataFrame(runs)

def gse151():
    cc,g151,_=read_source_index()
    ann=pd.read_csv(path("Info.txt"),sep="\t",dtype=str)
    bc=pd.read_csv(path("barcodes.tsv"),sep="\t",header=None,dtype=str)[0]
    gene=pd.read_csv(path("genes.tsv"),sep="\t",header=None,dtype=str,names=["ensembl","symbol"])
    if len(ann)!=len(bc) or not ann.Cell.reset_index(drop=True).equals(bc):
        raise ValueError("Full author barcode order and per-cell annotation are not identical")
    if ann.duplicated(["S_ID","Cell"]).any():
        raise ValueError("Ambiguous author cell identity within sample")
    donor_aware=ann.loc[ann.S_ID.isin(cc)].copy()
    donor_aware["donor"]=donor_aware.Sample.str.replace(r"[a-z]+$","",regex=True)
    if donor_aware.donor.nunique()!=12 or donor_aware.S_ID.nunique()!=14:
        raise ValueError("iCCA biopsy-to-donor denominator mismatch")
    donor_aware["group"]=donor_aware.donor+"__"+donor_aware.Type
    agg=donor_aware.groupby("group",sort=True).agg(
        donor_id=("donor","first"),lineage=("Type","first"),
        cells=("Cell","size"),specimens=("S_ID","nunique"))
    ids=pd.Series(np.arange(len(agg)),index=agg.index)
    bins=donor_aware.group.map(ids).to_numpy()
    mapper=sparse.coo_matrix((np.ones(len(bins),dtype=np.int64),(donor_aware.index.to_numpy(),bins)),
                             shape=(len(ann),len(agg))).tocsr()
    with gzip.open(path("matrix.mtx"),"rb") as f:
        matrix=mmread(f).tocsr()
    if matrix.shape!=(len(gene),len(ann)):
        raise ValueError(f"Matrix dimension does not match author annotation: {matrix.shape}")
    if len(matrix.data) and matrix.data.min()<0:
        raise ValueError("Unexpected negative raw counts")
    counts=(matrix @ mapper).toarray()
    agg["library_UMI"]=counts.sum(axis=0)
    keys=agg.reset_index().rename(columns={"group":"pseudobulk_id"})
    sym=pd.DataFrame(counts,index=gene.symbol.astype(str),columns=agg.index)
    # Multiple Ensembl rows bearing one HGNC label are summed before count normalization.
    sym=sym.groupby(level=0,sort=True).sum()
    cpm=sym.divide(agg.library_UMI.replace(0,np.nan),axis=1)*1e6
    cpm.index.name="gene"
    sym.index.name="gene"
    tsv(sym,"GSE151530_donor_lineage_pseudobulk_counts.tsv",PLOT,index=True)
    tsv(cpm,"GSE151530_donor_lineage_pseudobulk_cpm.tsv",PLOT,index=True)
    tsv(keys,"GSE151530_pseudobulk_sample_units.tsv")
    long,contr=contrasts(cpm,agg)
    tsv(long,"GSE151530_donor_lineage_candidate_long.tsv",PLOT)
    tsv(contr,"GSE151530_donor_lineage_contrasts.tsv")
    testable=cpm.loc[cpm.index.intersection(TARGETS)].dropna(how="all")
    tsv(testable,"GSE151530_pseudobulk_features.tsv",index=True)
    counts=keys.groupby("lineage").donor_id.nunique().to_dict()
    positive=contr[(contr.gene.isin(["KRT7","KRT19"]))&(contr.contrast.isin(["TAMs","CAFs"]))]
    controls=positive[["gene","contrast","n_paired_donors","median_paired_log2_delta"]].to_dict(orient="records")
    summary={"matrix_shape":list(matrix.shape),"matrix_nnz":int(matrix.nnz),"author_barcode_rows":len(bc),
        "iCCA_biopsies":len(cc),"iCCA_donors":12,"iCCA_cells":len(donor_aware),
        "n_donor_lineage_units":len(agg),"n_donors_per_lineage":counts,"specific_neutrophil_mycaf_labels_available":False,
        "c1_epithelial_controls":controls,"metadata_sha256":digest(g151)}
    record(summary,"GSE151530_unit_state.json")
    print("GSE151530 donor and lineage outputs",counts,flush=True)

def gse138():
    _,_,meta=read_source_index()
    m={}
    for block in re.split(r"(?m)^\^SAMPLE\s*=\s*",meta.read_text())[1:]:
        gsm=block.splitlines()[0].strip()
        obj=re.search(r"!Sample_title = ICC_(\d+)_(Adjacent|Tumor\d*)",block)
        if obj:m[gsm]=(obj[1],"NAT" if obj[2]=="Adjacent" else "Tumor")
    if len(m)!=8:
        raise ValueError("GSE138709 author sample mapping count changed")
    med={}
    libs=[]
    for f in sorted(G138.glob("GSM*_UMI.csv.gz")):
        gsm=f.name.split("_",1)[0]
        if gsm not in m:
            continue
        d,t=m[gsm]
        counts={}
        total=0
        n_cells=0
        for part in pd.read_csv(f,index_col=0,chunksize=384):
            v=part.to_numpy()
            if not n_cells:n_cells=len(part.columns)
            total+=int(v.sum())
            subset=part.loc[part.index.isin(TARGETS)].sum(axis=1)
            for g,n in subset.items():
                counts[g]=counts.get(g,0)+int(n)
        if total<=0:
            raise ValueError(f"Zero reference library {gsm}")
        access=med.setdefault((d,t),{"n_cells":0,"umi":0,"symbols":{},"libraries":[]})
        access["n_cells"]+=n_cells
        access["umi"]+=total
        access["libraries"].append(gsm)
        for g,y in counts.items():access["symbols"][g]=access["symbols"].get(g,0)+y
        libs.append({"GSM":gsm,"donor":d,"tissue":t,"n_cells":n_cells,"n_umi":total,
                     "feature_hits":",".join(sorted(counts)),"source_sha256":digest(f)})
    long=[]
    for (d,t),v in med.items():
        for g in sorted(TARGETS):
            val=v["symbols"].get(g)
            long.append({"donor_id":d,"tissue":t,"gene":g,"raw_umi":val,
                         "cpm":1e6*val/v["umi"] if val is not None else np.nan,
                         "n_cells":v["n_cells"],"n_libraries":len(v["libraries"]),
                         "source_libraries":";".join(v["libraries"])})
    tsv(pd.DataFrame(libs),"GSE138709_sample_units.tsv")
    tsv(pd.DataFrame(long),"GSE138709_donor_tissue_reference_long.tsv",PLOT)
    pairs=set(d for d,t in med if t=="Tumor")&set(d for d,t in med if t=="NAT")
    record({"libraries_found":len(libs),"independent_donors":len(set(k[0] for k in med)),
            "paired_donors":len(pairs),"lineage_source":"NAT versus tumor donor-level reference. A validated per-cell lineage annotation is not supplied in the author count files.",
            "per_gene_lineage_effect_status":"NOT_ESTIMABLE_NO_AUTHOR_LINEAGE_MAP",
            "count_missing_definition":"No gene row in that GEO sample file is represented as unavailable; numeric zero retains count meaning.",
            "metadata_sha256":digest(meta)},"GSE138709_unit_state.json")
    print("GSE138709 donor reference",len(libs),len(med),len(pairs),flush=True)

if __name__=="__main__":
    import sys
    {"g151":gse151,"g138":gse138}[sys.argv[1]]()
