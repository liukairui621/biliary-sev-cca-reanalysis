"""Bind independent protein topology, EV identity, and normal-tissue annotation."""
from pathlib import Path
import csv
import io
import json
import re
import shutil
from urllib.parse import urlencode
import zipfile

import numpy as np
import pandas as pd
from shared import CAND, CONFIG, RAW, RES, ROOT, digest, record, tsv

TMP=Path("/private/tmp/cca-gate2.7708351")
REF=RAW/"gate2_references"
REF.mkdir(exist_ok=True)
HPA_RNA="https://www.proteinatlas.org/download/tsv/rna_tissue_consensus.tsv.zip"
HPA_IHC="https://www.proteinatlas.org/download/tsv/normal_ihc_data.tsv.zip"
UNIPROT_BASE="https://rest.uniprot.org/uniprotkb/search"
EV_DOWNLOAD="https://www.microvesicles.org/download/Archive/VESICLEPEDIA_PROTEIN_MRNA_DETAILS_5.1.txt"
ALLOWED_ORGANS=CONFIG["W27_reference_tissues"]
STAGE1=json.loads((ROOT/"metadata/stage1_manifest.json").read_text())

def refcopy(temp,name):
    p=REF/name
    if not p.is_file():
        shutil.copyfile(TMP/temp,p)
    return p

def zip_filtered(path, column, found):
    with zipfile.ZipFile(path) as z:
        with z.open(z.namelist()[0]) as fd:
            for row in csv.DictReader(io.TextIOWrapper(fd,encoding="utf-8-sig"),delimiter="\t"):
                if row[column] in found:
                    yield row

def stage1_bile():
    psc=RAW/"pxd063290/250424_181126A_200807A_Bilis_Samples_PEAKS_Results.xlsx"
    stone=RAW/"pxd020349/CancervsStone_LFQ.xlsx"
    b=[]
    for x in (psc,stone):
        loc="PSC bile EV" if x==psc else "Stone-obstruction bile"
        layer=next(r for r in STAGE1["layers"] if r["name"].startswith(loc))
        sha=digest(x)
        if sha!=layer["source_sha256"]:
            raise ValueError("Bile input bytes changed relative to verified feature-only provenance")
        b.append((set(layer["observed_features"]),layer["candidate_source_rows"],sha))
    return b

def ev_compiled_table():
    choices=(REF/"vesiclepedia_5_1.tsv",TMP/"vp_full")
    for p in choices:
        if not p.is_file() or p.stat().st_size<100000:
            continue
        first=p.open("r",encoding="utf-8-sig",errors="replace").readline()
        if "<html" in first.lower() or "\t" not in first:
            continue
        # A validated, independently documented table parser is required before
        # an accession is attributed to a catalog. Bile feature IDs remain a
        # separate direct EV observation.
        return p
    return None

def main():
    u=refcopy("uni","uniprot_candidates.tsv")
    h=refcopy("hpa26_consensus.zip","hpa26_rna_tissue_consensus.zip")
    ihc=refcopy("hpa26_ihc.zip","hpa26_normal_ihc_data.zip")
    topology=pd.read_csv(u,sep="\t",dtype=str).fillna("").rename(columns={"Gene Names (primary)":"gene"})
    if set(topology.gene)!=set(CAND) or topology.gene.duplicated().any():
        raise ValueError("Unexpected UniProt candidate mapping")
    tsv(topology,"candidate_UniProt_topology.tsv")
    rna=pd.DataFrame(zip_filtered(h,"Gene name",set(CAND))).rename(columns={"Gene":"ensembl","Gene name":"gene","Tissue":"tissue"})
    rna["nTPM"]=pd.to_numeric(rna.nTPM,errors="coerce")
    rna["tissue_key"]=rna.tissue.str.casefold()
    named=rna[rna.tissue_key.isin(ALLOWED_ORGANS)].copy()
    named["log2_nTPM_plus1"]=np.log2(1+named.nTPM)
    normal=pd.DataFrame(zip_filtered(ihc,"Gene name",set(CAND)))
    normal=normal.rename(columns={"Gene":"ensembl","Gene name":"gene","Tissue":"tissue","Level":"protein_level"})
    tsv(rna,"candidate_HPA_GTEx_normal_rna.tsv")
    tsv(normal,"candidate_HPA_normal_ihc.tsv")
    tsv(named,"candidate_HPA_GTEx_prespecified_organs.tsv")
    pxd=stage1_bile()
    rows=[]
    for r in topology.to_dict(orient="records"):
        g=r["gene"]
        dom=r["Topological domain"]
        extra=bool(re.search(r'/note="Extracellular',dom,re.IGNORECASE))
        membrane=bool(re.search(r"Cell membrane|Plasma membrane",r["Subcellular location [CC]"]+" "+r["Gene Ontology (cellular component)"],re.IGNORECASE))
        exosome="GO:0070062" in r["Gene Ontology (cellular component)"]
        n=named.loc[named.gene==g]
        tissue_count=n.loc[n.nTPM.notna(),"tissue_key"].nunique()
        max_rna=float(n.log2_nTPM_plus1.max()) if tissue_count else np.nan
        top_labels=n.loc[n.log2_nTPM_plus1==max_rna,"tissue"].unique()
        rows.append({"gene":g,"uniprot":r["Entry"],"validated_extracellular_topology":extra and membrane,
                     "cell_surface_location":membrane,"uniprot_extracellular_exosome_GO":exosome,
                     "PSC_EV_ID_detected":g in pxd[0][0],"stone_EV_ID_detected":g in pxd[1][0],
                     "PSC_EV_source_row":pxd[0][1].get(g),"stone_EV_source_row":pxd[1][1].get(g),
                     "normal_organs_with_quantification":int(tissue_count),"normal_organs_expected":len(ALLOWED_ORGANS),
                     "log2_normal_organ_max":max_rna,"normal_organ_max_tissues":",".join(top_labels),
                     "normal_organ_window":("PASS" if max_rna<=CONFIG["W27_native_thresholds"]["organ_ceiling"] else "ABOVE_NATIVE_LIMIT")
                     if tissue_count==len(ALLOWED_ORGANS) else "NOT_ESTIMABLE_MISSING_TISSUE"})
    out=pd.DataFrame(rows)
    tsv(out,"candidate_topology_ev_normal_membership.tsv")
    vp=ev_compiled_table()
    def uniprot_url():
        q="reviewed:true AND organism_id:9606 AND ("+" OR ".join("gene_exact:"+g for g in CAND)+")"
        fields="accession,gene_primary,xref_ensembl,cc_subcellular_location,ft_topo_dom,ft_transmem,go_c,protein_name"
        return UNIPROT_BASE+"?"+urlencode({"query":q,"format":"tsv","fields":fields})
    sources=[{"source":url,"path":str(f.relative_to(ROOT)),"bytes":f.stat().st_size,"sha256":digest(f)}
             for url,f in ((uniprot_url(),u),(HPA_RNA,h),(HPA_IHC,ihc))]
    record({"normal_reference":"HPA v26.0 integrated HPA/GTEx tissue RNA consensus and normal IHC",
            "sources":sources,"assigned_normal_organs":ALLOWED_ORGANS,
            "bile_ID_access":"Prior feature-ID coordinates from byte-identical validated source, no new workbook value parsing",
            "bile_sha256":[p[2] for p in pxd],
            "Vesiclepedia_public_artifact":{"source":EV_DOWNLOAD,"status":"NEEDS_EXACT_INDEPENDENT_PARSING" if vp else "PUBLIC_ENDPOINT_UNAVAILABLE_NOT_USED"}}, "reference_source_state.json")
    print(out[["gene","validated_extracellular_topology","normal_organs_with_quantification","normal_organ_window"]].to_string(index=False),flush=True)

if __name__=="__main__":
    main()
