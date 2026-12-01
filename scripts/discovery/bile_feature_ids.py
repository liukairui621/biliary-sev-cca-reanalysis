"""Restricted reader for the protein identifier column of the two bile deposits."""
import json
from pathlib import Path
import re
from xml.etree.ElementTree import iterparse, fromstring
from zipfile import ZipFile

import pandas as pd
from shared import RAW, ROOT, digest, record, tsv

UNIPROT = re.compile(r"[A-Z0-9]{6,10}")
PSC = RAW/"pxd063290/250424_181126A_200807A_Bilis_Samples_PEAKS_Results.xlsx"
STONE = RAW/"pxd020349/CancervsStone_LFQ.xlsx"

def feature_ids(path, sheet, number, header_i):
    with ZipFile(path) as z:
        w=fromstring(z.read("xl/workbook.xml"))
        rels={r.get("Id"):r.get("Target") for r in fromstring(z.read("xl/_rels/workbook.xml.rels"))}
        s=next(s for s in w.findall(".//{*}sheet") if s.get("name")==sheet)
        rid=next(v for k,v in s.attrib.items() if k.endswith("}id"))
        k=rels[rid]
        member=k.lstrip("/") if k.startswith("/") else "xl/"+k
        collected=[]
        r_index=0
        with z.open(member) as f:
            for _,r in iterparse(f,events=("end",)):
                if r.tag.rsplit("}",1)[-1]!="row":continue
                r_index+=1
                if r_index>=header_i:
                    col="A" if number==0 else "D"
                    cells=list(r)
                    physical=next((c for c in cells if re.fullmatch(col+r"\d+",c.get("r",""))),None)
                    if physical is None and len(cells)>number and cells[number].get("r") is None:
                        physical=cells[number]
                    if physical is not None:
                        t=physical.get("t")
                        v=physical.findtext("{*}v")
                        if t=="inlineStr":
                            v="".join(n.text or "" for n in physical.findall(".//{*}t"))
                        if v:
                            collected.append((r_index,int(v) if t=="s" else v))
                r.clear()
        indices={x for i,x in collected if isinstance(x,int)}
        shared={}
        if indices:
            with z.open("xl/sharedStrings.xml") as f:
                pos=0
                for _,n in iterparse(f,events=("end",)):
                    if n.tag.rsplit("}",1)[-1]=="si":
                        if pos in indices:
                            shared[pos]="".join(t.text or "" for t in n.findall(".//{*}t"))
                        n.clear()
                        pos+=1
        ids={}
        for i,a in collected:
            x=shared[a] if isinstance(a,int) else a
            if i==header_i:
                if x!="Accession":
                    raise ValueError(f"Unexpected feature-only column label in {path.name}")
                continue
            for entry in re.split(r"[|,;\s]+",x):
                if UNIPROT.fullmatch(entry):
                    ids.setdefault(entry,i)
        return ids

def main():
    manifest=json.loads((ROOT/"metadata/stage1_manifest.json").read_text())
    sha=[digest(f) for f in (PSC,STONE)]
    assert sha==[manifest["source_byte_sha256"][x] for x in ("PXD063290_processed","PXD020349_processed")]
    ps=feature_ids(PSC,"PEAKS data",0,7)
    st=feature_ids(STONE,"Proteins",3,1)
    historical=RAW/"fu_icca/S1D_stage1_accessions.tsv"
    fu=set(historical.read_text().splitlines())
    if len(ps)!=2087 or len(st)!=2283:
        raise ValueError("Bile identifier-only counts differ from Scout")
    union=sorted(set(ps)|set(st))
    tsv(pd.DataFrame([{"accession":a,"PEAKS_identifier_row":ps.get(a),"LFQ_identifier_row":st.get(a),
                 "in_both_bile_platforms":a in ps and a in st,"prior_FU_S1D_feature_id":a in fu} for a in union]),
        "bile_feature_identity_only.tsv")
    out={"PXD063290_ID_n":len(ps),"PXD020349_ID_n":len(st),"bile_pair_overlap":len(ps.keys()&st.keys()),
         "prior_FU_driven_1213_definition":len(ps.keys()&st.keys()&fu),
         "bile_sha256":sha,"access":"Only identity columns PEAKS A and LFQ D. Other cells not interpreted.",
         "prior_FU_ID_snapshot":{"path":str(historical.relative_to(ROOT)),"sha256":digest(historical),
             "source_scope":"Historical Stage 1 FU S1D distinct accession list; no current patient-level parsing"}}
    record(out,"bile_feature_identity_state.json")
    print(out,flush=True)
if __name__=="__main__":
    main()
