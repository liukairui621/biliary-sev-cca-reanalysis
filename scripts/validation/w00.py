"""Reconcile the W00 micro-slice with authenticated registry and protein sequences."""
import re

from Bio.Align import PairwiseAligner
import numpy as np
import pandas as pd

from common import MARKERS, PLOT, RES, digest, table, tsv, write_json

CELLS={'HuCCT1':'CVCL_0324','RBE':'CVCL_4896','TFK-1':'CVCL_2214','SNU-1079':'CVCL_5008','SSP-25':'CVCL_4902'}
PARALOGS=[('GPRC5A','GPRC5B'),('GPRC5A','GPRC5C'),('GPRC5A','GPRC5D'),('PROM1','PROM2'),('TACSTD2','EPCAM')]


def parse_exterior(feature, length):
    b=np.zeros(length,bool)
    pattern=r'TOPO_DOM\s+(\d+)(?:\.\.(\d+))?;\s*/note="Extracellular"'
    for lo,hi in re.findall(pattern,str(feature),re.IGNORECASE):
        start=int(lo)-1; end=int(hi) if hi else start+1
        b[start:end]=True
    return b


def align_rows(left,right,category):
    s,t=left.Sequence,right.Sequence
    pair=PairwiseAligner(mode='global',match_score=2,mismatch_score=-1,open_gap_score=-4,extend_gap_score=-.5)
    pos=next(iter(pair.align(s,t))).indices
    both=(pos>=0).all(axis=0)
    i,j=pos[:,both]
    exact=np.array(list(s))[i]==np.array(list(t))[j]
    out1=parse_exterior(left['Topological domain'],len(s))
    out2=parse_exterior(right['Topological domain'],len(t))
    ext=out1[i]&out2[j]
    p=exact[ext].mean() if ext.any() else np.nan
    return {'record_type':category,'gene':left.name,'other_gene':right.name,'accession':left.Entry,
        'other_accession':right.Entry,'protein_length':len(s),'other_length':len(t),'aligned_residue_pairs':int(both.sum()),
        'global_pair_identity':exact.mean(),'global_identity_including_gaps':exact.sum()/pos.shape[1],
        'overlap_extracellular_residues':int(ext.sum()),'extracellular_pair_identity':p,
        'cross_reactivity_status':'IN_SILICO_PRIORITY_CHECK_ONLY' if category=='human_paralog' else 'ORTHOLOG_ONLY',
        'source':f'https://www.uniprot.org/uniprotkb/{left.Entry}/entry | https://www.uniprot.org/uniprotkb/{right.Entry}/entry'}


def radar():
    r=table('w00_target_radar.tsv',folder=RES)
    assert set(r.gene_symbol)==set(MARKERS) and r.lineage_scope.eq('Biliary').all()
    d=table('w00_depmap_biliary_slice.tsv',folder=RES).set_index('CellLineName')
    c=[]; rows=[]; evidence=[]
    for name,cv in CELLS.items():
        a=d.loc[name]; f=RES/f'w00_cellosaurus_{cv}.txt'; raw=f.read_text()
        assert 'AC   '+cv in raw and (a.ModelID in raw or 'DR   DepMap;' in raw)
        str_ok=bool(re.search(r'(?m)^ST\s+Source\(s\)',raw))
        flags=[line.strip() for line in raw.splitlines() if re.search(r'^CC\s+Problematic cell line:|^DR\s+ICLAC;',line)]
        admissible=str_ok and not flags
        key={'cell_line':name,'cellosaurus_id':cv,'depmap_id':a.ModelID,
             'depmap_lineage':a.OncotreeLineage,'depmap_disease_label':a.OncotreePrimaryDisease,
             'str_reference':str_ok,'source':f'https://www.cellosaurus.org/{cv}',
             'registry_flag':' | '.join(flags),'admissible':admissible}
        evidence.append(key)
        if not admissible:continue
        c.append(key|{f'Chronos_{g}':a[g] for g in (*MARKERS,'GPRC5B','GPRC5C','GPRC5D','PROM2')})
        for gene in (*MARKERS,'GPRC5B','GPRC5C','GPRC5D','PROM2'):
            rows.append(key|{'record_type':'DepMap_Chronos','gene':gene,'Chronos':a[gene]})
    assert {x['cell_line'] for x in c}==set(CELLS)-{'SSP-25'}
    inter=[]
    for k in ('h','m'):
        tab=table(f'w00_uniprot_{k}.tsv',folder=RES).set_index('Gene Names (primary)')
        assert tab.index.is_unique
        inter.append(tab)
    h,m=inter
    sr=[]
    for a,b in PARALOGS:
        sr.append(align_rows(h.loc[a],h.loc[b],'human_paralog'))
    for a,b in zip(MARKERS,['Gprc5a','Prom1','Tacstd2','Epcam']):
        sr.append(align_rows(h.loc[a],m.loc[b],'mouse_ortholog'))
    tsv(pd.DataFrame(c),'w00_clean_cca_cell_lines.tsv')
    tsv(pd.DataFrame(evidence),'w00_cell_line_eligibility.tsv')
    tsv(pd.DataFrame(rows+sr),'w00_cell_line_and_paralog_matrix.tsv',PLOT)
    checks={p.name:digest(p) for p in sorted(RES.glob('w00_*')) if p.is_file() and p.name!='w00_target_radar_summary.json'}
    out={'status':'COMPLETED','remote_W00':'Biliary target-radar and gene-bounded DepMap slice',
         'admissible_cell_lines':[x['cell_line'] for x in c],
         'excluded_registered_contaminants':[x for x in evidence if not x['admissible']],
         'sequence_evidence':sr,'w00_orthology':r[['gene_symbol','mouse_orthologs','ortholog_status']].to_dict('records'),
         'accessions_and_file_sha256':checks,
         'causal_scope':'Public STR/reference records and in-silico similarity; antibody cross-reactivity was not measured.'}
    write_json(RES/'w00_target_radar_summary.json',out)
    return out


if __name__=='__main__':
    print('W00 admissible registry profiles:',radar()['admissible_cell_lines'],flush=True)
