"""Frozen contract, workbook support, and shared unlabelled scoring."""
from pathlib import Path
import hashlib
import json
import re
import sys

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

ROOT = Path(__file__).resolve().parents[2]
RES = ROOT / 'results/gate3_5'
PLOT = ROOT / 'plot_data/gate3_5'
META = ROOT / 'metadata/gate3_5_express'
RAW = ROOT / 'data/raw'
V2 = ROOT / 'results/gate2'
RULE = ROOT / 'metadata/gate2/LOCKED_GATE2_PANEL_RULING.json'
LOCK = ROOT / 'ENTITY_PANEL_LOCK.json'
OFFICIAL = Path('./local_env')
sys.path.insert(0, str(ROOT / 'scripts/gate2'))
from sheetdata import Workbook

PANEL = ('GPRC5A', 'PROM1', 'TACSTD2')
MARKERS = (*PANEL, 'EPCAM')
MYELOID = ('C1QB','CD163','CRP','MPO','S100A8','S100A9')
CAF = ('ACTA2','COL1A1','FAP','POSTN')
CONTROLS = {'Myeloid': MYELOID, 'CAF': CAF}
POS = ('KRT19','ALB','ANXA2')
ID = dict(zip((*MARKERS, *MYELOID, *CAF, *POS), (
    'Q8NFJ5','O43490','P09758','P16422','P02746','Q86VB7','P02741','P05164','P05109','P06702',
    'P62736','P02452','Q12884','Q15063','P08727','P02768','P07355')))
FILES = {
    'PSC': RAW/'pxd063290/250424_181126A_200807A_Bilis_Samples_PEAKS_Results.xlsx',
    'Stone': RAW/'pxd020349/CancervsStone_LFQ.xlsx',
    'FU': RAW/'fu_icca/mmc2.xlsx',
}
SEED = 20261130


def digest(path):
    with path.open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding='utf8'))


def jsonable(value):
    if isinstance(value, dict):
        return {str(k): jsonable(v) for k,v in value.items()}
    if isinstance(value, (tuple,list,np.ndarray)):
        return [jsonable(v) for v in value]
    if isinstance(value, np.generic):
        return jsonable(value.item())
    if isinstance(value,float) and not np.isfinite(value):
        return None
    return value


def write_json(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    stage = path.with_suffix(path.suffix + '.part')
    stage.write_text(json.dumps(jsonable(value), ensure_ascii=False, indent=2, allow_nan=False)+'\n', encoding='utf8')
    stage.replace(path)


def tsv(frame, name, folder=RES, index=False):
    path = folder / name
    folder.mkdir(parents=True, exist_ok=True)
    stage = path.with_suffix(path.suffix + '.part')
    frame.to_csv(stage, sep='\t', na_rep='NA', index=index, lineterminator='\n')
    stage.replace(path)
    return path


def table(name, folder=V2, **kwargs):
    return pd.read_csv(folder/name, sep='\t', **kwargs)


def verify_freeze():
    rule,lock=read_json(RULE),read_json(LOCK)
    axes=lock['axes']
    assert tuple(rule['frozen_panel']['genes'])==tuple(axes['Frozen_Biliary_sEV_3Target_Panel'])==PANEL
    assert rule['frozen_panel']['uniprot_accessions']=={g: ID[g] for g in PANEL}
    assert all(rule['frozen_panel']['directions'][g]==1 and
               np.isclose(rule['frozen_panel']['weights'][g],1/3) for g in PANEL)
    assert rule['frozen_comparator']['gene']=='EPCAM' and axes['Frozen_Single_Marker_Comparator']==['EPCAM']
    assert rule['frozen_comparator']['direction']==1
    assert len(rule['prespecified_type_b_sensitivities_cap_3'])==3
    assert all(v.startswith('metadata_only') and 'protein_value_group_join = 0' in v
               for v in rule['external_cohorts_contact_at_freeze'].values())
    vault=RULE.parent/'blind_vault'
    proof=read_json(vault/'dual_blind_execution_proof.json')
    assert proof['gate']=='Gate2' and proof['dot_sealed_sha256_match'] and proof['dot_receipt_sha256_match']
    assert digest(vault/'AGY_BLIND_ANALYSIS_Gate2.md')==proof['agy_plaintext_sha256']
    assert digest(vault/'DOT_BLIND_ANALYSIS_Gate2.sealed.gz')==proof['dot_sealed_sha256']
    expected={r['path']:r['sha256'] for r in read_json(V2/'input_file_checksums.json')['files']}
    for f in FILES.values():
        assert digest(f)==expected[str(f.relative_to(ROOT))],f
    return rule,lock,proof


def flt(x):
    try:
        y=float(x)
        return y if np.isfinite(y) else np.nan
    except (ValueError,TypeError):
        return np.nan


def accession(x):
    return set(re.findall(r'\b[A-Z0-9]{6,10}\b',str(x)))


def exact_rows(rows):
    """Exact parent accession, never inferring from partial descriptions."""
    symbols={}
    for gene,uid in ID.items():
        match=[i for i,a in rows.items() if uid in accession(a)]
        single=[i for i in match if str(rows[i]).strip()==uid]
        if len(single)==1:
            symbols[gene]=single[0]
        elif len(match)==1:
            symbols[gene]=match[0]
        elif len(match)>1:
            raise ValueError(f'Ambiguous exact accession {gene}: {match}')
    if any(g not in symbols for g in MARKERS):
        raise ValueError('Frozen feature accession missing')
    return symbols


def log_linear(x):
    if (x<0).any().any():
        raise ValueError('Negative level in a source linear intensity matrix')
    return np.log2(x+1)


def rank_percentile(a, reference):
    r=np.sort(np.asarray(reference,float)[np.isfinite(reference)])
    x=np.asarray(a,float)
    if len(r)==0:
        return np.full(len(x),np.nan)
    if len(r)==1:
        return np.where(np.isfinite(x),.5,np.nan)
    low=np.searchsorted(r,x,side='left')
    high=np.searchsorted(r,x,side='right')
    return np.where(np.isfinite(x),np.clip((low+(high-low-1)/2)/(len(r)-1),0,1),np.nan)


def standardize(matrix, reference=None, force_rank=False):
    reference=matrix if reference is None else reference
    records=[]
    scaled=pd.DataFrame(index=matrix.index)
    for g in matrix:
        x=reference[g].dropna()
        med=x.median()
        mad=(x-med).abs().median()*1.4826
        iqr=(x.quantile(.75)-x.quantile(.25))/1.349
        scale=mad if mad>0 else iqr
        method='median_MAD' if mad>0 else 'median_IQR'
        if force_rank or not scale>0:
            method='midrank_0_1'
            scaled[g]=rank_percentile(matrix[g],x)
        else:
            scaled[g]=(matrix[g]-med)/scale
        records.append({'gene':g,'method':method,'n_reference_finite':len(x),
                        'median_reference':med,'scaled_MAD':mad,'scaled_IQR':iqr})
    return scaled,pd.DataFrame(records)


def scores(scaled, available=False):
    out=scaled.copy()
    out['Score_Trio']=out[list(PANEL)].mean(axis=1,skipna=available)
    out['Score_EPCAM']=out.EPCAM
    for k,genes in CONTROLS.items():
        use=[g for g in genes if g in scaled]
        if len(use)>=2:
            out[k]=out[use].mean(axis=1,skipna=available)
    return out


def bh(p):
    p=np.array(p,float)
    keep=np.isfinite(p)
    out=np.full(len(p),np.nan)
    if keep.any():
        out[keep]=multipletests(p[keep],method='fdr_bh')[1]
    return out


def boot_fraction(y, seed=SEED, repeats=1000):
    y=np.asarray(y,bool)
    if not len(y):
        return np.nan,np.nan,np.nan
    draws=np.random.default_rng(seed).integers(len(y),size=(repeats,len(y)))
    lo,hi=np.quantile(y[draws].mean(axis=1),[.025,.975])
    return float(y.mean()),float(lo),float(hi)
