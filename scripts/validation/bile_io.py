"""Read exact assay coordinates and establish patient units before modeling."""
from collections import defaultdict
from itertools import islice
import re
from zipfile import ZipFile
from xml.etree import ElementTree as ET

import numpy as np
import pandas as pd

from common import FILES, MARKERS, POS, ROOT, RES, Workbook, exact_rows, flt, log_linear, tsv, write_json


def read_psc():
    book=Workbook(FILES['PSC']); src=iter(book.rows('Sample info'))
    expected={'A':'Run name','B':'Med&Group','C':'Group','D':'Medinsight ID','E':'Sample ID','F':'Sample'}
    assert book.cells(next(src))==expected
    rows=[]
    for i,row in enumerate(src,2):
        a=book.cells(row)
        rows.append({'run_id':a['F'],'run_filename':a['A'],'med_group':a['B'], 'group':a['C'],
                     'patient_id':a['D'],'sample_id':a['E'],'sample_info_row':i})
    meta=pd.DataFrame(rows).set_index('run_id')
    assert meta.index.is_unique and meta.run_filename.is_unique and len(meta)==161
    assert meta.patient_id.nunique()==128 and meta.sample_id.nunique()==159
    data=iter(book.rows('PEAKS data'))
    heads=[book.cells(row) for row in islice(data,7)]
    col={key:v for key,v in heads[0].items() if key!='E'}
    assert set(col.values())==set(meta.index) and heads[-1]['A']=='Accession'
    for i,kind in enumerate(('sample_id','patient_id','group','med_group','run_filename'),1):
        assert all(heads[i][k]==meta.loc[v,kind] for k,v in col.items()),kind
    meta['peaks_column']=pd.Series({v:k for k,v in col.items()})
    names={}; matrix={}
    for row_number,row in enumerate(data,8):
        d=book.cells(row)
        if d.get('A'):
            names[row_number]=d['A']
            matrix[row_number]=[flt(d.get(k)) for k in col]
    return meta,pd.DataFrame.from_dict(matrix,orient='index',columns=list(col.values())).T,names


def stone_rows():
    with ZipFile(FILES['Stone']) as z:
        name='xl/worksheets/sheet.xml'
        ss=ET.fromstring(z.read('xl/sharedStrings.xml'))
        strings=[''.join(t.text or '' for t in a.findall('.//{*}t')) for a in ss]
        with z.open(name) as f:
            for _,row in ET.iterparse(f,events=('end',)):
                if not row.tag.endswith('}row'):
                    continue
                out=[]
                for c in row:
                    v=c.findtext('{*}v')
                    if c.get('t')=='s':
                        v=strings[int(v)]
                    elif c.get('t')=='inlineStr':
                        v=''.join(a.text or '' for a in c.findall('.//{*}t'))
                    out.append(v or '')
                yield out
                row.clear()


def read_stone():
    iterator=iter(stone_rows()); hdr=next(iterator)
    assert hdr[3]=='Accession'
    cols={}
    for mode,prefix in (('normalized','Abundances (Normalized)'),('raw','Abundance')):
        group={}
        pat=re.compile(rf'^{re.escape(prefix)}: (F\d+): Sample, (Stone|Cancer)$')
        for j,h in enumerate(hdr):
            m=pat.fullmatch(h)
            if m:
                code,diagnosis=m.groups()
                group[code]=(j,diagnosis)
        assert len(group)==60
        cols[mode]=group
    order=[f'F{i}' for i in range(1,61)]
    assert all(cols['normalized'][x][1]==cols['raw'][x][1] for x in order)
    names={}; m1={}; m2={}
    for i,row in enumerate(iterator,2):
        if len(row)!=len(hdr):
            raise ValueError(f'Stone Excel row {i} has inconsistent implicit columns')
        if row[3]:
            names[i]=row[3]
            m1[i]=[flt(row[cols['normalized'][x][0]]) for x in order]
            m2[i]=[flt(row[cols['raw'][x][0]]) for x in order]
    norm=pd.DataFrame(m1,index=order); raw=pd.DataFrame(m2,index=order)
    meta=pd.DataFrame({'run_id':order,'group':[cols['normalized'][x][1] for x in order],
                       'normalized_column_1based':[cols['normalized'][x][0]+1 for x in order],
                       'raw_column_1based':[cols['raw'][x][0]+1 for x in order]}).set_index('run_id')
    assigned=[f'{meta.iloc[i].group}_Block{i%30//3+1:02d}' for i in range(60)]
    meta['patient_id']=assigned
    meta['replicate']=[(i%3)+1 for i in range(60)]
    assert meta.groupby('patient_id').size().eq(3).all()
    assessment=[]
    for mode,z in (('normalized',norm),('raw',raw)):
        q=log_linear(z)
        # Technical concordance across all suitable features, with feature-wise centering.
        q=q.loc[:,q.gt(0).sum(axis=0).ge(12)]
        qc=q-q.median(axis=0)
        rho=qc.T.corr(method='pearson',min_periods=40)
        for rid in meta.index:
            own=meta.index[meta.patient_id.eq(meta.loc[rid,'patient_id']) & (meta.index!=rid)]
            other=meta.index[meta.patient_id.ne(meta.loc[rid,'patient_id'])]
            near=rho.loc[rid,own]
            far=rho.loc[rid,other]
            assessment.append({'scale':mode,'run_id':rid,'patient_id':meta.loc[rid,'patient_id'],
                               'matched_pair_r_min':near.min(),'between_pair_r_max':far.max(),
                               'top_two_both_expected':set(rho.loc[rid].drop(rid).nlargest(2).index)==set(own)})
    return meta,norm,raw,names,pd.DataFrame(assessment)


def qc_and_aggregate(meta, matrix, names, name):
    match=exact_rows(names)
    scoped=matrix.loc[:,list(match.values())].rename(columns={i:g for g,i in match.items()})
    log_linear(matrix)
    depth=matrix.gt(0).sum(axis=1)
    trial=meta.assign(detected_proteins=depth, median_log_intensity=log_linear(matrix).where(matrix.gt(0)).median(axis=1))
    trial['qc_pass']=depth.gt(0)
    marker=[]
    for g in (*MARKERS,*POS):
        x=scoped[g] if g in scoped else pd.Series(dtype=float)
        marker.append({'gene':g,'accession_row':match.get(g),'positives':int(x.gt(0).sum()),
                       'explicit_zeros':int(x.eq(0).sum()),'raw_NA':int(x.isna().sum()),
                       'numeric_sd_after_LOD':x.fillna(0).std(),'passes':bool(len(x) and x.fillna(0).nunique()>1)})
    markers=pd.DataFrame(marker)
    tsv(trial.reset_index(),name+'_run_c1.tsv')
    tsv(markers,name+'_feature_c1.tsv')
    if not trial.qc_pass.all() or not markers.loc[markers.gene.isin(MARKERS),'passes'].all():
        raise ValueError(f'{name} C1 failed; run QC and exact-feature tables retained')
    key=[trial.patient_id,trial.group]
    lv=log_linear(matrix)
    primary=lv.fillna(0).groupby(key).mean()
    observed=lv.groupby(key).mean()
    positive=lv.where(matrix.gt(0)).groupby(key).mean()
    agg=trial.groupby(['patient_id','group']).agg(
        n_runs=('n_runs' if 'n_runs' in trial else 'sample_id' if 'sample_id' in trial else 'qc_pass','size'),
        depth=('detected_proteins','mean'), median_intensity=('median_log_intensity','mean'))
    assert len(primary)==len(observed)==len(agg) and primary.index.is_unique
    return {'primary':primary,'observed':observed,'positive':positive,'depth':agg, 'run_qc':trial,
            'matrix_log':lv,'match':match,'names':names,'feature_qc':markers}


def psc_index(bundle):
    q=bundle['run_qc'].reset_index()
    all_groups=q.groupby('patient_id').group.agg(lambda x:tuple(sorted(set(x))))
    columns=['PSC','PSC-CCA']; priority=('PSC-CCA','PSC to CCA','PSC to Dysplasia','PSC-Dysplasia',
                                        'PSC','CCA only','AIH','overlap PSC/AIH','Excluded-chemo')
    g=q.groupby(['patient_id','group']).agg(n_runs=('run_id','size'), run_ids=('run_id',';'.join),
                                          sample_ids=('sample_id',lambda x:';'.join(dict.fromkeys(x))),
                                          sample_coordinates=('peaks_column',';'.join)).reset_index()
    g['observed_patient_groups']=g.patient_id.map(all_groups.map('|'.join))
    g['cross_group']=g.patient_id.map(all_groups.map(len)).gt(1)
    g['strict_primary']=g.group.isin(columns)&~g.cross_group
    g['group_unique_primary']=g.group.isin(columns)&~(g.group.eq('PSC')&g.observed_patient_groups.str.contains('PSC-CCA',regex=False))
    g['projected_index_group']=g.patient_id.map(all_groups.map(lambda x:next(v for v in priority if v in x)))
    g['eligibility_reason']=np.select([g.strict_primary,g.group_unique_primary,g.group.isin(columns)],
        ['strict eligible','cross-time ID. Concurrent-labelled sample only in inclusive sensitivity',
         'cross-time ID. PSC sample excluded from both contrasts'],'prespecified non-primary stratum')
    for flag in ('strict_primary','group_unique_primary'):
        assert g.loc[g[flag],'patient_id'].is_unique
    assert g.loc[g.cross_group,'patient_id'].nunique()==7
    tsv(g,'pxd063290_patient_index_audit.tsv')
    return g.set_index(['patient_id','group'])


def profile_scope(bundle, idx, level='primary'):
    return bundle[level].loc[list(idx),list(bundle['match'].values())].rename(columns={k:g for g,k in bundle['match'].items()})
