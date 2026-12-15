"""Read-only comparison of archived and independently reproduced mouse QC stages."""
from pathlib import Path
import argparse
import hashlib
import json
import pandas as pd


def digest(path):
    h=hashlib.sha256()
    with Path(path).open('rb') as stream:
        for block in iter(lambda:stream.read(1024*1024),b''):h.update(block)
    return h.hexdigest()


def inspect(published, data, output, older_qc, destination):
    published,data,output,older_qc,destination=map(Path,(published,data,output,older_qc,destination))
    destination.mkdir(parents=True,exist_ok=True)
    old_qc=pd.read_csv(published/'preparation_provenance/preparation/qc/qc_summary_by_mouse_pre_doublet.csv')
    new_qc=pd.read_csv(data/'preparation/qc/qc_summary_by_mouse_pre_doublet.csv')
    pd.testing.assert_frame_equal(old_qc,new_qc,check_dtype=False)
    qc=new_qc[new_qc.cells.gt(0)].set_index('gsm')
    a=pd.read_csv(published/'population_coverage.csv').groupby('sample_id').n_cells.sum()
    b=pd.read_csv(output/'population_coverage.csv').groupby('sample_id').n_cells.sum()
    rows=[]
    for sample in a.index:
        sha=digest(data/'sample_h5ad'/f'{sample}.h5ad')
        reconstruction=json.loads((data/'manifests/samples'/f'{sample}_reconstruction.json').read_text())
        assert reconstruction['sha256']==sha
        record={'sample_id':sample,'current_raw_h5ad_sha256':sha,'matches_local_reconstruction_receipt':True,
            'archived_nine_mouse_raw_hash_available':False,'deposited_cells':int(qc.loc[sample,'cells']),
            'pre_doublet_retained_identical':int(qc.loc[sample,'pre_doublet_retained']),
            'published_post_doublet_retained':int(a[sample]),'new_post_doublet_retained':int(b[sample]),
            'post_doublet_count_difference':int(b[sample]-a[sample]),
            'published_doublet_rejections_from_preQC':int(qc.loc[sample,'pre_doublet_retained']-a[sample]),
            'new_doublet_rejections_from_preQC':int(qc.loc[sample,'pre_doublet_retained']-b[sample])}
        current=pd.read_csv(data/'preparation/qc/doublet_scores'/f'{sample}.csv.gz').set_index('cell_id')
        earlier=pd.read_csv(older_qc/f'{sample}.csv.gz').set_index('cell_id').reindex(current.index)
        record['older_20_mouse_doublet_same_cells']=bool(earlier.scrublet_score.notna().all())
        record['older_20_mouse_changed_scores']=int((earlier.scrublet_score!=current.scrublet_score).sum())
        report=json.loads((data/'preparation/qc/doublet_scores'/f'{sample}.json').read_text())
        previous=json.loads((older_qc/f'{sample}.json').read_text())
        record.update(new_scrublet_version=report['scrublet_version'],older_20_mouse_scrublet_version=previous['scrublet_version'],
            new_seed=report['random_seed'],older_20_mouse_seed=previous['random_seed'],fixed_threshold=report['fixed_threshold'])
        rows.append(record)
    result=pd.DataFrame(rows);result.to_csv(destination/'mouse_qc_stage_comparison.csv',index=False)
    old=json.loads((published/'preparation_provenance/preparation_report.json').read_text())
    new=json.loads((data/'preparation_report.json').read_text())
    report={'pre_doublet_aggregate_metrics_identical':True,'published_prepared_sha256':old['prepared_sha256'],
        'new_prepared_sha256':new['prepared_sha256'],'published_cells':old['retained_cells'],'new_cells':new['retained_cells'],
        'recorded_versions_identical':old['versions']==new['versions'],'versions':new['versions'],
        'source_helpers_identical':old['helper_sha256']==new['helper_sha256'],
        'config_hash_identical':old['config_sha256']==new['config_sha256'],
        'earliest_observed_count_divergence':'post-doublet cell retention, before annotation and geometry',
        'exact_cause_established':False,'original_nine_mouse_per_cell_doublet_scores_available':False,
        'original_prepared_input_available':False,'older_twenty_mouse_files_are_not_nine_mouse_input':True,
        'unrecorded_dependency_candidates':['annoy build/version/platform','BLAS/platform details'],
        'candidates_are_not_established_causes':True,'scientific_review_required':True,
        'action':'preserve original primary results; retain independent reproduction, complete prepared matrix and native runs; do not force counts'}
    (destination/'mouse_reproduction_discrepancy.json').write_text(json.dumps(report,indent=2)+'\n')
    print(result[['sample_id','published_post_doublet_retained','new_post_doublet_retained','post_doublet_count_difference']].to_string(index=False))

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for name in ('published','data','output','older-qc','destination'):p.add_argument('--'+name,required=True)
    a=p.parse_args();inspect(a.published,a.data,a.output,a.older_qc,a.destination)
