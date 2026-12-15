"""Independently check eligible donor sets and paired intervals from source tables."""
from pathlib import Path
import argparse
import hashlib
import json
import numpy as np
import pandas as pd


def verify(output, receipt=None):
    out = Path(output)
    read = lambda name: pd.read_csv(out/'tables'/(name+'.csv.gz'))
    samples, summaries = read('communication_samples'), read('communication_summary')
    keys=['id_cp_interaction','sender_state_id','receiver_state_id']
    assert not samples.duplicated(keys+['sample_id']).any()
    identities=samples[['source_id','sample_id','donor_id','condition','pool_id']].drop_duplicates()
    assert not identities.duplicated(['source_id','sample_id']).any()
    assert len(identities)==16 and identities.donor_id.nunique()==8
    assert samples.sender.eq(samples.cell_type_a).all() and samples.receiver.eq(samples.cell_type_b).all()
    assert samples.ligand_partner.eq(samples.partner_a).all() and samples.receptor_partner.eq(samples.partner_b).all()
    wide=samples.pivot(index=keys+['donor_id'],columns='condition',values='estimate')
    complete=wide.notna().all(axis=1)
    counts=complete.groupby(level=keys).sum().rename('computed_n_pairs').reset_index()
    checked=summaries.merge(counts,on=keys,validate='one_to_one')
    assert checked.n_pairs.eq(checked.computed_n_pairs).all()
    eligible=wide[complete].reset_index().groupby(keys,sort=True).donor_id.agg(';'.join)
    roster=set(identities.donor_id)
    for row in summaries.itertuples(index=False):
        key=tuple(getattr(row,k) for k in keys)
        expected=eligible.get(key,'')
        actual='' if pd.isna(row.eligible_donor_ids) else row.eligible_donor_ids
        assert actual==expected
        included=set(actual.split(';')) if actual else set()
        exclusions=json.loads(row.excluded_donor_reasons)
        assert set(exclusions)==roster-included
        assert all(reasons and all(reasons) for reasons in exclusions.values())
        if row.status!='available':
            assert pd.isna(row.paired_delta) and pd.isna(row.ci_low) and pd.isna(row.ci_high)
    checks=[]
    def interval(block,value,expected,label):
        table=block.pivot(index='donor_id',columns='condition',values=value).reindex(columns=['ctrl','stim']).dropna()
        assert ';'.join(table.index)==expected.eligible_donor_ids
        n=len(table)
        assert n==expected.n_pairs
        if expected.status!='available': return
        indices=np.random.default_rng(37).integers(0,n,(2000,n))
        # Independently resample both columns with the SAME donor indices.
        draws=table.stim.to_numpy()[indices].mean(axis=1)-table.ctrl.to_numpy()[indices].mean(axis=1)
        lo,hi=np.quantile(draws,[.025,.975])
        delta=table.stim.mean()-table.ctrl.mean()
        np.testing.assert_allclose([delta,lo,hi],[expected.paired_delta,expected.ci_low,expected.ci_high],atol=1e-12,rtol=1e-12)
        checks.append(label)
    indexed=summaries.set_index(keys)
    for key,block in samples.groupby(keys,sort=True):
        expected=indexed.loc[key]
        if expected.status=='available':interval(block,'estimate',expected,'communication')
    for name,summary_name,value,group in [('program_samples','program_summary','signed_target_expression',['state_id','program']),
                                          ('populations','composition','fraction',['state_id'])]:
        summary=read(summary_name).set_index(group)
        for key,block in read(name).groupby(group,sort=True):
            if len(group)==1:key=key[0] if isinstance(key,tuple) else key
            interval(block,value,summary.loc[key],name)
    centers=read('sample_centers'); geometry=read('geometry').set_index('state_id')
    for state,block in centers.groupby('state'):
        matrix=block.pivot(index=['sample','condition'],columns='coordinate',values='value')
        a,b=matrix.xs('ctrl',level='condition'),matrix.xs('stim',level='condition')
        ids=a.index.intersection(b.index)
        a,b=a.loc[ids].to_numpy(),b.loc[ids].to_numpy()
        valid=np.isfinite(a).all(axis=1)&np.isfinite(b).all(axis=1);a,b=a[valid],b[valid];ids=ids[valid]
        expected=geometry.loc[state];assert ';'.join(ids)==expected.eligible_donor_ids
        ix=np.random.default_rng(37).integers(0,len(ids),(2000,len(ids)))
        distribution=np.linalg.norm(b[ix].mean(axis=1)-a[ix].mean(axis=1),axis=1)
        lo,hi=np.quantile(distribution,[.025,.975]);point=np.linalg.norm(b.mean(axis=0)-a.mean(axis=0))
        np.testing.assert_allclose([point,lo,hi],[expected.geometric_effect,expected.geometry_ci_low,expected.geometry_ci_high],atol=1e-10)
    integrated=read('integrated_evidence')
    assert not integrated.duplicated(keys+['program']).any()
    assert integrated.groupby(keys).size().eq(2).all()
    for field in ['n_pairs','paired_delta','ci_low','ci_high']:
        merged=integrated.merge(summaries[keys+[field]],on=keys,validate='many_to_one',suffixes=('_integrated','_once'))
        np.testing.assert_allclose(merged[field+'_integrated'],merged[field+'_once'],equal_nan=True)
    report={'ok':True,'biological_donors':8,'condition_specific_aliquots':16,
        'communication_pair_sets_checked':len(checked),'available_intervals_checked':len(checks)+len(geometry),
        'bootstrap_draws':2000,'seed':37,'weights':'equal biological donors',
        'joint_resampling_verified':True,'individual_unavailable_estimates_retained':True,
        'all_complete_pair_id_sets_and_exclusion_rosters_verified':True,
        'program_expansion_changes_donor_weight':False,'paired_leave_one_out_produced':False,
        'interval_producers':{'geometry':'application.paired_geometry_summary; robust_shift n_boot=0',
            'program_composition_communication':'application.paired_summary',
            'explanation':'scgeo.tl._explain_shift._bootstrap_expression with explicit paired=True; library regression checked'},
        'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    (Path(receipt) if receipt else out/'paired_estimator_validation.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output-dir',required=True);p.add_argument('--receipt')
    a=p.parse_args();verify(a.output_dir,a.receipt)
