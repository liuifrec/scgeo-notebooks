"""Export actual resolved, complex, same-population and unresolved role examples."""
from pathlib import Path
import argparse
import json
import zipfile
import numpy as np
import pandas as pd
import scgeo as sg


def audit(run, data, output):
    run,data,output=map(Path,(run,data,output));output.mkdir(parents=True,exist_ok=True)
    samples=pd.read_csv(run/'tables/communication_samples.csv.gz')
    rows=[]
    def retain(frame,kind):
        if not frame.empty:
            r=frame.iloc[0].to_dict();r['audit_case']=kind;rows.append(r)
    retain(samples[samples.id_cp_interaction.eq('CPI-SS09B2ACA25')], 'explicit_LR_equal_flags_HBEGF_EGFR')
    retain(samples[samples.id_cp_interaction.eq('CPI-SS0DC98E54D')], 'explicit_LR_opposing_flags_CD80_CD28')
    retain(samples[samples.receptor_partner.str.startswith('complex:') & samples.status.eq('available')], 'complete_receptor_complex')
    retain(samples[samples.population_pair_type.eq('same-population') & samples.status.eq('available')], 'same-population_not_autocrine_proof')
    # Use an actual native row outside the predeclared LR-only candidate set.
    db=data/'cpdb_v5/cellphonedb-data-5.0.0/cellphonedb.zip'
    with zipfile.ZipFile(db) as archive:
        interactions=pd.read_csv(archive.open('interaction_table.csv'))
    unresolved=interactions[interactions.directionality.notna() & interactions.directionality.ne('Ligand-Receptor')]
    folder=sorted((run/'cellphonedb').iterdir())[0]
    native=pd.read_csv(folder/'means_result.tsv',sep='\t')
    native=native[native.id_cp_interaction.isin(unresolved.id_cp_interaction)].iloc[:1]
    if native.empty:raise ValueError('No native unresolved-category audit example')
    catalog=native[['id_cp_interaction','partner_a','partner_b']].merge(
        unresolved[['id_cp_interaction','directionality']],on='id_cp_interaction',validate='one_to_one')
    context=json.loads((folder/'run.json').read_text());sample=context['sample_id']
    pop=pd.read_csv(run/'tables/populations.csv.gz');pop=pop[pop.sample_id.eq(sample)].copy()
    pop['measurement_status']=np.where(pop.n_cells.eq(0),'absent','observed')
    result=sg.get.cellphonedb_results(native,interaction_catalog=catalog,source_id='GSE96583',sample_id=sample,
        donor_id=pop.donor_id.iloc[0],condition=pop.condition.iloc[0],pool_id=pop.pool_id.iloc[0],
        method='analysis',method_version='5.0.1',database_version='5.0.0',normalization='log1p(CP10k)',
        population_coverage=pop[['cell_type','n_cells','measurement_status']],provenance={'database_sha256':context['database_sha256']})
    candidate=result['interactions'];assert candidate.direction_status.eq('unresolved').all()
    retain(candidate,'native_explicit_unsupported_category')
    fields=['audit_case','source_id','sample_id','donor_id','condition','pool_id','id_cp_interaction','interacting_pair',
        'partner_a','partner_b','cell_type_a','cell_type_b','receptor_a','receptor_b','directionality','direction_status',
        'direction_basis','sender','receiver','ligand_partner','receptor_partner','population_pair_type',
        'sender_n_cells','receiver_n_cells','sender_population_status','receiver_population_status',
        'ligand_n_required_subunits','ligand_n_measured_subunits','ligand_n_supported_subunits','ligand_subunit_status',
        'receptor_n_required_subunits','receptor_n_measured_subunits','receptor_n_supported_subunits','receptor_subunit_status',
        'mean','estimate','status','molecular_coverage_status']
    pd.DataFrame(rows).reindex(columns=fields).to_csv(output/'role_mapping_audit.csv',index=False)
    selected=pd.read_csv(run/'tables/displayed_communication.csv.gz')
    keys=['id_cp_interaction','sender_state_id','receiver_state_id']
    shown=samples.merge(selected[keys],on=keys,validate='many_to_one')
    shown.to_csv(output/'displayed_candidate_aliquots.csv.gz',index=False,compression={'method':'gzip','mtime':0})
    print('Verified role cases:',[r['audit_case'] for r in rows])

if __name__=='__main__':
    p=argparse.ArgumentParser()
    for n in ['run','data','output']:p.add_argument('--'+n,required=True)
    a=p.parse_args();audit(a.run,a.data,a.output)
