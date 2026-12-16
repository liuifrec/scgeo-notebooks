"""Audit all pinned protein Ligand-Receptor IDs; no measured score is generated."""
from pathlib import Path
import argparse
import json
import hashlib
import subprocess
import tempfile
import runpy
import numpy as np
import pandas as pd
from application import database_tables, digest
from scgeo.get import cellphonedb_results


def audit(data, output, published_core_root):
    db, catalog, members = database_tables(Path(data))
    expected = 'b726745421b6c8f091f9b464e1d20fc676908d18a6669a969eb08877f6dff07f'
    if digest(db) != expected:
        raise ValueError('Database differs from the reviewed v5 database')
    native = catalog.copy()
    native['A_population|B_population'] = np.nan
    result = cellphonedb_results(native, source_id='database_audit', sample_id=None, condition='not_applicable',
        method='analysis', method_version='not_executed', database_version='5.0.0', normalization='not_applicable',
        interaction_catalog=catalog, provenance={'database_sha256': expected})['interactions']
    out = catalog.copy()
    labels = members.groupby('partner').gene.apply(lambda x: '+'.join(sorted(x))).to_dict()
    out['molecular_components_a'] = out.partner_a.map(labels)
    out['molecular_components_b'] = out.partner_b.map(labels)
    out['old_direction'] = np.where(out.receptor_a == out.receptor_b, 'unresolved',
                                    np.where(out.receptor_b, 'a_to_b', 'b_to_a'))
    out['old_direction_basis'] = 'Ligand-Receptor plus unequal receptor flags'
    out['old_included'] = out.old_direction.ne('unresolved')
    lookup = result.set_index('id_cp_interaction')
    out['new_direction'] = out.id_cp_interaction.map(lookup.direction_status)
    out['new_direction_basis'] = out.id_cp_interaction.map(lookup.direction_basis)
    out['new_included'] = out.new_direction.eq('a_to_b')
    frozen = subprocess.check_output(['git', '-C', str(published_core_root), 'show',
        '69fbbd47e53b8171cba6255a9c67f2c123edd11a:scgeo/get/_cellphonedb.py'])
    with tempfile.TemporaryDirectory() as directory:
        module = Path(directory)/'published_cellphonedb.py'
        module.write_bytes(frozen)
        policy = runpy.run_path(str(module))['_orientation']
        actual = [policy(row) for _, row in catalog.iterrows()]
    out['published_direction'] = [v[0] for v in actual]
    out['published_direction_basis'] = [v[1] for v in actual]
    out['published_policy_matches'] = out.new_direction.eq(out.published_direction)
    out['ligand_partner'] = out.partner_a
    out['receptor_partner'] = out.partner_b
    published_universe = Path(__file__).resolve().parents[2] / 'notebooks/applications/results/gse211713/communication/cellphonedb/directional_protein_interaction_universe.csv.gz'
    archived = pd.read_csv(published_universe)
    if set(archived.id_cp_interaction) != set(out.id_cp_interaction):
        raise ValueError('Published application interaction IDs differ')
    fields = ['partner_a','partner_b','receptor_a','receptor_b']
    archived = archived[['id_cp_interaction'] + fields].rename(columns={c:'published_'+c for c in fields})
    out = out.merge(archived,on='id_cp_interaction',validate='one_to_one')
    if not all(out[c].eq(out['published_'+c]).all() for c in fields):
        raise ValueError('Published application molecular identities differ')
    out['published_molecular_identity_matches'] = True
    out['database_sha256'] = expected
    output = Path(output); output.mkdir(parents=True, exist_ok=True)
    out.to_csv(output/'directionality_all_1475.csv', index=False)
    targets = ['CPI-SS09B2ACA25','CPI-SS0DC98E54D','CPI-SS0452C6098','CPI-SS00561BBD7']
    out[out.id_cp_interaction.isin(targets)].to_csv(output/'targeted_directionality.csv',index=False)
    report={'database_sha256':expected, 'published_parser_sha256':hashlib.sha256(frozen).hexdigest(),
        'published_core_commit':'69fbbd47e53b8171cba6255a9c67f2c123edd11a','interactions':len(out),
        'receptor_flags': {str(k):int(v) for k,v in out.groupby(['receptor_a','receptor_b']).size().items()},
        'old_unresolved':int(out.old_direction.eq('unresolved').sum()),
        'old_reversed':int(out.old_direction.eq('b_to_a').sum()),
        'new_unresolved':int(out.new_direction.eq('unresolved').sum()),
        'published_policy_matches':bool(out.published_policy_matches.all()),
        'published_application_ids_and_partner_flags_match':True,
        'old_planned_contrasts':int(out.old_included.sum()*8*2),'new_planned_contrasts':int(out.new_included.sum()*8*2),
        'meaning':'database-directed compatibility, not measured signaling'}
    (output/'directionality_summary.json').write_text(json.dumps(report,indent=2)+'\n')
    return report

if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--data-dir',required=True);parser.add_argument('--output-dir',required=True);parser.add_argument('--published-core-root',required=True)
    a=parser.parse_args();print(json.dumps(audit(a.data_dir,a.output_dir,a.published_core_root),indent=2))
