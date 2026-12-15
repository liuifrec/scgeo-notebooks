"""Rejoin the immutable published mouse evidence; do not reconstruct native data."""
from pathlib import Path
import argparse
import json
import hashlib
import scgeo
import scgeo.get._communication_evidence as core_join
import pandas as pd
from gse211713_communication_analysis import join_evidence


def run(source, output):
    source, output = Path(source), Path(output)
    output.mkdir(parents=True, exist_ok=True)
    def read(name):
        path = source / name
        if not path.exists(): path = path.with_name(path.name+'.gz')
        return pd.read_csv(path)
    candidates = read('communication_candidate_samples.csv.gz')
    roster = read('sample_contrasts.csv')
    effects = read('state_effects.csv')
    programs = read('sample_programs.csv')
    contrasts = read('communication_condition_contrasts.csv')
    read('program_contrasts.csv').to_csv(output/'program_contrasts.csv',index=False)
    result = join_evidence(candidates, roster, effects, programs, contrasts, output)
    previous = read('integrated_evidence.csv.gz')
    pd.testing.assert_frame_equal(result[previous.columns].reset_index(drop=True), previous,
                                  check_dtype=False, check_exact=False, atol=1e-12, rtol=1e-12)
    report = {'ok':True, 'kind':'replay_of_published_sample_level_evidence_join',
        'scgeo_file':scgeo.__file__,
        'core_join_sha256':hashlib.sha256(Path(core_join.__file__).read_bytes()).hexdigest(),
        'native_CPDB_reexecuted':False, 'native_tables_reconstructed':False,
        'all_published_evidence_columns_preserved':True,
        'source_snapshot_sha256':hashlib.sha256((source/'snapshot_manifest.json').read_bytes()).hexdigest(),
        'primary_geometry_and_communication_results_unchanged':True,
        'interpretation':'Checks the integrated core join on the published primary inputs; does not resolve fresh QC/annotation reproducibility.'}
    (output/'validation.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--source',required=True);p.add_argument('--output',required=True)
    a=p.parse_args();run(a.source,a.output)
