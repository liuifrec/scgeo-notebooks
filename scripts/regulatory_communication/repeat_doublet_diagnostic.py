"""Repeat one existing mouse QC calculation in a new directory, without refiltering."""
import argparse
import hashlib
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
import gse211713_qc_common as qc  # noqa: E402


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--data-dir', required=True, type=Path)
    p.add_argument('--output-dir', required=True, type=Path)
    p.add_argument('--gsm', default='GSM6499593')
    a = p.parse_args()
    if a.output_dir.exists():
        raise FileExistsError('Use a fresh diagnostic directory; existing QC is never overwritten.')
    qc.DATA_DIR, qc.RESULTS = a.data_dir.resolve(), a.output_dir.resolve()
    qc.doublet_sample(a.gsm)
    reference = a.data_dir / 'preparation/qc/doublet_scores' / (a.gsm + '.csv.gz')
    repeated = a.output_dir / 'qc/doublet_scores' / (a.gsm + '.csv.gz')
    old, new = [pd.read_csv(path).set_index('cell_id').sort_index() for path in (reference, repeated)]
    pd.testing.assert_frame_equal(old, new, check_exact=True)
    sha = lambda path: hashlib.sha256(Path(path).read_bytes()).hexdigest()
    receipt = {'ok': True, 'sample_id': a.gsm, 'cells': len(new),
               'raw_input_sha256': sha(a.data_dir / 'sample_h5ad' / (a.gsm + '.h5ad')),
               'qc_helper_sha256': sha(qc.__file__), 'script_sha256': sha(__file__),
               'reference_scores_sha256': sha(reference), 'repeat_scores_sha256': sha(repeated),
               'scores_and_flags_exactly_identical': True,
               'max_absolute_score_difference': float(np.max(np.abs(old.scrublet_score - new.scrublet_score))),
               'historical_nine_mouse_scores_available': False,
               'interpretation': 'Within-current-environment repeat only; does not explain the historical discrepancy.'}
    (a.output_dir / 'repeat_receipt.json').write_text(json.dumps(receipt, indent=2) + '\n')
    print(json.dumps(receipt, indent=2))
