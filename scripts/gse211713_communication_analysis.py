"""New nine-mouse scGeo program and communication application.

This driver uses existing geometry APIs and optional upstream CellPhoneDB.
It leaves historical 20-mouse evidence unchanged. Programs are supplied
marker sets shared with annotation; links to signaling are cooccurrence only.
"""
from __future__ import annotations

import hashlib
import importlib.metadata
import json
import os
import runpy
import subprocess
from copy import deepcopy
from pathlib import Path

import anndata as ad
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import sparse
import scgeo as sg

ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = ROOT / 'configs/gse211713_regulatory_communication_v1.json'
SOURCE, CONTRAST = 'GSE211713', 'control_vs_late_17Gy'
GROUPS = ('control', 'late_17Gy')
RECEIVER = 'fibroblast/stromal'
STATES = ('epithelial', 'endothelial', RECEIVER, 'myeloid', 'lymphoid')
MIN_CELLS, MIN_SAMPLES, SEED = 30, 3, 1729
PROGRAM_SOURCE = 'configs/gse211713_annotation_markers_v1.json; supplied marker programs also used for annotation'


def digest(path):
    h = hashlib.sha256()
    with Path(path).open('rb') as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b''):
            h.update(block)
    return h.hexdigest()


def json_write(path, value):
    def encode(x):
        if isinstance(x, np.ndarray):
            return x.tolist()
        if isinstance(x, np.generic):
            return x.item()
        if isinstance(x, Path):
            return str(x)
        raise TypeError(type(x).__name__)
    Path(path).write_text(json.dumps(value, indent=2, default=encode) + '\n')


def library_source_provenance():
    package = Path(sg.__file__).resolve().parent
    commit = None
    if (package.parent / '.git').exists():
        result = subprocess.run(['git', '-C', str(package.parent), 'rev-parse', 'HEAD'],
                                capture_output=True, text=True, check=False)
        if result.returncode == 0:
            commit = result.stdout.strip()
    return {'installed_version': sg.__version__, 'git_commit': commit,
            'source_file_sha256': {str(p.relative_to(package)): digest(p)
                                  for p in sorted(package.rglob('*.py'))},
            'status': 'unreleased_feature_source; package version alone does not identify these APIs'}


def save_table(frame, output, name):
    frame.to_csv(output / name, index=False)


def analysis_specification():
    """Use the tracked design, already checked against the official manifest."""
    from gse211713_communication_data import configuration
    spec = configuration()
    if (spec['source_id'] != SOURCE or spec['contrast_id'] != CONTRAST
            or (spec['condition0'], spec['condition1']) != GROUPS or spec['paired']
            or spec['primary_receiver'] != RECEIVER
            or spec['minimum_cells_per_population_sample'] != MIN_CELLS
            or spec['minimum_eligible_samples_per_condition'] != MIN_SAMPLES
            or spec['representation']['name'] != 'X_pca30'
            or spec['representation']['n_components'] != 30):
        raise ValueError('The tracked specification differs from this application; use an explicitly revised new analysis')
    return spec


def validate_prepared_input(data_dir):
    """Bind prepared RNA to its completed preparation and current design."""
    data_dir = Path(data_dir)
    prepared = data_dir / 'prepared.h5ad'
    report_path = data_dir / 'preparation_report.json'
    snapshot_path = data_dir / 'analysis_specification.json'
    for path in (prepared, report_path, snapshot_path):
        if not path.is_file():
            raise FileNotFoundError(f'Required prepared-input provenance is missing: {path}; rerun the preparation workflow')
    spec = analysis_specification()
    report = json.loads(report_path.read_text())
    snapshot = json.loads(snapshot_path.read_text())
    if snapshot != spec:
        raise ValueError('Prepared input has a different analysis specification; prepare a new analysis in a separate directory')
    config_hash = digest(CONFIG_PATH)
    if report.get('status') != 'passed' or report.get('stage') != 'prepared':
        raise ValueError('Prepared input has no successful completed preparation report')
    if report.get('config_sha256') != config_hash:
        raise ValueError('Preparation config_sha256 does not match the current tracked specification; prepare a new analysis')
    prepared_hash = digest(prepared)
    if report.get('prepared_sha256') != prepared_hash:
        raise ValueError('prepared.h5ad SHA256 differs from the completed preparation report; no analysis was performed')
    return {'prepared_sha256': prepared_hash, 'config_sha256': config_hash,
            'preparation_report_sha256': digest(report_path),
            'analysis_specification_sha256': digest(snapshot_path)}


def sample_difference(frame, value, n_boot=2000):
    """Descriptive unpaired, equal-mouse bootstrap, excluding missing estimates."""
    if frame[['sample_id', 'condition']].isna().any().any() or frame.duplicated('sample_id').any():
        raise ValueError('One estimate per independent mouse required; a mouse cannot occur in both unpaired conditions')
    if not frame.condition.isin(GROUPS).all():
        raise ValueError('Sample estimate condition is outside the prespecified contrast')
    a, b = [frame.loc[frame.condition.eq(g), value].dropna().to_numpy(float) for g in GROUPS]
    if not np.isfinite(np.r_[a, b]).all():
        raise ValueError('Nonfinite sample estimates')
    result = {'n_control': len(a), 'n_late': len(b), 'difference': np.nan,
              'ci_low': np.nan, 'ci_high': np.nan, 'loo_same_sign_fraction': np.nan,
              'status': 'insufficient_samples', 'unit': 'independent_mouse',
              'interval_scope': 'conditional_unpaired_mouse_bootstrap'}
    if min(len(a), len(b)) < MIN_SAMPLES:
        return result
    delta = b.mean() - a.mean()
    rng = np.random.default_rng(SEED)
    boot = rng.choice(b, (n_boot, len(b))).mean(1) - rng.choice(a, (n_boot, len(a))).mean(1)
    loo = [b.mean() - np.delete(a, i).mean() for i in range(len(a))]
    loo += [np.delete(b, i).mean() - a.mean() for i in range(len(b))]
    result.update(difference=float(delta), ci_low=float(np.quantile(boot, .025)),
                  ci_high=float(np.quantile(boot, .975)), status='descriptive',
                  loo_same_sign_fraction=float(np.mean(np.sign(loo) == np.sign(delta))))
    return result


def roster_and_coverage(a, output):
    spec = analysis_specification()
    if a.obs[['source_id', 'sample_id', 'condition']].isna().any().any():
        raise ValueError('The prespecified source/sample/condition identities must be complete')
    roster = a.obs[['source_id', 'sample_id', 'condition']].drop_duplicates().copy()
    conditions = {r['geo_accession']: GROUPS[0] if r['dose_gy'] == 0 else GROUPS[1]
                  for r in spec['samples']}
    expected = set(conditions)
    if (not roster.source_id.eq(SOURCE).all() or roster.duplicated('sample_id').any()
            or set(roster.sample_id) != expected or len(roster) != 9):
        raise ValueError('The prespecified nine-mouse source/sample roster is required')
    if not roster.condition.eq(roster.sample_id.map(conditions)).all():
        raise ValueError('Sample accession-to-condition mapping differs from the prespecified official design')
    if 'donor_id' in a.obs and (a.obs.donor_id.isna().any()
                               or not a.obs.donor_id.eq(a.obs.sample_id).all()):
        raise ValueError('Donor identity must match the independent mouse accession in this study')
    roster = roster.sort_values('sample_id').reset_index(drop=True)
    roster['contrast_id'], roster['group0'], roster['group1'] = CONTRAST, *GROUPS
    roster['donor_id'] = roster.sample_id
    rows = []
    for r in roster.itertuples():
        mask = a.obs.sample_id.eq(r.sample_id).to_numpy()
        counts = a.obs.loc[mask, 'state'].value_counts()
        for state in sorted(set(a.obs.state.astype(str)) | set(STATES)):
            n = int(counts.get(state, 0))
            rows.append({'source_id': SOURCE, 'sample_id': r.sample_id, 'condition': r.condition,
                         'state': state, 'n_cells': n, 'fraction': n / int(mask.sum()),
                         'measurement_status': 'observed' if n else 'absent',
                         'analysis_status': 'eligible' if n >= MIN_CELLS else 'absent' if not n else 'insufficient_cells'})
    coverage = pd.DataFrame(rows)
    save_table(roster, output, 'sample_contrasts.csv')
    save_table(coverage, output, 'population_coverage.csv')
    refined = (a.obs.groupby(['sample_id', 'condition', 'state', 'annotation_state'], observed=True)
               .size().rename('n_cells').reset_index())
    refined_rows = []
    for state in STATES:
        children = sorted(refined.loc[refined.state.eq(state), 'annotation_state'].unique())
        for r in roster.itertuples():
            parent_n = coverage.loc[(coverage.sample_id == r.sample_id) & (coverage.state == state), 'n_cells'].iloc[0]
            for child in children:
                sub = refined[(refined.sample_id == r.sample_id) & (refined.state == state)
                              & (refined.annotation_state == child)]
                n = int(sub.n_cells.sum())
                refined_rows.append({'source_id': SOURCE, 'sample_id': r.sample_id, 'condition': r.condition,
                                     'state': state, 'annotation_state': child, 'n_cells': n,
                                     'within_parent_fraction': n / parent_n if parent_n else np.nan})
    save_table(pd.DataFrame(refined_rows), output, 'refined_composition.csv')
    return roster, coverage


def supplied_programs(a, output):
    cfg = json.loads((ROOT / 'configs/gse211713_annotation_markers_v1.json').read_text())
    specs = {'stromal_matrix_markers': cfg['major_modules'][RECEIVER]['genes'],
             'myofibroblast_markers': cfg['refined_modules']['myofibroblast']['genes']}
    modules, membership = {}, []
    for name, symbols in specs.items():
        ids = []
        for symbol in symbols:
            found = a.var_names[a.var.gene_symbol.eq(symbol)]
            status = 'measured_unique' if len(found) == 1 else 'absent' if not len(found) else 'ambiguous_symbol'
            membership.append({'program': name, 'requested_symbol': symbol,
                               'feature_id': found[0] if len(found) == 1 else None,
                               'status': status, 'evidence_source': PROGRAM_SOURCE})
            if len(found) == 1:
                ids.append(found[0])
        if len(ids) >= 2:
            modules[name] = ids
    save_table(pd.DataFrame(membership), output, 'program_membership.csv')
    if not modules:
        raise ValueError('No program has two measured, uniquely matched members')
    return modules


def geometry_and_programs(a, roster, coverage, output):
    modules = supplied_programs(a, output)
    effects, program_rows, sensitivity, centers = [], [], [], []
    for state in STATES:
        covered = coverage[(coverage.state == state) & (coverage.analysis_status == 'eligible')]
        counts = covered.groupby('condition', observed=True).size()
        for r in roster.itertuples():
            mask = (a.obs.sample_id.eq(r.sample_id) & a.obs.state.eq(state)).to_numpy()
            n = int(mask.sum())
            for program, members in modules.items():
                value = float(a.X[mask][:, a.var_names.get_indexer(members)].mean()) if n >= MIN_CELLS else np.nan
                program_rows.append({'source_id': SOURCE, 'sample_id': r.sample_id, 'condition': r.condition,
                                     'state': state, 'program': program, 'value': value, 'n_cells': n,
                                     'n_measured_members': len(members), 'evidence_source': PROGRAM_SOURCE,
                                     'evidence_status': 'supplied_program_measured_RNA_shared_annotation',
                                     'status': 'measured' if n >= MIN_CELLS else 'insufficient_cells'})
        base = {'source_id': SOURCE, 'contrast_id': CONTRAST, 'state': state, 'representation': 'X_pca30',
                'evidence_source': 'scgeo.tl.robust_shift', 'group0': GROUPS[0], 'group1': GROUPS[1]}
        if min(int(counts.get(g, 0)) for g in GROUPS) < MIN_SAMPLES:
            effects.append({**base, 'evidence_status': 'insufficient_samples', 'delta_norm': np.nan})
            continue
        work = a[a.obs.state.eq(state) & a.obs.sample_id.isin(set(covered.sample_id))].copy()
        sg.tl.robust_shift(work, rep='X_pca30', condition_key='condition', group0=GROUPS[0], group1=GROUPS[1],
                           sample_key='sample_id', by='state', center='mean', n_boot=500, seed=SEED,
                           store_key='communication_shift')
        bundle = work.uns['scgeo']['communication_shift']
        point = bundle['by'][state]
        effects.append({**base, 'evidence_status': 'observed_sample_aware_RNA_geometry',
                        'delta_norm': point['delta_norm'], 'normalized_delta_norm': point['normalized_delta_norm'],
                        'ci_low': point['bootstrap_magnitude_ci95'][0], 'ci_high': point['bootstrap_magnitude_ci95'][1],
                        'n_control': point['n_samples0'], 'n_late': point['n_samples1'],
                        'n_cells_control': point['n_cells0'], 'n_cells_late': point['n_cells1'],
                        'interval_scope': 'mouse_bootstrap_conditional_on_fitted_representation'})
        cent = sg.get.sample_centers(bundle)
        cent['source_id'] = SOURCE
        centers.append(cent)
        for ndim in (10, 20, 30):
            work.obsm[f'X_pca{ndim}'] = np.asarray(work.obsm['X_pca30'])[:, :ndim]
            for estimator in ('mean', 'geometric_median'):
                sg.tl.robust_shift(work, rep=f'X_pca{ndim}', condition_key='condition', group0=GROUPS[0],
                                   group1=GROUPS[1], sample_key='sample_id', center=estimator, n_boot=0,
                                   store_key='sensitivity')
                p = work.uns['scgeo']['sensitivity']['global']
                sensitivity.append({'state': state, 'representation': f'X_pca{ndim}', 'center': estimator,
                                    'delta_norm': p['delta_norm'], 'normalized_delta_norm': p['normalized_delta_norm'],
                                    'n_control': p['n_samples0'], 'n_late': p['n_samples1']})
        if state == RECEIVER:
            explanation = sg.tl.explain_shift(work, shift_key='communication_shift', loadings_key='PCs',
                                             modules=modules, min_cells=MIN_CELLS, min_samples=MIN_SAMPLES,
                                             n_boot=500, seed=SEED, store_key='communication_explanation')
            json_write(output / 'mapping_audit.json', explanation['mapping'])
            save_table(explanation['summary'], output, 'molecular_accounting_summary.csv')
            genes = explanation['genes'].copy()
            genes['gene_symbol'] = genes.gene.map(a.var.gene_symbol)
            save_table(genes, output, 'gene_contributions.csv.gz')
            save_table(explanation['programs'], output, 'program_contributions.csv')
    effect, programs = pd.DataFrame(effects), pd.DataFrame(program_rows)
    save_table(effect, output, 'state_effects.csv')
    save_table(pd.concat(centers, ignore_index=True), output, 'sample_centers.csv')
    save_table(pd.DataFrame(sensitivity), output, 'representation_estimator_sensitivity.csv')
    save_table(programs, output, 'sample_programs.csv')
    contrasts = [{'source_id': SOURCE, 'contrast_id': CONTRAST, 'group0': GROUPS[0], 'group1': GROUPS[1],
                  'state': state, 'program': program, **sample_difference(frame, 'value')}
                 for (state, program), frame in programs.groupby(['state', 'program'], observed=True)]
    save_table(pd.DataFrame(contrasts), output, 'program_contrasts.csv')
    return effect, programs


def attach_contrast_summaries(evidence, communication_contrasts, program_contrasts):
    """Retain sample values alongside separately estimated mouse-level summaries."""
    attrs = deepcopy(evidence.attrs)
    out = evidence.copy()
    definitions = out[['source_id', 'contrast_id', 'group0', 'group1']].drop_duplicates()
    for prefix, table, keys in (
        ('communication_contrast_', communication_contrasts,
         ['source_id', 'contrast_id', 'id_cp_interaction', 'sender', 'receiver']),
        ('program_contrast_', program_contrasts.rename(columns={'state': 'receiver'}),
         ['source_id', 'contrast_id', 'receiver', 'program']),
    ):
        if table[keys].isna().any().any() or table.duplicated(keys).any():
            raise ValueError(f'{prefix} summaries must have unique, complete identity keys')
        groups = table[['source_id', 'contrast_id', 'group0', 'group1']].drop_duplicates()
        check = groups.merge(definitions, how='left', on=list(groups.columns),
                             validate='many_to_one', indicator=True)
        if not check['_merge'].eq('both').all():
            raise ValueError(f'{prefix} group definitions differ from the evidence contrast')
        renamed = table.rename(columns={c: prefix + c for c in table.columns if c not in keys})
        if (set(renamed.columns) - set(keys)) & set(out.columns):
            raise ValueError(f'{prefix} output columns already exist')
        out = out.merge(renamed, how='left', on=keys, sort=False,
                        validate='many_to_one', indicator=True)
        if len(out) != len(evidence) or not out.pop('_merge').eq('both').all():
            raise ValueError(f'{prefix} summary join lost coverage or changed row counts')
    out.attrs = attrs
    out.attrs['audit']['condition_summaries'] = {
        'communication_rows': len(communication_contrasts),
        'program_rows': len(program_contrasts), 'output_rows_unchanged': True,
        'join_validation': 'complete_many_to_one_with_explicit_group_definitions'}
    return out


def join_evidence(candidate, roster, effects, programs, contrasts, output):
    links = candidate[['source_id', 'id_cp_interaction', 'receiver']].drop_duplicates()
    links['contrast_id'] = CONTRAST
    links = links.merge(pd.DataFrame({'program': sorted(programs.program.unique())}), how='cross')
    links['link_source'] = 'prespecified shared receiver state; no receptor-to-program prior supplied'
    links['link_evidence_status'] = 'cooccurrence_only_not_pathway_or_causal_link'
    save_table(links, output, 'interaction_program_links.csv')
    evidence = sg.get.communication_evidence(candidate, sample_contrasts=roster, state_effects=effects,
                                           programs=programs, links=links)
    evidence = attach_contrast_summaries(evidence, contrasts, pd.read_csv(output / 'program_contrasts.csv'))
    json_write(output / 'evidence_join_audit.json', evidence.attrs['audit'])
    save_table(evidence, output, 'integrated_evidence.csv.gz')
    return evidence


def plot_results(output, effects, programs, candidates, contrasts):
    plt.rcParams.update({'font.size': 10, 'axes.spines.top': False, 'axes.spines.right': False,
                         'svg.fonttype': 'none', 'pdf.fonttype': 42})
    palette = {'control': '#3d7187', 'late_17Gy': '#c96938'}
    figure_dir = output / 'figures'
    figure_dir.mkdir(exist_ok=True)
    # A failed display-coverage rule must not expose a previous run's figure.
    for suffix in ('png', 'svg', 'pdf'):
        (figure_dir / f'communication_candidates.{suffix}').unlink(missing_ok=True)
    (output / 'displayed_candidate_samples.csv').unlink(missing_ok=True)
    def export(fig, stem):
        for fmt in ('png', 'svg', 'pdf'):
            fig.savefig(figure_dir / f'{stem}.{fmt}', dpi=180, bbox_inches='tight')
        plt.close(fig)
    centers = pd.read_csv(output / 'sample_centers.csv')
    c = centers[centers.state.eq(RECEIVER) & centers.coordinate.isin([0, 1])]
    points = c.pivot(index=['sample', 'condition'], columns='coordinate', values='value').reset_index()
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.2), layout='constrained')
    for condition, frame in points.groupby('condition'):
        axes[0].scatter(frame[0], frame[1], s=80, label=f'{condition} (n={len(frame)})', color=palette[condition])
        for r in frame.itertuples(index=False, name=None):
            axes[0].annotate(r[0][-3:], (r[2], r[3]), xytext=(5, 4), textcoords='offset points', fontsize=8)
    axes[0].set(title='Fibroblast/stromal mouse centers', xlabel='PC1 (display)', ylabel='PC2 (display)')
    axes[0].legend(frameon=False, fontsize=8)
    frame = effects[effects.delta_norm.notna()].sort_values('delta_norm')
    y = np.arange(len(frame))
    axes[1].hlines(y, frame.ci_low, frame.ci_high, color='#566573', lw=2)
    axes[1].scatter(frame.delta_norm, y, color='#273b4a', zorder=3)
    axes[1].set(yticks=y, yticklabels=frame.state, xlabel='Displacement norm in 30 PCs',
                title='Equal-mouse state shifts · bootstrap 95% range')
    export(fig, 'state_geometry')
    p = programs[programs.state.eq(RECEIVER)]
    names = list(p.program.unique())
    fig, axes = plt.subplots(1, len(names), figsize=(10.5, 4), squeeze=False, layout='constrained')
    for ax, name in zip(axes.ravel(), names):
        for x, condition in enumerate(GROUPS):
            f = p[(p.program == name) & (p.condition == condition)].sort_values('sample_id')
            ax.scatter(x + np.linspace(-.10, .10, len(f)), f.value, s=65, color=palette[condition], zorder=3)
            ax.hlines(f.value.mean(), x - .2, x + .2, color=palette[condition], lw=3)
        ax.set(xticks=[0, 1], xticklabels=['Control', 'Late 17 Gy'],
               ylabel='Mean member log1p(CP10k) per mouse', title=name.replace('_', ' '))
    fig.suptitle('Supplied receiver programs · shared with annotation, not independent validation', fontsize=11)
    export(fig, 'receiver_programs')
    qualified = contrasts[(contrasts.status == 'descriptive') & (contrasts.n_control == 5)
                          & (contrasts.n_late == 4)].copy()
    qualified['abs_difference'] = qualified.difference.abs()
    selected = qualified.sort_values(['abs_difference', 'id_cp_interaction', 'sender'],
                                     ascending=[False, True, True]).head(8)
    # Human database gene/complex labels are for display only; stable partner
    # IDs and measured mouse subunits remain in the exported evidence.
    names = candidates[['id_cp_interaction', 'gene_a', 'gene_b', 'ligand_partner', 'receptor_partner']].drop_duplicates()
    for side, role in (('a', 'ligand'), ('b', 'receptor')):
        partner = names[f'{role}_partner']
        names[f'{role}_display'] = names[f'gene_{side}'].where(
            partner.str.startswith('simple:') & names[f'gene_{side}'].notna(),
            partner.str.replace(r'^(simple|complex):', '', regex=True))
    selected = selected.merge(names[['id_cp_interaction', 'ligand_display', 'receptor_display']],
                              on='id_cp_interaction', validate='many_to_one', how='left')
    save_table(selected, output, 'displayed_candidates.csv')
    if len(selected):
        sample_order = sorted(candidates.sample_id.unique())
        matrix, labels, rows = [], [], []
        for r in selected.itertuples():
            f = candidates[(candidates.id_cp_interaction == r.id_cp_interaction)
                           & (candidates.sender == r.sender)].set_index('sample_id')
            matrix.append(f.mean_for_condition_summary.reindex(sample_order).to_numpy(float))
            labels.append(f'Sender: {r.sender} → receiver: stromal\nLigand: {r.ligand_display} → receptor: {r.receptor_display}')
            rows.append(f.reset_index().assign(ligand_display=r.ligand_display, receptor_display=r.receptor_display))
        save_table(pd.concat(rows, ignore_index=True), output, 'displayed_candidate_samples.csv')
        fig, ax = plt.subplots(figsize=(15, max(4.5, .72 * len(labels) + 1.8)), layout='constrained')
        im = ax.imshow(np.asarray(matrix), cmap='viridis', aspect='auto')
        ax.set(yticks=range(len(labels)), yticklabels=labels, xticks=range(len(sample_order)),
               xticklabels=[s[-3:] for s in sample_order],
               xlabel='Independent mouse (GSM suffix); control left, late 17 Gy right',
               title='Incoming candidates with complete subunit support in all nine mice')
        ax.axvline(4.5, color='white', lw=2)
        fig.colorbar(im, ax=ax, label='CellPhoneDB mean on common log1p(CP10k) scale')
        export(fig, 'communication_candidates')
    return selected


def run_application(data_dir, output_dir):
    from gse211713_communication_cpdb import run_cellphonedb
    from gse211713_communication_specificity import run_receiver_specificity
    data_dir, output = Path(data_dir).resolve(), Path(output_dir).resolve()
    output.mkdir(parents=True, exist_ok=True)
    path = data_dir / 'prepared.h5ad'
    if not path.is_file():
        raise FileNotFoundError(f'Run gse211713_communication_data.py first: {path}')
    input_receipt = validate_prepared_input(data_dir)
    library_source = library_source_provenance()
    if os.environ.get("SCGEO_SOURCE_ROOT"):
        verifier = runpy.run_path(str(Path(os.environ["SCGEO_SOURCE_ROOT"]) / "scripts/deployment_preflight.py"))["environment_report"]
        verification = verifier(expected_commit=os.environ["SCGEO_EXPECTED_COMMIT"], source_root=os.environ["SCGEO_SOURCE_ROOT"])
        json_write(output / "environment_verification.json", verification)
        if not verification["ok"]:
            raise ValueError("Exact installed core identity verification failed")
    a = ad.read_h5ad(path)
    preparation = a.uns.get('regulatory_communication_preparation', {})
    if (preparation.get('config_sha256') != input_receipt['config_sha256']
            or preparation.get('source_id') != SOURCE
            or not preparation.get('fresh_representation', False)):
        raise ValueError('Prepared AnnData provenance differs from the completed preparation/current design')
    if not a.obs_names.is_unique or not a.var_names.is_unique or not sparse.issparse(a.X):
        raise ValueError('Unique qualified identities and sparse RNA are required')
    roster, coverage = roster_and_coverage(a, output)
    effects, programs = geometry_and_programs(a, roster, coverage, output)
    specificity = run_receiver_specificity(a, output)
    candidates, contrasts = run_cellphonedb(a, roster, coverage, data_dir, output,
        reuse_from=os.environ.get('SCGEO_COMMUNICATION_REUSE_CPDB_FROM'))
    evidence = join_evidence(candidates, roster, effects, programs, contrasts, output)
    displayed = plot_results(output, effects, programs, candidates, contrasts)
    selection = displayed[['source_id', 'contrast_id', 'id_cp_interaction', 'sender', 'receiver']].copy()
    selection['display_rank'] = np.arange(1, len(selection) + 1)
    displayed_evidence = evidence.merge(selection, how='inner',
                                       on=list(selection.columns[:-1]), validate='many_to_one')
    displayed_evidence = displayed_evidence.sort_values(['display_rank', 'sample_id', 'program'])
    save_table(displayed_evidence, output, 'displayed_integrated_evidence.csv.gz')
    if library_source != library_source_provenance():
        raise RuntimeError('scGeo source changed during analysis; repeat from a fixed source revision')
    summary = {'source_id': SOURCE, 'contrast_id': CONTRAST,
               'analysis_scope': 'new_nine_mouse_application_not_frozen_20_mouse_results',
               'input_sha256': input_receipt['prepared_sha256'],
               'prepared_input_validation': input_receipt, 'n_cells': a.n_obs, 'n_genes': a.n_vars,
               'library_source': library_source,
               'n_control': 5, 'n_late': 4, 'sample_unit': 'independent_mouse',
               'min_cells_per_state_sample': MIN_CELLS, 'expression_fraction_threshold': 0.10,
               'n_integrated_rows': len(evidence), 'n_displayed_candidates': len(displayed),
               'program_source': PROGRAM_SOURCE,
               'receiver_specificity_diagnostic': {
                   'analysis_type': specificity['analysis_type'],
                   'high_confidence_cells': specificity['high_confidence_cells'],
                   'ambient_confounding_resolved': specificity['ambient_confounding_resolved'],
                   'audit_file': 'receiver_specificity_audit.json'},
               'communication_method': 'CellPhoneDB analysis; no cell-label permutation p-values calculated',
               'limitations': ['Cross-sectional association; no within-mouse longitudinal comparison',
                               'Individual control ages/time alignment and technical batch covariates unavailable',
                               'Marker-inferred broad states; subset composition and ambient RNA remain relevant',
                               'Human interaction and orthology priors applied to measured mouse RNA',
                               'Programs share RNA and annotation inputs; no independent validation or network rewiring',
                               'Program/interaction links are cooccurrence; receptor TFs are database priors only',
                               'Bootstrap intervals condition on fitted representation, annotation and feature definitions',
                               'No spatial colocalization, receptor activation, or causal signaling established'],
               'versions': {p: importlib.metadata.version(p) for p in
                            ('scgeo', 'cellphonedb', 'anndata', 'numpy', 'pandas', 'scipy', 'scikit-learn')}}
    json_write(output / 'analysis_summary.json', summary)
    checks = {str(f.relative_to(output)): digest(f) for f in sorted(output.rglob('*'))
              if f.is_file() and f.suffix not in {'.h5ad', '.ipynb'} and f.name != 'checksums.json'}
    json_write(output / 'checksums.json', checks)
    return summary


if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--data-dir', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, required=True)
    args = parser.parse_args()
    print(json.dumps(run_application(args.data_dir, args.output_dir), indent=2))
