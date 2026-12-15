#!/usr/bin/env python3
"""Prepare a fresh nine-mouse GSE211713 regulatory/communication application.

No computation runs on import. --stage and an external --data-dir are required.
This workflow does not reproduce or overwrite the frozen all-20-mouse analysis.
"""
from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import subprocess
import sys
import time
from typing import Any
import urllib.parse
import urllib.request

ROOT = Path(__file__).resolve().parents[1]
CONFIG_PATH = ROOT / "configs/gse211713_regulatory_communication_v1.json"
ORTHOLOGY_ATTRIBUTES = ["ensembl_gene_id", "external_gene_name",
    "hsapiens_homolog_ensembl_gene", "hsapiens_homolog_associated_gene_name",
    "hsapiens_homolog_orthology_type", "hsapiens_homolog_orthology_confidence"]
ORTHOLOGY_COLUMNS = ["mouse_ensembl_id", "mouse_symbol", "human_ensembl_id",
    "human_symbol", "orthology_type", "orthology_confidence"]


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def write_json(path: Path, value: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(f".{path.name}.{os.getpid()}.tmp")
    temporary.write_text(json.dumps(value, indent=2, sort_keys=True) + "\n")
    temporary.replace(path)


def configuration() -> dict[str, Any]:
    spec = json.loads(CONFIG_PATH.read_text())
    expected = {f"GSM{n}" for n in (*range(6499593, 6499598), *range(6499609, 6499613))}
    samples = spec["samples"]
    if len(samples) != 9 or {x["geo_accession"] for x in samples} != expected:
        raise ValueError("Specification must contain exactly the selected nine mice")
    if sum(x["deposited_filtered_cells"] for x in samples) != 61230:
        raise ValueError("Unexpected deposited-cell total")
    if spec["paired"] or spec["source_id"] != "GSE211713":
        raise ValueError("This application uses independent GSE211713 mice")
    legacy = json.loads((ROOT / "configs/gse211713_dataset_c_v1.json").read_text())
    official = {x[0]: dict(zip(legacy["sample_columns"], x)) for x in legacy["samples"]}
    if any(sample != official[sample["geo_accession"]] for sample in samples):
        raise ValueError("Selected samples differ from the official-source manifest")
    return spec


def environment(data_dir: Path) -> dict[str, str]:
    env = os.environ.copy()
    env["SCGEO_GSE211713_DATA_DIR"] = str(data_dir)
    if env.get("SSL_CERT_FILE"):
        env["CURL_CA_BUNDLE"] = env["SSL_CERT_FILE"]
    for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
        env[name] = "2"
    return env


def run_logged(command: list[str], log_path: Path, data_dir: Path) -> None:
    log_path.parent.mkdir(parents=True, exist_ok=True)
    with log_path.open("w") as handle:
        subprocess.run(command, env=environment(data_dir), cwd=ROOT,
                       stdout=handle, stderr=subprocess.STDOUT, check=True)


def download_and_build(data_dir: Path, spec: dict[str, Any], workers: int) -> None:
    """Reuse the existing per-GSM downloader and sparse reconstruction."""
    def one(gsm: str) -> str:
        for name in ("download_gse211713_processed.py", "build_gse211713_sparse_h5ad.py"):
            run_logged([sys.executable, str(ROOT / "scripts" / name), "--gsm", gsm],
                       data_dir / "logs" / f"{gsm}_{name}.log", data_dir)
        return gsm
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(one, row["geo_accession"]) for row in spec["samples"]]
        for job in as_completed(jobs):
            print(json.dumps({"stage": "download_and_build", "sample": job.result(), "status": "passed"}), flush=True)


def qc_module(data_dir: Path):
    os.environ["SCGEO_GSE211713_DATA_DIR"] = str(data_dir)
    import gse211713_qc_common as qc
    qc.DATA_DIR = data_dir
    qc.RESULTS = data_dir / "preparation"
    qc.RAW = data_dir / "raw_nine.h5ad"
    return qc


def assemble(data_dir: Path, spec: dict[str, Any]) -> None:
    import anndata as ad
    import numpy as np
    from scipy import sparse
    samples = []
    feature_ids = None
    for record in spec["samples"]:
        gsm = record["geo_accession"]
        path = data_dir / "sample_h5ad" / f"{gsm}.h5ad"
        receipt = json.loads((data_dir / "manifests/samples" / f"{gsm}_reconstruction.json").read_text())
        if receipt["sha256"] != sha256(path):
            raise ValueError(f"Reconstruction checksum mismatch: {gsm}")
        sample = ad.read_h5ad(path)
        if feature_ids is None:
            feature_ids = sample.var_names.copy()
        elif not sample.var_names.equals(feature_ids):
            raise ValueError(f"Feature identity/order differs in {gsm}")
        if not sample.obs_names.is_unique or not sample.var_names.is_unique:
            raise ValueError(f"Duplicate cell or feature identity in {gsm}")
        if sample.n_obs != record["deposited_filtered_cells"]:
            raise ValueError(f"Deposited-cell count differs in {gsm}")
        if not sparse.issparse(sample.X) or np.any(~np.isfinite(sample.X.data)) or np.any(sample.X.data < 0):
            raise ValueError(f"Invalid sparse counts in {gsm}")
        samples.append(sample)
    result = ad.concat(samples, axis=0, join="inner", merge="same", uns_merge=None)
    if result.n_obs != 61230 or not result.obs_names.is_unique:
        raise ValueError("Unexpected nine-mouse cell identities")
    result.X = result.X.tocsr()
    result.write_h5ad(data_dir / "raw_nine.h5ad", compression="gzip", compression_opts=1)
    print(json.dumps({"stage": "assemble", "shape": list(result.shape)}), flush=True)


def run_doublets(data_dir: Path, spec: dict[str, Any], workers: int) -> None:
    def one(gsm: str) -> str:
        run_logged([sys.executable, str(Path(__file__).resolve()), "--stage", "doublet",
                    "--gsm", gsm, "--data-dir", str(data_dir)],
                   data_dir / "logs" / f"{gsm}_doublets.log", data_dir)
        return gsm
    with ThreadPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(one, row["geo_accession"]) for row in spec["samples"]]
        for job in as_completed(jobs):
            print(json.dumps({"stage": "doublets", "sample": job.result(), "status": "passed"}), flush=True)


def annotate_and_fit(data_dir: Path, spec: dict[str, Any]) -> dict[str, Any]:
    import anndata as ad
    import numpy as np
    import pandas as pd
    from scipy import sparse
    from sklearn.decomposition import PCA
    import gse211713_annotation_common as annotation

    started = time.perf_counter()
    qc = qc_module(data_dir)
    raw = ad.read_h5ad(data_dir / "raw_nine.h5ad")
    metrics = pd.read_csv(qc.RESULTS / "qc/per_cell_qc_pre_doublet.csv.gz", index_col="cell_id")
    if not metrics.index.is_unique or set(metrics.index) != set(raw.obs_names):
        raise ValueError("QC cells do not match measured cells uniquely")
    doublets = pd.concat([pd.read_csv(qc.RESULTS / "qc/doublet_scores" / f"{r['geo_accession']}.csv.gz")
                         for r in spec["samples"]]).set_index("cell_id")
    if not doublets.index.is_unique or set(doublets.index) != set(raw.obs_names):
        raise ValueError("Doublet results do not match measured cells uniquely")
    metrics = metrics.join(doublets[["scrublet_score", "scrublet_fixed_threshold_flag"]], validate="one_to_one")
    if metrics["scrublet_score"].isna().any():
        raise ValueError("Missing doublet scores cannot become retained cells")
    metrics["doublet_high_confidence"] = (
        (metrics["scrublet_score"] >= qc.QC_RULES["scrublet_very_high_score"])
        | (metrics["scrublet_fixed_threshold_flag"] & metrics["extreme_high_library"]))
    metrics["retain"] = metrics["pre_doublet_retain"] & ~metrics["doublet_high_confidence"]
    metrics.to_csv(data_dir / "preparation/per_cell_qc.csv.gz")
    adata = raw[metrics.reindex(raw.obs_names)["retain"].to_numpy(bool)].copy()
    del raw
    adata.obs = adata.obs.join(metrics[[name for name in metrics if name not in adata.obs]], validate="one_to_one")
    hvg_table, hvg = qc.dispersion_hvgs(adata.X, adata.var, spec["representation"]["hvg_count"])
    if int(hvg.sum()) != spec["representation"]["hvg_count"]:
        raise ValueError("Too few eligible unsupervised HVGs")
    adata.var["highly_variable"] = hvg
    adata.var["cells_detected"] = hvg_table["cells_detected"].to_numpy()
    adata.var["hvg_score"] = hvg_table["hvg_score"].to_numpy()
    hvg_table.to_csv(data_dir / "preparation/gene_universe_and_hvgs.csv", index=False)

    # Separate annotation PCA uses the existing condition-blind rules.
    annotation.RESULTS = data_dir / "preparation/annotation"
    annotation.RESULTS.mkdir(parents=True, exist_ok=True)
    memory: list[dict[str, Any]] = []
    ann_coordinates, _, ann_matrix = annotation.annotation_pca(adata, memory, started)
    del ann_matrix
    clusters, _, _ = annotation.cluster_graph(ann_coordinates, memory, started)
    labels, cluster_scores, marker_definitions, state_scores = annotation.assign_annotations(adata, clusters)
    if not labels.index.equals(adata.obs_names):
        raise ValueError("Annotation cell order changed")
    adata.obs = adata.obs.join(labels, validate="one_to_one")
    adata.obsm["X_annotation_pca"] = ann_coordinates
    for filename, table in (("cluster_marker_scores", cluster_scores), ("marker_definitions", marker_definitions),
                            ("state_marker_scores", state_scores), ("runtime_memory", pd.DataFrame(memory))):
        table.to_csv(annotation.RESULTS / f"{filename}.csv", index=False)

    # Retain every deposited gene, including measured all-zero genes.
    adata.layers["counts"] = adata.X.tocsr().copy()
    totals = np.asarray(adata.layers["counts"].sum(axis=1)).ravel().astype(np.float64)
    if np.any(totals <= 0):
        raise ValueError("Retained cell has zero library size")
    normalized = (sparse.diags(10000.0 / totals) @ adata.layers["counts"].astype(np.float64)).tocsr()
    np.log1p(normalized.data, out=normalized.data)
    adata.X = normalized
    model = PCA(n_components=spec["representation"]["n_components"], svd_solver="arpack",
                random_state=spec["representation"]["random_seed"])
    model.fit(adata.X[:, hvg])
    loadings = np.zeros((adata.n_vars, model.n_components_), dtype=np.float64)
    loadings[hvg] = model.components_.T
    intercept = -(model.mean_ @ model.components_.T)
    adata.varm["PCs"] = loadings
    adata.obsm["X_pca30"] = np.asarray(adata.X @ loadings) + intercept
    adata.obsm["X_pca"] = adata.obsm["X_pca30"].copy()
    check = model.transform(adata.X[:, hvg])
    residual = float(np.max(np.abs(adata.obsm["X_pca30"] - check)))
    if not np.allclose(adata.obsm["X_pca30"], check, rtol=1e-10, atol=1e-10):
        raise ValueError(f"Fresh PCA affine reconstruction failed: {residual}")
    adata.uns["pca"] = {"variance": model.explained_variance_, "variance_ratio": model.explained_variance_ratio_,
        "intercept": intercept, "params": {"zero_center": True, "use_highly_variable": True},
        "feature_order_sha256": hashlib.sha256("\n".join(adata.var_names).encode()).hexdigest()}
    adata.obs["source_id"] = spec["source_id"]
    adata.obs["sample_id"] = adata.obs["gsm"].astype(str)
    adata.obs["donor_id"] = adata.obs["sample_id"]
    adata.obs["condition"] = np.where(adata.obs["dose_gy"].eq(0), "control", "late_17Gy")
    adata.obs["state"] = adata.obs["major_annotation"].astype(str)
    adata.obs_names = pd.Index([f"{spec['source_id']}:{sample}:{barcode}"
        for sample, barcode in zip(adata.obs["sample_id"], adata.obs["barcode"])], name="cell_id")
    adata.var["mouse_ensembl_id"] = adata.var_names.astype(str)
    if not adata.obs_names.is_unique or adata.obs["sample_id"].nunique() != 9:
        raise ValueError("Source-qualified identity validation failed")
    sample_manifest = pd.DataFrame(spec["samples"])
    sample_manifest["source_id"] = spec["source_id"]
    sample_manifest["sample_id"] = sample_manifest["geo_accession"]
    sample_manifest["condition"] = np.where(sample_manifest["dose_gy"].eq(0), "control", "late_17Gy")
    sample_manifest.to_csv(data_dir / "sample_manifest.csv", index=False)
    states = sorted(set(adata.obs["state"]) | set(annotation.MARKERS["major_modules"]))
    rows = []
    for sample in sample_manifest.itertuples():
        frame = adata.obs[adata.obs["sample_id"].eq(sample.sample_id)]
        for state in states:
            count = int(frame["state"].eq(state).sum())
            rows.append({"source_id": spec["source_id"], "sample_id": sample.sample_id, "condition": sample.condition,
                "state": state, "n_cells": count, "sample_total_cells": len(frame), "population_observed": count > 0,
                "qualified": count >= spec["minimum_cells_per_population_sample"]
                    and state != annotation.MARKERS["assignment_rules"]["ambiguous_label"]})
    pd.DataFrame(rows).to_csv(data_dir / "population_coverage.csv", index=False)
    adata.obs.groupby(["sample_id", "condition", "state", "annotation_confidence"], observed=True).size().rename("n_cells").reset_index().to_csv(data_dir / "annotation_confidence_counts.csv", index=False)
    report = {"stage": "prepared", "status": "passed", "shape": list(adata.shape), "deposited_cells": 61230,
        "retained_cells": adata.n_obs, "full_deposited_gene_universe_retained": True, "sample_count": 9,
        "pca_affine_max_abs_residual": residual, "n_hvgs": int(hvg.sum()), "normalization": spec["qc"]["normalization"],
        "annotation_status": spec["annotation"]["status"], "runtime_seconds": time.perf_counter() - started,
        "config_sha256": sha256(CONFIG_PATH),
        "helper_sha256": {name: sha256(ROOT / "scripts" / name) for name in (
            "gse211713_qc_common.py", "gse211713_annotation_common.py", "build_gse211713_sparse_h5ad.py")},
        "marker_config_sha256": sha256(ROOT / "configs/gse211713_annotation_markers_v1.json"),
        "source_file_manifest_paths": [str(data_dir / "manifests/samples" / f"{x['geo_accession']}_download_manifest.json") for x in spec["samples"]],
        "versions": {name: importlib.metadata.version(name) for name in ("anndata", "numpy", "scipy", "pandas", "scikit-learn", "scrublet", "igraph", "leidenalg")},
        "interpretation_limits": spec["interpretation_limits"]}
    adata.uns["regulatory_communication_preparation"] = {"source_id": spec["source_id"], "config_sha256": report["config_sha256"],
        "normalization": report["normalization"], "annotation_status": report["annotation_status"],
        "fresh_representation": True, "counts_layer": "counts", "affine_residual": residual}
    temporary = data_dir / f".prepared.{os.getpid()}.h5ad"
    adata.write_h5ad(temporary, compression="gzip", compression_opts=1)
    reopened = ad.read_h5ad(temporary, backed="r")
    try:
        if reopened.shape != adata.shape or not reopened.obs_names.equals(adata.obs_names):
            raise ValueError("Written H5AD validation failed")
    finally:
        reopened.file.close()
    temporary.replace(data_dir / "prepared.h5ad")
    report["prepared_sha256"] = sha256(data_dir / "prepared.h5ad")
    write_json(data_dir / "preparation_report.json", report)
    print(json.dumps(report), flush=True)
    return report


def retrieve_orthology(data_dir: Path, spec: dict[str, Any]) -> dict[str, Any]:
    import pandas as pd
    directory = data_dir / "orthology"
    directory.mkdir(parents=True, exist_ok=True)
    query = ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query>'
        '<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" count="" datasetConfigVersion="0.6">'
        '<Dataset name="mmusculus_gene_ensembl" interface="default">'
        + ''.join(f'<Attribute name="{name}"/>' for name in ORTHOLOGY_ATTRIBUTES) + '</Dataset></Query>')
    query_path, raw_path, receipt_path = directory / "query.xml", directory / "mouse_human_biomart.tsv", directory / "retrieval.json"
    url = spec["orthology"]["url"] + "?query=" + urllib.parse.quote(query)
    if raw_path.exists():
        if not receipt_path.exists():
            raise ValueError("Existing BioMart file lacks retrieval provenance")
        receipt = json.loads(receipt_path.read_text())
        if receipt["raw_sha256"] != sha256(raw_path) or query_path.read_text() != query:
            raise ValueError("Cached BioMart file or query differs from receipt")
    else:
        query_path.write_text(query)
        with urllib.request.urlopen(url, timeout=120) as response:
            contents, headers = response.read(), dict(response.headers.items())
        if not contents.startswith(b"Gene stable ID\tGene name\tHuman gene stable ID"):
            raise ValueError("Unexpected BioMart mapping response")
        raw_path.write_bytes(contents)
        receipt = {"url": url, "retrieved_utc": datetime.now(timezone.utc).isoformat(), "headers": headers,
                   "raw_sha256": sha256(raw_path), "query_sha256": sha256(query_path)}
        try:
            with urllib.request.urlopen(spec["orthology"]["url"] + "?type=registry", timeout=30) as response:
                registry = response.read()
            (directory / "biomart_registry.xml").write_bytes(registry)
            receipt["registry_sha256"] = sha256(directory / "biomart_registry.xml")
        except Exception as error:
            receipt["registry_status"] = f"unavailable: {type(error).__name__}"
        write_json(receipt_path, receipt)
    table = pd.read_csv(raw_path, sep="\t", dtype=str, keep_default_na=False)
    if table.shape[1] != len(ORTHOLOGY_COLUMNS):
        raise ValueError("Unexpected BioMart field count")
    table.columns = ORTHOLOGY_COLUMNS
    table = table.drop_duplicates().reset_index(drop=True)
    table["status"] = "excluded_non_one2one_or_low_confidence"
    eligible = (table["orthology_type"].eq("ortholog_one2one") & table["orthology_confidence"].eq("1")
        & table[["mouse_ensembl_id", "human_ensembl_id", "human_symbol"]].ne("").all(axis=1))
    candidates = table.loc[eligible]
    ambiguous = (candidates.duplicated("mouse_ensembl_id", keep=False)
        | candidates.duplicated("human_ensembl_id", keep=False) | candidates.duplicated("human_symbol", keep=False))
    table.loc[candidates.index, "status"] = "retained_confident_one2one"
    table.loc[candidates.index[ambiguous], "status"] = "excluded_ambiguous_identifier_or_symbol"
    selected = table.loc[table["status"].eq("retained_confident_one2one")].copy()
    if selected.empty:
        raise ValueError("No strict high-confidence one-to-one orthologs")
    for column in ("mouse_ensembl_id", "human_ensembl_id", "human_symbol"):
        if not selected[column].is_unique:
            raise ValueError(f"Orthology mapping not unique: {column}")
    table.to_csv(directory / "orthology_audit.csv", index=False)
    selected.to_csv(directory / "strict_mouse_human.csv", index=False)
    report = {"status": "passed", "mapping_rows": len(table), "retained_rows": len(selected),
        "status_counts": table["status"].value_counts().to_dict(), "source_raw_sha256": sha256(raw_path),
        "strict_mapping_sha256": sha256(directory / "strict_mouse_human.csv"),
        "join_key": "mouse_ensembl_id", "unique_mapping_before_measured_feature_intersection": True}
    write_json(directory / "orthology_report.json", report)
    print(json.dumps(report), flush=True)
    return report


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--stage", required=True, choices=("check", "download", "assemble", "qc", "doublet", "prepare", "orthology", "all"))
    parser.add_argument("--data-dir", required=True, type=Path)
    parser.add_argument("--workers", type=int, default=2)
    parser.add_argument("--gsm")
    args = parser.parse_args()
    spec, data_dir = configuration(), args.data_dir.expanduser().resolve()
    if data_dir == ROOT or ROOT in data_dir.parents:
        raise ValueError("Expression data must remain outside this repository")
    if not 1 <= args.workers <= 4:
        raise ValueError("Use one to four workers")
    if args.stage == "check":
        print(json.dumps({"status": "passed", "config_sha256": sha256(CONFIG_PATH),
                          "samples": 9, "deposited_cells": 61230, "analysis_executed": False}))
        return 0
    data_dir.mkdir(parents=True, exist_ok=True)
    os.environ.update(environment(data_dir))
    snapshot = data_dir / "analysis_specification.json"
    if snapshot.exists() and json.loads(snapshot.read_text()) != spec:
        raise ValueError("Output directory has a different analysis specification")
    write_json(snapshot, spec)
    if args.stage in ("download", "all"):
        download_and_build(data_dir, spec, args.workers)
    if args.stage in ("assemble", "all"):
        assemble(data_dir, spec)
    if args.stage in ("qc", "all"):
        qc_module(data_dir).compute_metrics()
        run_doublets(data_dir, spec, args.workers)
    if args.stage == "doublet":
        if args.gsm not in {x["geo_accession"] for x in spec["samples"]}:
            raise ValueError("--gsm must identify one of the nine selected mice")
        qc_module(data_dir).doublet_sample(args.gsm)
    if args.stage in ("prepare", "all"):
        annotate_and_fit(data_dir, spec)
    if args.stage in ("orthology", "all"):
        retrieve_orthology(data_dir, spec)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
