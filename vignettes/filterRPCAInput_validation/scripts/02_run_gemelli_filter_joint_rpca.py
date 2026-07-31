#!/usr/bin/env python3
"""Run Gemelli on the exact inputs exported by the mia validation."""

from __future__ import annotations

import argparse
import hashlib
import importlib.metadata
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
from biom import Table
from gemelli.preprocessing import matrix_rclr
from gemelli.rpca import joint_rpca, rpca_table_processing


CONFIG_TYPES = {
    "run_label": str,
    "data_variant": str,
    "min_sample_count": int,
    "min_feature_count": int,
    "min_feature_frequency": float,
    "n_components": int,
    "max_iterations": int,
    "n_test_samples": int,
    "seed": int,
    "expected_mia_version": str,
    "expected_mia_commit": str,
}


def read_config(path: Path) -> dict[str, object]:
    frame = pd.read_csv(path, sep="\t")
    missing = set(CONFIG_TYPES) - set(frame.columns)
    if len(frame) != 1 or missing:
        raise ValueError(
            "config.tsv must contain one row and all required columns; missing: "
            + ", ".join(sorted(missing))
        )
    row = frame.iloc[0]
    config = {name: cast(row[name]) for name, cast in CONFIG_TYPES.items()}
    config["expected_mia_commit"] = str(config["expected_mia_commit"]).lower()

    for name in ("min_sample_count", "min_feature_count"):
        raw = float(row[name])
        if not np.isfinite(raw) or raw < 0 or not raw.is_integer():
            raise ValueError(f"{name} must be a non-negative integer")
    if not 0 <= float(config["min_feature_frequency"]) <= 1:
        raise ValueError("min_feature_frequency must be between 0 and 1")
    if int(config["n_components"]) < 2:
        raise ValueError("n_components must be at least 2")
    if not 1 <= int(config["max_iterations"]) <= 100:
        raise ValueError("max_iterations must be between 1 and 100")
    return config


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def verify_manifest(input_dir: Path) -> pd.DataFrame:
    manifest = pd.read_csv(input_dir / "input_manifest.tsv", sep="\t", dtype=str)
    if set(manifest.columns) != {"file", "sha256"}:
        raise ValueError("input_manifest.tsv must contain file and sha256 columns")
    manifest["observed_sha256"] = [
        sha256(input_dir / filename) for filename in manifest["file"]
    ]
    manifest["identical"] = manifest["sha256"] == manifest["observed_sha256"]
    if not manifest["identical"].all():
        changed = manifest.loc[~manifest["identical"], "file"].tolist()
        raise ValueError("R-exported inputs changed: " + ", ".join(changed))
    return manifest


def read_table(path: Path) -> tuple[pd.DataFrame, Table]:
    frame = pd.read_csv(path, sep="\t", index_col="feature_id")
    frame.index, frame.columns = frame.index.astype(str), frame.columns.astype(str)
    if frame.empty or frame.index.has_duplicates or frame.columns.has_duplicates:
        raise ValueError(f"Empty table or duplicate IDs: {path}")
    frame = frame.apply(pd.to_numeric, errors="raise").astype(float)
    values = frame.to_numpy()
    if not np.isfinite(values).all() or (values < 0).any():
        raise ValueError(f"Values must be finite and non-negative: {path}")
    table = Table(
        values,
        observation_ids=frame.index.tolist(),
        sample_ids=frame.columns.tolist(),
    )
    return frame, table


def read_metadata(path: Path, sample_order: list[str]) -> pd.DataFrame:
    metadata = pd.read_csv(path, sep="\t", dtype=str)
    if not {"sample_id", "train_test"}.issubset(metadata.columns):
        raise ValueError("sample_metadata.tsv needs sample_id and train_test")
    if metadata["sample_id"].duplicated().any():
        raise ValueError("sample_metadata.tsv contains duplicate sample IDs")
    metadata = metadata.set_index("sample_id")
    if metadata.index.tolist() != sample_order:
        raise ValueError("Metadata and input tables must have the same sample order")
    if set(metadata["train_test"]) != {"train", "test"}:
        raise ValueError("train_test must contain both train and test")
    return metadata


def filter_two_pass(tables: list[Table], **thresholds: float) -> list[Table]:
    """Reproduce the two filtering passes inside Gemelli Joint-RPCA."""

    def process(items: list[Table]) -> list[Table]:
        return [rpca_table_processing(table.copy(), **thresholds) for table in items]

    def keep_shared(items: list[Table]) -> list[Table]:
        shared = set.intersection(*(set(x.ids(axis="sample")) for x in items))
        if not shared:
            raise ValueError("No shared samples remain after filtering")
        order = [x for x in items[0].ids(axis="sample") if x in shared]
        return [x.filter(order, axis="sample", inplace=False) for x in items]

    return keep_shared(process(keep_shared(process(tables))))


def write_ids(ids: list[str], path: Path, column: str) -> None:
    pd.DataFrame({column: ids}).to_csv(path, sep="\t", index=False)


def version(name: str) -> str:
    try:
        return importlib.metadata.version(name)
    except importlib.metadata.PackageNotFoundError:
        return "not-installed"


def installed_commit(name: str) -> str:
    try:
        text = importlib.metadata.distribution(name).read_text("direct_url.json")
        return str(json.loads(text or "{}").get("vcs_info", {}).get("commit_id", "not-recorded"))
    except (importlib.metadata.PackageNotFoundError, json.JSONDecodeError):
        return "not-recorded"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-dir", required=True, type=Path)
    project = parser.parse_args().project_dir.expanduser().resolve()
    config = read_config(project / "config.tsv")
    run = str(config["run_label"])
    input_dir = project / "input" / run
    output = project / "results" / run / "gemelli"
    output.mkdir(parents=True, exist_ok=True)

    manifest = verify_manifest(input_dir)
    manifest.to_csv(
        output / "gemelli_input_manifest_verification.tsv", sep="\t", index=False
    )

    modalities = ["MGX", "MTX"]
    inputs = [read_table(input_dir / f"input_{name}.tsv") for name in modalities]
    frames, tables = map(list, zip(*inputs))
    sample_order = frames[0].columns.tolist()
    if any(frame.columns.tolist() != sample_order for frame in frames[1:]):
        raise ValueError("All input tables must have the same sample order")
    if set(frames[0].index) & set(frames[1].index):
        raise ValueError("Feature IDs must be unique across modalities")

    metadata = read_metadata(input_dir / "sample_metadata.tsv", sample_order)
    if (metadata["train_test"] == "test").sum() != int(config["n_test_samples"]):
        raise ValueError("The saved test-sample count differs from config.tsv")

    frequency = float(config["min_feature_frequency"])
    thresholds = {
        "min_sample_count": int(config["min_sample_count"]),
        "min_feature_count": int(config["min_feature_count"]),
        "min_feature_frequency": 100 * frequency,
    }
    filtered = filter_two_pass(tables, **thresholds)

    summaries = []
    for modality, raw, table in zip(modalities, tables, filtered):
        features = list(table.ids(axis="observation"))
        samples = list(table.ids(axis="sample"))
        summaries.append(
            {
                "modality": modality,
                "features_before": raw.shape[0],
                "features_after": table.shape[0],
                "samples_before": raw.shape[1],
                "samples_after": table.shape[1],
                "r_frequency_proportion": frequency,
                "gemelli_frequency_percent": 100 * frequency,
            }
        )
        write_ids(features, output / f"gemelli_retained_features_{modality}.tsv", "feature_id")
        write_ids(samples, output / f"gemelli_retained_samples_{modality}.tsv", "sample_id")

        rclr = matrix_rclr(table.matrix_data.toarray().T).T
        pd.DataFrame(rclr, index=features, columns=samples).rename_axis(
            "feature_id"
        ).to_csv(output / f"gemelli_rclr_{modality}.tsv", sep="\t", na_rep="NA")

    filter_summary = pd.DataFrame(summaries)
    filter_summary.to_csv(output / "gemelli_filter_summary.tsv", sep="\t", index=False)
    pd.DataFrame([config]).to_csv(output / "gemelli_config_used.tsv", sep="\t", index=False)

    np.random.seed(int(config["seed"]))
    ordination, distance, cv = joint_rpca(
        [table.copy() for table in tables],
        sample_metadata=metadata,
        train_test_column="train_test",
        n_components=int(config["n_components"]),
        rclr_transform_tables=True,
        max_iterations=int(config["max_iterations"]),
        **thresholds,
    )

    ordination.samples.rename_axis("sample_id").to_csv(
        output / "gemelli_sample_scores.tsv", sep="\t"
    )
    ordination.features.rename_axis("feature_id").to_csv(
        output / "gemelli_feature_loadings.tsv", sep="\t"
    )
    pd.DataFrame(
        {
            "component": ordination.proportion_explained.index,
            "percent": 100 * ordination.proportion_explained.to_numpy(),
        }
    ).to_csv(output / "gemelli_percent_variance.tsv", sep="\t", index=False)
    pd.DataFrame(
        {"component": ordination.eigvals.index, "value": ordination.eigvals.to_numpy()}
    ).to_csv(output / "gemelli_singular_values.tsv", sep="\t", index=False)
    distance.to_data_frame().rename_axis("sample_id").to_csv(
        output / "gemelli_distance_all_samples.tsv", sep="\t"
    )
    cv.assign(iteration=np.arange(1, len(cv) + 1)).to_csv(
        output / "gemelli_cv_error.tsv", sep="\t", index=False
    )

    packages = ["gemelli", "numpy", "pandas", "scikit-bio", "biom-format"]
    pd.DataFrame(
        {
            "package": ["python", *packages, "gemelli-commit"],
            "version": [sys.version.split()[0], *(version(x) for x in packages), installed_commit("gemelli")],
        }
    ).to_csv(output / "gemelli_versions.tsv", sep="\t", index=False)

    print("\nGemelli run completed successfully.")
    print(filter_summary.to_string(index=False))
    print("Results:", output)


if __name__ == "__main__":
    main()
