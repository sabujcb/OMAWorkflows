#!/usr/bin/env python3
"""Minimal preflight check for the Gemelli validation environment."""

from __future__ import annotations

import argparse
import csv
import hashlib
import importlib
import importlib.metadata
import inspect
import sys
from pathlib import Path


PACKAGES = {
    "gemelli": "gemelli",
    "biom-format": "biom",
    "numpy": "numpy",
    "pandas": "pandas",
    "scikit-bio": "skbio",
    "scipy": "scipy",
}


def checksum(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def check_inputs(project_dir: Path) -> None:
    """Check the files exported by script 01 without duplicating its logic."""

    with (project_dir / "config.tsv").open(encoding="utf-8", newline="") as file:
        rows = list(csv.DictReader(file, delimiter="\t"))
    if len(rows) != 1 or not rows[0].get("run_label"):
        raise ValueError("config.tsv must contain one row with a run_label")

    input_dir = project_dir / "input" / rows[0]["run_label"]
    manifest = input_dir / "input_manifest.tsv"
    with manifest.open(encoding="utf-8", newline="") as file:
        entries = list(csv.DictReader(file, delimiter="\t"))
    if not entries or set(entries[0]) != {"file", "sha256"}:
        raise ValueError("input_manifest.tsv must contain file and sha256 columns")

    for entry in entries:
        path = input_dir / entry["file"]
        if not path.is_file() or checksum(path) != entry["sha256"]:
            raise ValueError(f"Missing or changed R-exported input: {path}")
    print(f"OK: verified {len(entries)} R-exported inputs")


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--project-dir", type=Path)
    args = parser.parse_args()

    print("Python:", sys.version.split()[0], "at", sys.executable)
    modules: dict[str, object] = {}
    problems: list[str] = []
    for distribution, module_name in PACKAGES.items():
        try:
            modules[module_name] = importlib.import_module(module_name)
            version = importlib.metadata.version(distribution)
            print(f"OK: {distribution} {version}")
        except (ImportError, importlib.metadata.PackageNotFoundError) as exc:
            problems.append(f"{distribution}: {exc}")

    if "gemelli" in modules:
        from gemelli.rpca import joint_rpca, rpca_table_processing

        required = {
            joint_rpca: {
                "sample_metadata",
                "train_test_column",
                "min_sample_count",
                "min_feature_count",
                "min_feature_frequency",
            },
            rpca_table_processing: {
                "min_sample_count",
                "min_feature_count",
                "min_feature_frequency",
            },
        }
        for function, names in required.items():
            missing = names - set(inspect.signature(function).parameters)
            if missing:
                problems.append(
                    f"{function.__name__} is missing: {', '.join(sorted(missing))}"
                )

    if args.project_dir:
        try:
            check_inputs(args.project_dir.expanduser().resolve())
        except (OSError, ValueError) as exc:
            problems.append(str(exc))

    if problems:
        print("\nPreflight failed:", *(f"\n- {item}" for item in problems))
        return 1
    print("\nEnvironment and input check passed.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
