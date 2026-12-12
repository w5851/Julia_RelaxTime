"""Promote a reviewed kappa/lambda candidate into a versioned baseline.

The candidate comes from
`scripts/dev/export_kappa_lambda_thermal_weighted_baseline.jl`; this step only
copies it into `tests/baselines/relaxtime/` and records provenance metadata.
"""

import argparse
import datetime
import hashlib
import json
import socket
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
BASELINE_DIR = REPO / "tests" / "baselines" / "relaxtime"

SOURCE_FILES = (
    "src/relaxtime/AverageScatteringRate.jl",
    "src/relaxtime/InvariantMassRates.jl",
    "src/relaxtime/StaticLoopTable.jl",
    "src/relaxtime/RelaxationTime.jl",
    "src/models/workflow_apps/TransportWorkflow.jl",
    "config/physics/default.toml",
    "Manifest.toml",
)

EXPECTED_HEADER = ["record_id", "T_MeV", "muB_MeV", "field", "expected", "refined"]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("version", help="target version, for example v1")
    parser.add_argument("--reason", required=True, help="why the numeric commitment changed")
    parser.add_argument("--supersedes", default="baseline_kappa_lambda_thermal_weighted_v3.csv")
    parser.add_argument("--host", default=socket.gethostname())
    args = parser.parse_args(argv)

    candidate: Path = args.candidate
    if not candidate.is_file():
        parser.error(f"candidate not found: {candidate}")
    lines = candidate.read_text(encoding="utf-8").splitlines()
    if lines[0].split(",") != EXPECTED_HEADER:
        parser.error(f"candidate header mismatch: {lines[0]}")
    rows = [line.split(",") for line in lines[1:] if line.strip()]
    if len(rows) != 14:
        parser.error(f"expected 14 rows, got {len(rows)}")
    record_ids = [row[0] for row in rows]
    if len(set(record_ids)) != len(record_ids):
        parser.error("duplicate record_id in candidate")
    for row in rows:
        for value in row[4:6]:
            if not value or value.lower() in {"nan", "inf", "-inf"}:
                parser.error(f"non-finite value in record {row[0]}")

    previous = json.loads((BASELINE_DIR / "baseline_kappa_lambda_thermal_weighted_v3.json").read_text(encoding="utf-8"))
    commit = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    julia_version = subprocess.run(["julia", "--version"], capture_output=True, text=True).stdout.strip().replace("julia version ", "")

    target_csv = BASELINE_DIR / f"baseline_kappa_lambda_invariant_mass_{args.version}.csv"
    target_json = BASELINE_DIR / f"baseline_kappa_lambda_invariant_mass_{args.version}.json"
    target_csv.write_text(candidate.read_text(encoding="utf-8"), encoding="utf-8", newline="\n")
    record = {
        "schema_version": previous.get("schema_version", 1),
        "purpose": "internal kappa/lambda regression after invariant-mass continuous thermal-rate upgrade; not external validation",
        "date": datetime.date.today().isoformat(),
        "julia_version": julia_version or previous.get("julia_version"),
        "host": args.host,
        "threads": 1,
        "source_commit": commit[:40],
        "legacy_target": previous.get("legacy_target"),
        "legacy_target_sha256": previous.get("legacy_target_sha256"),
        "baseline_sha256": sha256(target_csv),
        "source_files": {rel: sha256(REPO / rel) for rel in SOURCE_FILES},
        "configurations": {
            "candidate": {
                "algorithm": "invariant_mass",
                "p_nodes": 48,
                "angle_nodes": 36,
                "phi_nodes": 36,
                "n_sigma_points": 48,
                "sampling_rtol": 6e-5,
                "sampling_atol": 1e-12,
            },
            "refined": {
                "algorithm": "invariant_mass",
                "p_nodes": 72,
                "angle_nodes": 40,
                "phi_nodes": 48,
                "n_sigma_points": 64,
                "sampling_rtol": 1.5e-5,
                "sampling_atol": 1e-13,
            },
            "common": previous.get("configurations", {}).get("common"),
        },
        "scope": previous.get("scope"),
        "regression_rtol": previous.get("regression_rtol", 1e-6),
        "regression_atol": previous.get("regression_atol", 1e-8),
        "refinement_relative_limit": previous.get("refinement_relative_limit", 1e-3),
        "supersedes": args.supersedes,
        "numeric_commitment_change": args.reason,
        "reproduction": (
            "Run scripts/dev/export_kappa_lambda_thermal_weighted_baseline.jl to a fresh path on the "
            "recorded julia_version and candidate/refined configurations, review the point-by-point "
            "difference against the superseded baseline, then promote with "
            "scripts/dev/promote_kappa_lambda_thermal_weighted_baseline.py."
        ),
    }
    target_json.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    print(f"  promoted {target_csv.relative_to(REPO)}")
    print(f"  metadata {target_json.relative_to(REPO)}  sha256={record['baseline_sha256'][:16]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
