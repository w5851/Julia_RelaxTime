"""Promote a reviewed twelve-point transport candidate into a versioned baseline.

The candidate comes from
`scripts/dev/export_phase_guided_twelve_point_baseline.jl`; this step records it
with the provenance the regression reads back (`baseline_sha256`,
`profile_sha256`) plus what produced it.
"""

import argparse
import hashlib
import json
import socket
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
BASELINE_DIR = REPO / "tests" / "baselines" / "relaxtime"
DEFAULT_PROFILE = REPO / "config" / "models" / "pnjl" / "transport_sampling" / "invariant_mass_v1.toml"
REFERENCE_PROFILE = REPO / "config" / "models" / "pnjl" / "transport_sampling" / "invariant_mass_reference_v1.toml"

SOURCE_FILES = (
    "src/relaxtime/AverageScatteringRate.jl",
    "src/relaxtime/InvariantMassRates.jl",
    "src/relaxtime/StaticLoopTable.jl",
    "src/relaxtime/RelaxationTime.jl",
    "src/models/workflow_apps/TransportWorkflow.jl",
    "src/models/workflow_apps/TransportSamplingProfiles.jl",
    "config/physics/default.toml",
    "Manifest.toml",
)

OBSERVABLES = {"tau_u", "tau_d", "tau_s", "tau_ubar", "tau_dbar", "tau_sbar",
               "eta_over_s", "zeta_over_s", "sigma_over_T"}
EXPECTED_HEADER = ["point_id", "T_MeV", "muB_MeV", "xi", "observable",
                   "candidate", "reference", "qualified_candidate"]


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("candidate", type=Path)
    parser.add_argument("version", help="target version, for example v1")
    parser.add_argument("--reason", required=True, help="why the numeric commitment changed")
    parser.add_argument("--supersedes", default="baseline_thermal_weighted_transport_v4.csv")
    parser.add_argument("--host", default=socket.gethostname())
    args = parser.parse_args(argv)

    candidate: Path = args.candidate
    if not candidate.is_file():
        parser.error(f"candidate not found: {candidate}")
    lines = candidate.read_text(encoding="utf-8").splitlines()
    if lines[0].split(",") != EXPECTED_HEADER:
        parser.error(f"candidate header mismatch: {lines[0]}")
    rows = [line.split(",") for line in lines[1:] if line.strip()]
    if len(rows) != 108:
        parser.error(f"expected 108 rows (12 points x 9 observables), got {len(rows)}")
    keys = [(r[0], r[4]) for r in rows]
    if len(set(keys)) != 108:
        parser.error("duplicate (point_id, observable) row in candidate")
    for r in rows:
        if r[4] not in OBSERVABLES:
            parser.error(f"unexpected observable: {r[4]}")
        for v in r[5:8]:
            fv = float(v)
            if not (fv > 0):
                parser.error(f"non-positive value in row {r[0]}/{r[4]}")

    target_csv = BASELINE_DIR / f"baseline_invariant_mass_transport_{args.version}.csv"
    target_json = BASELINE_DIR / f"baseline_invariant_mass_transport_{args.version}.json"
    commit = subprocess.run(["git", "-C", str(REPO), "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip()
    julia_version = subprocess.run(["julia", "--version"], capture_output=True, text=True).stdout.strip().replace("julia version ", "")

    target_csv.write_text(candidate.read_text(encoding="utf-8"), encoding="utf-8", newline="\n")
    record = {
        "schema_version": 1,
        "purpose": "stable-background production entrypoint regression on invariant_mass_v1 with tightened companion reference",
        "profile_sha256": sha256(DEFAULT_PROFILE),
        "reference_profile": "config/models/pnjl/transport_sampling/invariant_mass_reference_v1.toml",
        "reference_profile_sha256": sha256(REFERENCE_PROFILE),
        "qualification_status": "verified_against_tightened_invariant_mass_reference_and_v4_reference",
        "numeric_commitment_change": args.reason,
        "supersedes": args.supersedes,
        "regenerated_by": "scripts/dev/export_phase_guided_twelve_point_baseline.jl",
        "host": args.host,
        "julia_version": julia_version,
        "threads": 1,
        "source_commit": commit[:40],
        "source_files": {rel: sha256(REPO / rel) for rel in SOURCE_FILES},
        "configurations": {
            "candidate": {"profile": "invariant_mass_v1", "profile_sha256": sha256(DEFAULT_PROFILE)},
            "reference": {
                "profile": "invariant_mass_reference_v1",
                "profile_sha256": sha256(REFERENCE_PROFILE),
                "scope": "tighter background, A, tau, t_nodes, terminal quadrature and rtol=1.5e-5",
            },
        },
        "points": 12,
        "comparisons": 108,
        "regression_rtol": 1e-6,
        "regression_atol": 1e-8,
        "independent_relative_target": 0.01,
        "baseline_semantics": "production_entrypoint",
        "baseline_sha256": sha256(target_csv),
    }
    target_json.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n", encoding="utf-8", newline="\n")
    print(f"  promoted {target_csv.relative_to(REPO)}")
    print(f"  metadata {target_json.relative_to(REPO)}  sha256={record['baseline_sha256'][:16]}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
