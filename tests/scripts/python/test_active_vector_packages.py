"""Regression guard for every vector package the repository currently claims as active.

The formal two-tier architecture delivers manuscript figures as `vector_delivery`
packages.  CI otherwise never touches the delivered artifacts themselves, so a
stray edit to a manifest, a lost PDF or a dangling AUTHOR review pin would only
surface when someone reruns the manual validator.  This test pins the active set
through the same entrypoint the SOP uses.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

from scripts.plotting.plot_manifest import sha256_file
from scripts.plotting.validate_plot_artifact import PROJECT_ROOT, validate_manifest

POINTER = PROJECT_ROOT / "docs/analysis/relaxtime/phase_guided_transport/publication_clean_current.json"


def _selected_packages(pointer: dict) -> list[dict]:
    figures = pointer["current_manuscript_figures"]
    return [figures, *figures.get("additional_packages", []),
            *pointer.get("independent_active_vector_packages", [])]


def _manifest_path(package: dict) -> Path:
    return PROJECT_ROOT / package["figure_root"] / "plot_manifest.json"


def test_pointer_declares_a_two_tier_formal_layer() -> None:
    pointer = json.loads(POINTER.read_text(encoding="utf-8"))

    assert pointer["status"] == "author_accepted_formal_layer"
    assert pointer["layer_architecture"]["publication_clean_layer_status"] == "abolished"
    assert pointer["current_numerical_layer"]["relative_velocity_convention"] == "medium_moller"
    assert pointer["current_numerical_layer"]["raw_manuscript_eligible"] is True
    # The retired cm layer must stay traceable instead of silently disappearing.
    assert pointer["retired_publication_clean_layers"]["v15_cm_layer"]["recoverable_from_git_commit"]


def test_active_vector_packages_resolve() -> None:
    pointer = json.loads(POINTER.read_text(encoding="utf-8"))
    selected = _selected_packages(pointer)
    assert len(selected) == 6
    for package in selected:
        manifest = _manifest_path(package)
        assert manifest.is_file(), f"missing active vector manifest: {manifest}"
        if digest := package.get("plot_manifest_sha256"):
            assert sha256_file(manifest) == digest, manifest

    analysis = PROJECT_ROOT / pointer["current_manuscript_figures"]["analysis_package"]
    assert (analysis / "figure_production_snapshot.md").is_file(), analysis


def test_formal_numerical_payload_matches_pinned_inventory() -> None:
    pointer = json.loads(POINTER.read_text(encoding="utf-8"))
    numerical = pointer["current_numerical_layer"]
    root = PROJECT_ROOT / numerical["root"]
    manifest = PROJECT_ROOT / numerical["numerical_manifest"]
    promotion = PROJECT_ROOT / numerical["promotion_record"]
    assert sha256_file(manifest) == numerical["numerical_manifest_sha256"]
    assert sha256_file(promotion) == numerical["promotion_record_sha256"]
    inventory = json.loads(manifest.read_text(encoding="utf-8"))["files"]
    assert inventory
    drifted = [name for name, digest in inventory.items()
               if not (root / name).is_file() or sha256_file(root / name) != digest]
    assert not drifted, f"frozen numerical payload changed: {drifted}"


def _untracked_output_paths(manifest: Path) -> set[str]:
    """Deliverable PDFs live outside version control, so a clean checkout lacks them.

    They are regenerable from the manifest contract, and CI only checks out the
    repository.  Validation therefore reports them as ``outputs[n] missing file``
    on a fresh clone; those specific findings are expected there and are only an
    error when the file exists in the working tree but has drifted.
    """

    record = json.loads(manifest.read_text(encoding="utf-8"))
    if record.get("schema_version") == "plot_manifest_bundle_v1":
        records = [item["record"] for item in record["figures"]]
    else:
        records = [record]
    tracked = subprocess.run(["git", "ls-files", "--", "data/outputs"], cwd=PROJECT_ROOT,
                             check=True, capture_output=True, text=True)
    tracked_set = set(tracked.stdout.splitlines())
    missing: set[str] = set()
    for item in records:
        for output in item.get("outputs", []):
            path = str(output.get("path", "")).replace("\\", "/")
            if (output.get("format") == "pdf" and path and path not in tracked_set
                    and not (PROJECT_ROOT / path).is_file()):
                missing.add(path)
    return missing


def _absent_host_paths(manifest: Path) -> set[str]:
    """Font provenance records absolute host paths such as ``C:\\Windows\\Fonts\\times.ttf``.

    A Linux runner cannot verify those bytes, so the corresponding findings are
    expected there and remain errors only on the host that produced the package.
    """
    record = json.loads(manifest.read_text(encoding="utf-8"))
    if record.get("schema_version") == "plot_manifest_bundle_v1":
        records = [item["record"] for item in record["figures"]]
    else:
        records = [record]
    absent: set[str] = set()
    for item in records:
        rendering = item.get("rendering") or {}
        candidates = [rendering.get("font") or {}]
        candidates.extend((rendering.get("quality") or {}).get("actual_fonts") or [])
        for candidate in candidates:
            path = candidate.get("path")
            if isinstance(path, str) and path and not Path(path).is_file():
                absent.add(path)
    return absent


def test_every_active_vector_package_validates() -> None:
    """Run the artifact validator over the whole active set with no unexpected errors."""
    failures = []
    pointer = json.loads(POINTER.read_text(encoding="utf-8"))
    for package in _selected_packages(pointer):
        manifest = _manifest_path(package)
        skipped = _untracked_output_paths(manifest) | _absent_host_paths(manifest)
        errors = [error for error in validate_manifest(manifest)
                  if not any(path in error for path in skipped)]
        if errors:
            failures.append((manifest.parent.name, errors))

    assert not failures, "\n".join(f"{name}: {errs}" for name, errs in failures)


def test_formal_layer_records_match_delivered_manifests() -> None:
    """`promotion.json` and the pointer must agree with the manifests on disk."""
    import hashlib

    pointer = json.loads(POINTER.read_text(encoding="utf-8"))
    promotion = json.loads(
        (PROJECT_ROOT / pointer["current_numerical_layer"]["promotion_record"]).read_text(encoding="utf-8")
    )

    def sha256(path: Path) -> str:
        return hashlib.sha256(path.read_bytes()).hexdigest()

    recorded = {item["plot_manifest"]: item["plot_manifest_sha256"] for item in promotion["manuscript_figure_layer"]}
    for rel, digest in recorded.items():
        assert sha256(PROJECT_ROOT / rel) == digest, f"promotion.json hash drifted for {rel}"

    assert sha256(PROJECT_ROOT / pointer["current_numerical_layer"]["promotion_record"]) == pointer[
        "current_numerical_layer"
    ]["promotion_record_sha256"]
