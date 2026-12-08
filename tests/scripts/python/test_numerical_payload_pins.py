"""Frozen numerical payload pins for the retained result packages.

The figure packages pin their *direct* inputs, but a numerical manifest pins a
whole directory of result files.  Nothing else in CI reads those inventories, so
a data file can drift away from the digest recorded for it without any test
turning red.

Scope is deliberately narrow:

* Only the data files a manifest declares are verified.  The manifest's own
  bytes are an index and may drift; comparing them would re-create the cascade
  that the plot_meta migration removed.
* The paper-side selection (``publication_clean_current.json``, ``promotion.json``)
  is never read.  The calculation repository must know whether its own frozen
  payload is intact without knowing which figures a manuscript currently uses.
"""

from __future__ import annotations

import json
from pathlib import Path, PurePosixPath
import re

from scripts.plotting.plot_manifest import PROJECT_ROOT, sha256_file

MANIFEST_NAME = "numerical_manifest.json"
DISCOVERY_ROOT = PROJECT_ROOT / "data/outputs/results"

# Formal frozen-data inventories.  Listing them explicitly is an internal
# contract of this repository: discovery alone cannot notice a deleted manifest.
FORMAL_MANIFESTS = (
    "data/outputs/results/relaxtime/transport/ward_moller/"
    "ward_moller_sphere_20261121_v1/numerical_manifest.json",
    "data/outputs/results/relaxtime/transport/mott_threshold/"
    "ward_moller_manuscript_20261121_v1/numerical_manifest.json",
)

_SHA256 = re.compile(r"[0-9a-f]{64}")


def manifest_problems(path: Path) -> list[str]:
    """Return every reason ``path`` cannot vouch for the payload it declares."""
    try:
        payload = json.loads(Path(path).read_text(encoding="utf-8-sig"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        return [f"{path}: cannot read manifest: {exc}"]
    if not isinstance(payload, dict):
        return [f"{path}: manifest root must be a JSON object"]
    files = payload.get("files")
    if not isinstance(files, dict) or not files:
        return [f"{path}: 'files' must be a non-empty object"]

    base = Path(path).parent.resolve()
    problems: list[str] = []
    for name, digest in sorted(files.items()):
        if not isinstance(digest, str) or not _SHA256.fullmatch(digest.lower()):
            problems.append(f"{path}: {name}: sha256 must be a 64-character hex digest")
            continue
        relative = PurePosixPath(str(name).replace("\\", "/"))
        if relative.is_absolute() or ".." in relative.parts:
            problems.append(f"{path}: {name}: path must stay inside the manifest directory")
            continue
        target = (base / relative).resolve()
        if not target.is_relative_to(base):
            problems.append(f"{path}: {name}: path escapes the manifest directory")
            continue
        if not target.is_file():
            problems.append(f"{path}: {name}: declared file is missing")
            continue
        if sha256_file(target) != digest.lower():
            problems.append(f"{path}: {name}: sha256 mismatch")
    return problems


def test_formal_numerical_manifests_are_present() -> None:
    missing = [rel for rel in FORMAL_MANIFESTS if not (PROJECT_ROOT / rel).is_file()]
    assert not missing, "formal numerical manifest disappeared: " + ", ".join(missing)


def test_frozen_numerical_payloads_match_their_inventories() -> None:
    manifests = sorted(DISCOVERY_ROOT.rglob(MANIFEST_NAME))
    assert manifests, f"no {MANIFEST_NAME} found under {DISCOVERY_ROOT}"
    problems = [problem for manifest in manifests for problem in manifest_problems(manifest)]
    assert not problems, "frozen numerical payload drifted:\n" + "\n".join(problems)


def test_manifest_problems_cover_every_failure_mode(tmp_path: Path) -> None:
    package = tmp_path / "package"
    package.mkdir()
    data = package / "grid.csv"
    data.write_text("a,b\n1,2\n", encoding="utf-8")
    digest = sha256_file(data)
    manifest = package / MANIFEST_NAME

    def problems(payload: str) -> list[str]:
        manifest.write_text(payload, encoding="utf-8")
        return manifest_problems(manifest)

    assert problems(json.dumps({"files": {"grid.csv": digest}})) == []
    # Unrelated metadata may drift; only the declared files are pinned.
    assert problems(json.dumps({"files": {"grid.csv": digest}, "note": "edited"})) == []
    assert problems("{not json")
    assert problems("[]")
    assert problems("{}")
    assert problems('{"files": {}}')
    assert problems('{"files": ["grid.csv"]}')
    assert problems(json.dumps({"files": {"grid.csv": "0" * 64}}))
    assert problems(json.dumps({"files": {"absent.csv": digest}}))
    assert problems(json.dumps({"files": {"../escape.csv": digest}}))
    assert problems(json.dumps({"files": {"grid.csv": "not-a-digest"}}))
