"""Verify the retained PNJL evidence independently of any archived checkout."""
import hashlib
import importlib.util
from pathlib import Path

import pytest

SCRIPT = Path(__file__).resolve().parents[3] / "scripts/analysis/pnjl/phase_artifacts.py"
SPEC = importlib.util.spec_from_file_location("phase_artifacts", SCRIPT)
artifacts = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(artifacts)


def test_phase_inputs_match_recorded_bytes():
    aliases = artifacts.aliases()
    assert aliases
    for target, (source, digest) in aliases.items():
        assert source not in aliases
        assert artifacts.phase_input(target) == source
        assert hashlib.sha256(source.read_bytes()).hexdigest() == digest


def test_restore_and_checksum_guard(tmp_path, monkeypatch):
    root = tmp_path / "input"
    root.mkdir()
    source = root / "primary.csv"
    source.write_bytes(b"data")
    target = root / "v1/table.csv"
    digest = hashlib.sha256(b"data").hexdigest()
    monkeypatch.setattr(artifacts, "ROOT", root)
    monkeypatch.setattr(artifacts, "aliases", lambda: {target: (source, digest)})
    output = tmp_path / "restored"
    artifacts.restore(output)
    assert (output / "v1/table.csv").read_bytes() == b"data"
    with pytest.raises(FileExistsError):
        artifacts.restore(output)
    source.write_bytes(b"changed")
    with pytest.raises(ValueError, match="SHA-256"):
        artifacts.phase_input(target)
    with pytest.raises(ValueError, match="SHA-256"):
        artifacts.restore(tmp_path / "broken")
    assert not (tmp_path / "broken").exists()
