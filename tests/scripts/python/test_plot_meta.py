import json
import os
from pathlib import Path
import shutil
import subprocess
import sys

import pytest
from matplotlib import font_manager

from scripts.plotting.validate_plot_artifact import PROJECT_ROOT, validate_manifest


def test_ward_fixed_temperature_single_step_uses_only_its_own_grid(tmp_path):
    missing = [name for name in ("pdfinfo", "pdffonts", "pdfimages") if not shutil.which(name)]
    try:
        font_manager.findfont("Times New Roman", fallback_to_default=False)
    except ValueError:
        missing.append("Times New Roman")
    if missing:
        reason = "Missing delivery dependencies: " + ", ".join(missing)
        if os.environ.get("JRT_REQUIRE_VECTOR_RENDER_DEPS") == "1":
            pytest.fail(reason)
        pytest.skip(reason)
    source = PROJECT_ROOT / "data/outputs/results/relaxtime/transport/ward_moller/ward_moller_sphere_20261121_v1"
    data = tmp_path / "inputs"
    data.mkdir()
    for name in ("mode_b_grid.csv", "numerical_manifest.json"):
        shutil.copyfile(source / name, data / name)
    output = tmp_path / "one-figure"
    subprocess.run([
        sys.executable, "scripts/analysis/relaxtime/plot_ward_moller_manuscript.py",
        "--kind", "fixed_T", "--results", str(data), "--out", str(output),
    ], cwd=PROJECT_ROOT, check=True)
    meta = output / "plot_meta.json"
    assert {p.name for p in output.iterdir()} == {"fig.pdf", "fig.png", "plot_meta.json"}
    assert meta.stat().st_size < 10_000
    record = json.loads(meta.read_bytes())
    assert [Path(row["path"]).name for row in record["direct_inputs"]] == ["mode_b_grid.csv"]
    assert validate_manifest(meta) == []
    (data / "numerical_manifest.json").write_text("{}", encoding="utf-8")
    assert validate_manifest(meta) == []
    with (data / "mode_b_grid.csv").open("ab") as handle:
        handle.write(b"\n")
    assert "direct input SHA-256 mismatch" in validate_manifest(meta)[0]
    shutil.copyfile(source / "mode_b_grid.csv", data / "mode_b_grid.csv")
    (output / "fig.pdf").write_bytes(b"tampered")
    assert validate_manifest(meta) == ["output SHA-256 mismatch: fig.pdf"]
