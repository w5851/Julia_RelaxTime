from __future__ import annotations

import subprocess
import sys
from pathlib import Path

import pytest

from scripts.pnjl import plot_phase_diagram as plotter


ROOT = Path(__file__).resolve().parents[3]
PLOTTER = ROOT / "scripts" / "pnjl" / "plot_phase_diagram.py"


def run(*arguments: str) -> subprocess.CompletedProcess[str]:
    return subprocess.run(
        [sys.executable, str(PLOTTER), *arguments],
        cwd=ROOT,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
    )


@pytest.mark.parametrize(
    "arguments, expected",
    [
        (("--review-c2", "--format", "pdf"), "does not accept --format"),
        (("--review-c2", "--xi", "0.3"), "does not accept --xi"),
        (("--review-c2", "--dpi", "600"), "does not accept --dpi"),
        (("--review-c2", "--type", "combined"), "does not accept --type"),
        (("--review-c2", "--phase-reference-layer", "strict"), "does not accept --phase-reference-layer"),
        (("--review-c2", "--no-spinodal"), "does not accept --no-spinodal"),
        (("--review-c2",), "requires a fresh --output-dir"),
        (("--review-c2", "--results-dir", "review"), "requires a fresh --output-dir"),
    ],
)
def test_review_mode_rejects_quick_plot_flags(arguments, expected, monkeypatch, capsys):
    monkeypatch.setattr(sys, "argv", [str(PLOTTER), *arguments])
    with pytest.raises(SystemExit) as error:
        plotter.main()
    assert error.value.code == 2
    assert expected in capsys.readouterr().err


@pytest.mark.parametrize("historical", [False, True])
def test_review_output_routes(tmp_path, monkeypatch, historical):
    output = tmp_path / "figure"
    results = tmp_path / "review"
    argv = [str(PLOTTER), "--review-c2", "--output-dir", str(output)]
    if historical:
        argv.extend(["--results-dir", str(results)])
    calls = []
    monkeypatch.setattr(sys, "argv", argv)
    monkeypatch.setattr(plotter, "render_c2_review_figure", lambda **kw: calls.append(kw))
    plotter.main()
    (call,) = calls
    assert call["output_dir"] == output.resolve()
    assert call["results_dir"] == (results.resolve() if historical else None)


def test_quick_plot_keeps_its_default_output_directory() -> None:
    """The review mode must not move the quick-plot default output directory."""
    completed = run("--help")
    assert completed.returncode == 0
    assert "data/outputs/figures/pnjl" in completed.stdout
