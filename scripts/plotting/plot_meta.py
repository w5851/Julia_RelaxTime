"""Export and validate one manuscript figure and its compact provenance."""

from __future__ import annotations

import json
import math
from pathlib import Path
import re
import subprocess
from tempfile import TemporaryDirectory
from typing import Any, Iterable

from scripts.plotting.plot_accessibility import validate_accessibility
from scripts.plotting.plot_manifest import PROJECT_ROOT, sha256_file
from scripts.plotting.plot_quality import export_figure, inspect_export
from scripts.plotting.plot_style import PlotProfile


SCHEMA = "plot_meta_v3"
MAX_META_BYTES = 10_000
OUTPUTS = {"png": "fig.png", "pdf": "fig.pdf"}
CHECKS = {"glyph", "line", "ticks", "overlap", "contrast", "vector"}


def direct_input_records(paths: Iterable[Path], *, root: Path = PROJECT_ROOT) -> list[dict]:
    """Capture hashes before rendering, for the files actually read by the plot."""
    root = root.resolve()
    records = []
    for path in sorted({p.resolve() for p in paths}):
        if path.suffix.lower() not in {".csv", ".json"}:
            raise ValueError(f"direct plot input must be CSV or JSON: {path}")
        name = path.relative_to(root) if path.is_relative_to(root) else path
        records.append({"path": name.as_posix(), "sha256": sha256_file(path)})
    if not records:
        raise ValueError("direct_inputs must name at least one data file")
    return records


def resolve_direct_input(path: str, root: Path) -> Path:
    path = Path(path)
    if path.suffix.lower() not in {".csv", ".json"}:
        raise ValueError(f"direct plot input must be CSV or JSON: {path}")
    if path.is_absolute():
        return path.resolve()
    target = (root / path).resolve()
    if not target.is_relative_to(root.resolve()):
        raise ValueError(f"repository input escapes checkout: {path}")
    return target


def _git_identity(root: Path) -> tuple[str, bool]:
    def git(*args: str) -> str:
        return subprocess.check_output(["git", "-C", str(root), *args], text=True, encoding="utf-8").strip()

    commit = git("rev-parse", "HEAD")
    # A manuscript sync or edit to documentation should not make renderer code dirty.
    return commit, bool(git("status", "--porcelain", "--", "scripts", "src", "config",
                            "Project.toml", "Manifest.toml", "requirements.txt"))


def _vector_pass(pdf: dict) -> bool:
    return (pdf["page_count"] == 1 and pdf["fonts_embedded"]
            and pdf["raster_image_count"] == 0 and pdf["type3_font_count"] == 0)


def _quality_summary(measured: dict, exports: dict, profile: PlotProfile,
                     accessibility: dict) -> dict:
    errors = validate_accessibility(accessibility)
    if errors:
        raise ValueError("; ".join(errors))
    policy = profile.data["quality"]
    glyph = float(measured["minimum_capital_numeral_height_mm"])
    line = float(measured["minimum_curve_linewidth_pt"])
    marker = measured["minimum_landmark_diameter_mm"]
    marker = None if marker is None else float(marker)
    ticks = measured["tick_axes"]
    overlap = {"clipped_text": len(measured["clipped_text"]),
               "text_pairs": len(measured["text_overlap_pairs"]),
               "legend_pairs": measured["legend_pair_overlap_count"],
               "legend_curves": measured["legend_curve_overlap_count"],
               "legend_landmarks": measured["legend_landmark_overlap_count"],
               "legend_overflows": measured["legend_in_axes_overflow_count"]}
    pdf, png = exports["pdf"], exports["png"]
    width, height = measured["figure_size_inches"]
    if (width > policy["max_width_inches"] or min(png["actual_dpi"]) < 599
            or any(abs(actual - expected) > 0.005 for export in (pdf, png)
                   for actual, expected in zip(export["physical_size_inches"], (width, height)))):
        raise ValueError("export must keep the measured size and a 600 dpi PNG")
    contrast = min(min(item["contrasts"]) for item in accessibility["parameters"])
    return {
        "glyph": {"pass": glyph >= policy["min_capital_numeral_height_mm"], "min_height_mm": glyph},
        "line": {"pass": (line >= policy["min_curve_linewidth_pt"]
                          and (marker is None or marker >= policy["min_landmark_diameter_mm"])),
                 "min_width_pt": line, "min_landmark_mm": marker},
        "ticks": {"pass": bool(ticks) and not measured["tick_label_crowding_pairs"]
                  and all(t["inward"] and t["both_sides"] and t["major_count"] and t["minor_count"] for t in ticks),
                  "crowded_pairs": len(measured["tick_label_crowding_pairs"]),
                  "min_major": min((t["major_count"] for t in ticks), default=0),
                  "min_minor": min((t["minor_count"] for t in ticks), default=0)},
        "overlap": {"pass": not any(overlap.values()), **overlap},
        "contrast": {"pass": True, "min_ratio": contrast},
        "vector": {"pass": _vector_pass(pdf), **{key: pdf[key] for key in
                   ("page_count", "font_count", "fonts_embedded", "raster_image_count", "type3_font_count")}},
        "size_inches": [width, height],
    }


def _check_meta(record: dict, folder: Path, root: Path, *, inspect: bool) -> None:
    if record.get("schema_version") != SCHEMA:
        raise ValueError(f"schema_version must be {SCHEMA}")
    for key in ("figure_id", "prescription_id"):
        if not isinstance(record.get(key), str) or not record[key].strip():
            raise ValueError(f"{key} must be a non-empty string")
    if not re.fullmatch(r"[0-9a-f]{40}", str(record.get("code_commit", ""))):
        raise ValueError("code_commit must be a full Git SHA")
    if type(record.get("code_dirty")) is not bool:
        raise ValueError("code_dirty must be a boolean")
    summary = record.get("quality_summary", {})
    for key in sorted(CHECKS):
        if summary.get(key, {}).get("pass") is not True:
            raise ValueError(f"figure quality failed: {key}")
    width, height = summary["size_inches"]
    if not all(isinstance(x, (int, float)) and math.isfinite(x) and x > 0 for x in (width, height)):
        raise ValueError("size_inches must contain two finite positive dimensions")
    if not (summary["glyph"]["min_height_mm"] >= 2 and summary["line"]["min_width_pt"] >= 0.5
            and summary["contrast"]["min_ratio"] >= 3 and _vector_pass(summary["vector"])):
        raise ValueError("reported quality measurements do not meet the figure contract")

    inputs = record.get("direct_inputs")
    if not isinstance(inputs, list) or not inputs:
        raise ValueError("direct_inputs must be a non-empty list")
    seen = set()
    for item in inputs:
        path = resolve_direct_input(item["path"], root)
        if path in seen:
            raise ValueError(f"duplicate direct input: {path}")
        seen.add(path)
        if sha256_file(path) != item["sha256"]:
            raise ValueError(f"direct input SHA-256 mismatch: {item['path']}")

    outputs = record["outputs"]
    if not isinstance(outputs, dict) or set(outputs) != set(OUTPUTS):
        raise ValueError("outputs must contain exactly png and pdf records")
    for kind, expected in OUTPUTS.items():
        item = outputs[kind]
        if item["path"] != expected:
            raise ValueError(f"{kind} output must be named {expected}")
        path = folder / expected
        if sha256_file(path) != item["sha256"]:
            raise ValueError(f"output SHA-256 mismatch: {expected}")
        if inspect:
            inspection = inspect_export(path)
            if any(abs(actual - intended) > 0.005 for actual, intended in
                   zip(inspection["physical_size_inches"], (width, height))):
                raise ValueError(f"physical size changed: {expected}")
            if kind == "png" and min(inspection["actual_dpi"]) < 599:
                raise ValueError("preview must be 600 dpi")
            if kind == "pdf" and (not _vector_pass(inspection)
                                  or any(inspection[k] != summary["vector"][k] for k in summary["vector"] if k != "pass")):
                raise ValueError("PDF must match the inspected single-page vector output with embedded non-Type-3 fonts")


def validate_plot_meta(record: dict, *, folder: Path, root: Path = PROJECT_ROOT) -> list[str]:
    """Verify the recorded bytes and inspect the actual exports again."""
    try:
        _check_meta(record, folder, root, inspect=True)
    except (AttributeError, KeyError, OSError, RuntimeError, TypeError, ValueError) as exc:
        return [str(exc)]
    return []


def deliver_figure(figure: Any, out: Path, profile: PlotProfile, *, figure_id: str,
                   prescription_id: str, direct_inputs: list[dict], accessibility: dict,
                   root: Path = PROJECT_ROOT) -> Path:
    """Write PNG/PDF from one figure; publish only after all checks pass."""
    if profile.dpi != 600 or profile.data["quality"].get("contract") != "final_size_v2":
        raise ValueError("manuscript figures require the 600 dpi APS style")
    out = out.resolve()
    if out.exists():
        raise FileExistsError(f"Choose a fresh single-figure directory: {out}")
    commit, dirty = _git_identity(root)
    out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=out.parent, prefix=".plot-") as stage:
        folder = Path(stage) / "figure"
        outputs, measured = export_figure(figure, folder / "fig", profile, formats=("png", "pdf"))
        quality = _quality_summary(measured, {r["format"]: r["inspection"] for r in outputs},
                                   profile, accessibility)
        bad = {key: value for key, value in quality.items() if isinstance(value, dict) and not value["pass"]}
        if bad:
            raise ValueError(f"{figure_id}: failed quality checks: {bad}")
        record = {"schema_version": SCHEMA, "figure_id": figure_id, "code_commit": commit, "code_dirty": dirty,
                  "prescription_id": prescription_id, "direct_inputs": direct_inputs,
                  "outputs": {r["format"]: {"path": OUTPUTS[r["format"]], "sha256": r["sha256"]} for r in outputs},
                  "quality_summary": quality}
        _check_meta(record, folder, root, inspect=False)  # export_figure already inspected the files
        payload = (json.dumps(record, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")
        if len(payload) >= MAX_META_BYTES:
            raise ValueError(f"plot_meta.json must be smaller than {MAX_META_BYTES} bytes")
        (folder / "plot_meta.json").write_bytes(payload)
        if out.exists():
            raise FileExistsError(f"Choose a fresh single-figure directory: {out}")
        folder.rename(out)
    return out / "plot_meta.json"
