#!/usr/bin/env python3
"""Archive the data and evidence for the graphics actually cited by one manuscript."""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import stat
import subprocess
import sys
from tempfile import NamedTemporaryFile, TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile


REPO_ROOT = Path(__file__).resolve().parents[2]
PAPER_ROOT = REPO_ROOT.parent / "paper" / "My_Paper"
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from scripts.plotting.plot_provenance import is_audit_json, resolve_artifact_path


SUMS = "SHA256SUMS.txt"
CHUNK = 1024 * 1024


def json_bytes(obj) -> bytes:
    return (json.dumps(obj, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode("utf-8")


def stream_hash(source, output=None) -> str:
    digest = hashlib.sha256()
    while block := source.read(CHUNK):
        digest.update(block)
        if output is not None:
            output.write(block)
    return digest.hexdigest()


def sha256(path: Path) -> str:
    with path.open("rb") as source:
        return stream_hash(source)


def write_archive(path: Path, files: dict[str, tuple[Path, str]], metadata: dict[str, bytes]) -> str:
    if (SUMS in files or SUMS in metadata or files.keys() & metadata.keys()):
        raise ValueError("duplicate archive member")
    hashes = {}
    with ZipFile(path, "x", compression=ZIP_DEFLATED, compresslevel=6) as archive:
        for name, (file, expected) in sorted(files.items()):
            with file.open("rb") as source, archive.open(name, "w", force_zip64=True) as output:
                actual = stream_hash(source, output)
            if actual != expected:
                raise ValueError(f"{file}: input SHA-256 changed or does not match its source record")
            hashes[name] = actual
        for name, payload in sorted(metadata.items()):
            archive.writestr(name, payload)
            hashes[name] = hashlib.sha256(payload).hexdigest()
        sums = "".join(f"{digest}  {name}\n" for name, digest in sorted(hashes.items())).encode("utf-8")
        archive.writestr(SUMS, sums)

    with ZipFile(path) as archive:
        if sorted(archive.namelist()) != sorted([*hashes, SUMS]) or archive.read(SUMS) != sums:
            raise ValueError("archive member list or checksum record changed")
        for name, expected in hashes.items():
            with archive.open(name) as member:
                if stream_hash(member) != expected:
                    raise ValueError(f"archive member failed SHA-256 verification: {name}")
    return sha256(path)


def paper_checker(paper_root: Path):
    # Reuse the manuscript checkout's parser and release rules.
    name = "_manuscript_figure_checker"
    path = paper_root / "scripts" / "check_figures_provenance.py"
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def git(root: Path, *arguments: str) -> str:
    return subprocess.check_output(["git", "-C", str(root), *arguments], text=True, encoding="utf-8").strip()


def _add_file(files: dict, name: str, path: Path, expected: str | None = None) -> str:
    if any(c in name for c in ("\r", "\n", "\\")):
        raise ValueError(f"invalid archive member name: {name!r}")
    item = (path, sha256(path) if expected is None else expected)
    if files.setdefault(name, item) != item:
        raise ValueError(f"conflicting sources for archive member {name}")
    return name


def collect_graphics(rows, checker, repo: Path, paper: Path, *, preview: bool) -> tuple[dict, list]:
    files, figures = {}, []
    for row in rows:
        paper_name = row["paper_path"]
        if row["status"] != "traced":
            if not preview and not row["exception_reason"].strip():
                raise ValueError(f"{paper_name}: no verified data source or author-approved exception")
            member = _add_file(files, "manuscript/" + paper_name, checker.inside(paper, paper_name), row["pdf_sha256"])
            figures.append(dict(paper_path=paper_name, graphic=member, status=row["status"],
                                note=row["note"], exception=row["exception_reason"]))
            continue

        source = checker.inside(repo, row["repo_path"])
        pdf = _add_file(files, "calculation/" + row["repo_path"], source, row["pdf_sha256"])
        sidecar = source.with_name("plot_meta.json")
        legacy = not sidecar.is_file()
        if legacy:
            sidecar = source.with_name("plot_manifest.json")
        # Pin the sidecar before parsing so a concurrent refresh cannot change the archived metadata.
        metadata = _add_file(files, "calculation/" + sidecar.relative_to(repo).as_posix(), sidecar)
        if legacy:
            record = checker.read_legacy(source, repo)
            if (not preview and checker.legacy_delivery(record) != "vector_delivery"
                    and not row["exception_reason"].strip()):
                raise ValueError(f"{paper_name}: legacy figure has no approved release exception")
            prescription = record["calculation_sha"]
            pins = [item for item in record["inputs"]
                    if Path(item["path"]).suffix.lower() in {".csv", ".json"} and not is_audit_json(item)]
            code = record.get("git_commit")
        else:
            record = checker.read_v3(source, repo, verify_inputs=True)
            prescription, pins, code = record["prescription_id"], record["direct_inputs"], record["code_commit"]
            if code != row["verified_at_commit"] or (not preview and record["code_dirty"]):
                raise ValueError(f"{paper_name}: renderer revision changed or has uncommitted edits")
        if not preview and git(repo, "cat-file", "-t", code) != "commit":
            raise ValueError(f"{paper_name}: renderer commit is not available: {code}")
        if row["calculation_sha"] != prescription or not pins:
            raise ValueError(f"{paper_name}: recorded prescription differs or the figure has no pinned data")
        inputs = []
        for pin in pins:
            raw, digest = pin["path"], pin["sha256"]
            path = Path(raw)
            if not re.fullmatch(r"[a-f0-9]{64}", digest):
                raise ValueError(f"{raw}: invalid SHA-256")
            if path.is_absolute():
                path = path.resolve()
            else:
                checker.inside(repo, raw)  # reject escapes before applying legacy relocations
                path = (resolve_artifact_path(raw, root=repo) if legacy else repo / raw).resolve()
                if not path.is_relative_to(repo):
                    raise ValueError(f"repository input escapes checkout: {raw}")
            member = ("calculation/" + path.relative_to(repo).as_posix() if path.is_relative_to(repo)
                      else f"external_inputs/{digest}/{path.name}")
            _add_file(files, member, path, digest)
            inputs.append({"path_in_source_record": raw, "archive_member": member})
        figures.append(dict(paper_path=paper_name, graphic=pdf, metadata=metadata, code_commit=code,
                            prescription_id=prescription, archived_data_inputs=inputs,
                            delivery_status=row["delivery_status"], exception=row["exception_reason"]))
    return files, figures


def pack(args) -> tuple[Path, Path | None]:
    paper, repo, destination = args.paper_root.resolve(), args.repo_root.resolve(), args.archive_dir.resolve()
    checker = paper_checker(paper)
    if args.manuscript not in checker.MANUSCRIPTS:
        raise ValueError("unknown manuscript; choose " + ", ".join(checker.MANUSCRIPTS))
    if destination.is_relative_to(repo) or destination.is_relative_to(Path(git(paper, "rev-parse", "--show-toplevel")).resolve()):
        raise ValueError("--archive-dir must be outside both Git repositories")
    timestamp = datetime.now(timezone.utc)
    release_id = args.release_id or timestamp.strftime("%Y%m%dT%H%M%SZ")
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9._-]{0,63}", release_id):
        raise ValueError("--release-id must be 1–64 letters, digits, dots, underscores or hyphens")
    kind = "preview" if args.preview else "release"
    target = destination / f"{args.manuscript}_{kind}_{release_id}.zip"
    if target.exists():
        raise FileExistsError(f"archive already exists: {target}")

    table = checker.read_table(paper / checker.TABLE_NAME)
    scope = (args.manuscript,)
    errors, warnings, refs = checker.validate_figures(table, paper, repo, manuscripts=scope, strict_release=not args.preview)
    if errors:
        raise ValueError("\n  ".join(["figure provenance check failed:", *errors]))
    if not refs:
        raise ValueError("the manuscript has no graphics to archive")
    for note in warnings:
        print(f"[pack-release] note: {note}", file=sys.stderr)
    paper_commit = git(paper, "rev-parse", "HEAD")
    calculation_commit = git(repo, "rev-parse", "HEAD")
    if not args.preview and git(paper, "status", "--porcelain", "--untracked-files=all", "--",
                                args.manuscript, checker.TABLE_NAME):
        raise ValueError("commit the manuscript and its provenance table before freezing a release; use --preview to rehearse")

    rows = [r for r in table.rows if r["paper_path"] in refs]
    for row in rows:
        row["figure_ref"] = "; ".join(refs[row["paper_path"]])
    files, figures = collect_graphics(rows, checker, repo, paper, preview=args.preview)
    evidence = []
    for path in (p.resolve() for p in args.evidence):
        if path.suffix.lower() not in {".md", ".pdf", ".csv", ".json", ".toml"}:
            raise ValueError(f"provide a convergence/evidence document, not a directory or archive: {path}")
        if path.is_relative_to(repo):
            name = "calculation/" + path.relative_to(repo).as_posix()
        elif path.is_relative_to(paper):
            name = "manuscript/" + path.relative_to(paper).as_posix()
        else:
            name = "evidence/" + path.name
        _add_file(files, name, path)
        if name not in evidence:
            evidence.append(name)

    # Package the actual paper rows, not a second list to maintain by hand.
    index = dict(schema_version="manuscript_release_v1", manuscript=args.manuscript,
                 release_id=release_id, state=kind, created_at_utc=timestamp.isoformat(timespec="seconds"),
                 paper_commit=paper_commit, calculation_checkout_commit=calculation_commit,
                 figure_count=len(figures))
    metadata = {
        "manuscript/figures_provenance.tsv": checker.FigureTable(rows, table.comments).to_bytes(),
        "release_manifest.json": json_bytes({**index, "figures": figures, "evidence": evidence}),
    }
    destination.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(dir=destination, prefix=".pack-") as staging:
        archive = Path(staging) / target.name
        archive_hash = write_archive(archive, files, metadata)
        # On NTFS and POSIX this publishes the complete file exclusively, never replacing an archive.
        os.link(archive, target)

    if args.preview:
        return target, None
    target.chmod(stat.S_IRUSR | stat.S_IRGRP | stat.S_IROTH)
    pointer = repo / "releases" / f"{args.manuscript}_release.json"
    index.update(archive=str(target), archive_sha256=archive_hash, archive_bytes=target.stat().st_size)
    try:
        pointer.parent.mkdir(parents=True, exist_ok=True)
        with NamedTemporaryFile(dir=pointer.parent, prefix=".release-", delete=False) as handle:
            staged = Path(handle.name)
            handle.write(json_bytes(index))
        try:
            staged.replace(pointer)
        finally:
            staged.unlink(missing_ok=True)
    except OSError as exc:
        raise OSError(f"archive verified at {target}; could not update {pointer}: {exc}") from exc
    return target, pointer


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manuscript", help="manuscript directory name under My_Paper")
    parser.add_argument("--archive-dir", required=True, type=Path, help="external archive directory (NTFS or POSIX)")
    parser.add_argument("--evidence", required=True, type=Path, action="append", help="convergence or validation evidence; repeat as needed")
    parser.add_argument("--release-id", help="version/date label; default UTC timestamp")
    parser.add_argument("--preview", action="store_true", help="rehearse from the working tree without writing a release index")
    parser.add_argument("--paper-root", type=Path, default=PAPER_ROOT, help="path to paper/My_Paper")
    parser.add_argument("--repo-root", type=Path, default=REPO_ROOT)
    args = parser.parse_args(argv)
    try:
        target, pointer = pack(args)
    except (OSError, ValueError, KeyError, TypeError, AttributeError, subprocess.CalledProcessError) as exc:
        print(f"[pack-release] {exc}", file=sys.stderr)
        return 1
    print(f"[pack-release] verified {'preview' if args.preview else 'archive'}: {target}")
    if pointer is not None:
        print(f"[pack-release] index: {pointer}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
