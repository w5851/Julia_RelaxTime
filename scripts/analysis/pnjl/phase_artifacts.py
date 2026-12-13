"""Read shared PNJL tables and materialize historical layouts on demand."""
import argparse
import csv
import hashlib
import shutil
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3] / "docs/analysis/pnjl"


@lru_cache(maxsize=1)
def aliases():
    result = {}
    with (ROOT / "artifact_aliases.tsv").open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f, delimiter="\t"):
            target, source = [(ROOT / row[k]).resolve() for k in ("original", "source")]
            if not all(p.is_relative_to(ROOT) for p in (target, source)) or target in result:
                raise ValueError(f"Invalid alias: {row}")
            result[target] = source, row["sha256"]
    return result


def checked_source(target):
    source, digest = aliases()[target]
    if hashlib.sha256(source.read_bytes()).hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch: {source}")
    return source


def phase_input(path):
    """Explicit user inputs take precedence over the historical index."""
    if path.is_file() or path.resolve() not in aliases():
        return path
    return checked_source(path.resolve())


def restore(output):
    output = output.resolve()
    if output.is_relative_to(ROOT):
        raise ValueError("Choose a new directory outside the PNJL evidence tree")
    for target in aliases():
        checked_source(target)
        if target.exists():
            raise FileExistsError(target)
    shutil.copytree(ROOT, output)
    for target, (source, digest) in aliases().items():
        recovered = output / target.relative_to(ROOT)
        recovered.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(output / source.relative_to(ROOT), recovered)
        if hashlib.sha256(recovered.read_bytes()).hexdigest() != digest:
            raise ValueError(f"Restored file differs: {recovered}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory for the complete PNJL tree")
    restore(parser.parse_args().output)
    print(f"Restored and verified {len(aliases())} historical paths")
