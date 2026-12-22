"""Assemble the four reviewed row downloads from the RER checkout."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import tempfile
from urllib.parse import unquote, urlsplit
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


HERE = Path(__file__).resolve().parent
OW = HERE.parent
RER = HERE.parents[4]
ROWS = (19, 26, 27, 28)
SHARED = (
    "COVER.md",
    "README.md",
    "PIN.md",
    "UPSTREAM.md",
    "UPSTREAM_RECEIPT.json",
    "VERIFICATION.md",
    "SCIENCE.json",
    "PAYLOAD.json",
    "WAVE_SUPPORT.patch",
    "verify.py",
)


def sha(data):
    return hashlib.sha256(data).hexdigest()


def file_sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def relative(path):
    return path.relative_to(RER).as_posix()


def linked_files(document):
    """Include direct, file-valued local references from the row methods and overview."""
    for link in re.findall(r"\]\(([^)]+)\)", document.read_text(encoding="utf-8")):
        url = urlsplit(link.strip("<>"))
        if url.scheme or url.netloc or not url.path:
            continue
        path = (document.parent / unquote(url.path)).resolve()
        if path.is_relative_to(RER) and path.is_file():
            yield path


def row_files(row, review_files):
    row_dir = OW / f"row_{row}"
    work = row_dir / "submission"
    public = RER / "openwave" / "mamenas_visser" / row_dir.name
    primary = json.loads((work / "SOURCES.json").read_bytes())
    files = {RER / name for name in primary}
    for line in (work / "SOURCE_FILES.sha256").read_text().splitlines():
        expected, path = line.split("  ", 1)
        if file_sha(RER / path) != expected:
            raise ValueError(f"Row {row} primary evidence differs at {path}")
    files.update(HERE / name for name in SHARED)
    files.update(review_files)
    for directory in (work, public, HERE / "checks", HERE / "upstream_preview"):
        files.update(
            p for p in directory.iterdir() if p.is_file() and not p.name.startswith(".")
        )
    overview = [
        row_dir / "README.md",
        OW.parent / "GRAVITY.md",
        OW / "gravity_geometry/FOUR_ROW_REPORT.md",
    ]
    files.update(overview)
    files.update(
        (
            RER / "docs/OPENWAVE_SUBMISSION_GUIDELINES.md",
            OW / "gravity_geometry/paper-theorems.json",
            OW / "gravity_geometry/REPLAY.md",
        )
    )
    for document in [*work.glob("*.md"), *overview]:
        files.update(linked_files(document))
    entries = {relative(path): path.read_bytes() for path in files}
    for path in [work / "headline.py", work / "RECEIPT.json", *work.glob("inputs*")]:
        entries[path.name] = entries[relative(path)]

    note = json.loads((work / "PREREG.json").read_bytes())
    packet = relative(work)
    shared = relative(HERE)
    entries["README.md"] = f"""# OpenWave row {row} · Mamenas–Visser

**Local review package. Full-criterion verdict: HOLD.** {note["known_before_this_packet"]}

From the directory containing this README, run the following offline check with Python 3.

```sh
python3 -I -B headline.py
```

The script recomputes the result from the inputs alongside it. [Reference output and measurements](RECEIPT.json)

- [Official wording, measurements and remaining premises]({packet}/CLAUSES.md)
- [Observer instruments, controls and design choices]({packet}/DESIGN.md) · [Numbered theorems and measured premises]({packet}/METHOD_NOTE.md)
- [Task description]({packet}/TASK.md) · [Proposed cell]({packet}/CELL.md) · [Unsent PR text]({packet}/PR_DRAFT.md) · [Filing checklist]({packet}/CHECKLIST.md)
- [Independent four-row review]({shared}/review/REVIEW.md) · [Machine-readable signed verdicts]({shared}/review/REVIEW.json)
- [Primary source inventory]({packet}/SOURCES.json) · [Primary source digests]({packet}/SOURCE_FILES.sha256) · [Archive file digests](MANIFEST.sha256)

This download includes this row’s primary source files, the compact staged reproduction and the shared review in their original repository layout. The full four-row replay and references to other dossiers use the RER checkout. Its companion scientific bundle is a separate, optional download shared by all four rows. The source instructions give its exact digest, public prerequisite, checkout command and the scope of the external formation records. [Full source recovery]({shared}/PIN.md) · [Verified runs]({shared}/VERIFICATION.md)
""".encode()
    entries["MANIFEST.sha256"] = "".join(
        f"{sha(data)}  {name}\n" for name, data in sorted(entries.items())
    ).encode()
    return entries


def write_zip(path, row, entries):
    with ZipFile(path, "w", compression=ZIP_DEFLATED, compresslevel=9) as archive:
        for name, data in sorted(entries.items()):
            info = ZipInfo(f"OW-{row}/{name}", date_time=(2026, 11, 29, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            archive.writestr(info, data, compress_type=ZIP_DEFLATED, compresslevel=9)


def assemble(output):
    payload = json.loads((HERE / "PAYLOAD.json").read_bytes())
    reviewed = file_sha(HERE / "PAYLOAD.json")
    signature = json.loads((HERE / "review/REVIEW.json").read_bytes())
    if signature["payload_sha256"] != reviewed:
        raise ValueError("Independent review applies to a different payload")
    for name, expected in payload["files_sha256"].items():
        if file_sha(RER / name) != expected:
            raise ValueError(f"Reviewed source changed at {name}")
    review_files = sorted(
        p
        for p in (HERE / "review").iterdir()
        if p.is_file() and not p.name.startswith(".")
    )
    delivery = {
        "law": "Mamenas–Visser",
        "prepared_on": "2026-11-29",
        "reviewed_payload_sha256": reviewed,
        "review_files_sha256": {
            p.relative_to(HERE).as_posix(): file_sha(p) for p in review_files
        },
        "assembly_script_sha256": file_sha(Path(__file__)),
        "archives_sha256": {},
        "archive_bytes": {},
        "archive_file_counts": {},
    }
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(dir=output) as staging:
        stage = Path(staging)
        for row in ROWS:
            entries = row_files(row, review_files)
            name = f"OW-{row}.zip"
            zip_path = stage / name
            write_zip(zip_path, row, entries)
            delivery["archives_sha256"][f"packages/{name}"] = file_sha(zip_path)
            delivery["archive_bytes"][name] = zip_path.stat().st_size
            delivery["archive_file_counts"][name] = len(entries)
        (stage / "DELIVERY.json").write_text(
            json.dumps(delivery, indent=2) + "\n", encoding="utf-8"
        )
        (output / "packages").mkdir(exist_ok=True)
        for row in ROWS:
            name = f"OW-{row}.zip"
            shutil.move(stage / name, output / "packages" / name)
        shutil.move(stage / "DELIVERY.json", output / "DELIVERY.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--output",
        type=Path,
        default=HERE,
        help="destination for packages/ and DELIVERY.json",
    )
    assemble(parser.parse_args().output.resolve())
