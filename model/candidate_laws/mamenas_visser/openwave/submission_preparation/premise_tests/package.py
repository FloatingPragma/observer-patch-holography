"""Freeze, assemble or verify the local row packages with the new premise tests."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
OW = BASE.parent
RER = BASE.parents[4]
sys.path.insert(0, str(BASE))
from build_downloads import write_zip  # noqa: E402

ROWS = {
    19: ("row19_overlap", "headline.py"),
    26: ("row26_stationarity", "replay.py"),
    27: ("row27_metric", "verify.py"),
    28: ("row28_level", "check.py"),
}


def sha(blob):
    return hashlib.sha256(blob).hexdigest()


def load_json(path):
    return json.loads(path.read_bytes())


def write_json(path, data):
    path.write_text(
        json.dumps(data, indent=2, ensure_ascii=False) + "\n", encoding="utf-8"
    )


def study(row):
    return OW / "gravity_geometry" / ROWS[row][0] / "full_credit"


def research_files(row):
    return sorted(
        p
        for p in study(row).rglob("*")
        if p.is_file()
        and not any(
            name.startswith(".") or name == "__pycache__"
            for name in p.relative_to(study(row)).parts
        )
    )


def digest_map(paths):
    return {p.relative_to(RER).as_posix(): sha(p.read_bytes()) for p in paths}


def frozen():
    old = load_json(BASE / "DELIVERY.json")
    return {
        "law": "Mamenas–Visser, Q_p=0",
        "scope": "Four local scientific premise tests. Full official rows on HOLD.",
        "prior_payload_sha256": old["reviewed_payload_sha256"],
        "baseline_archives_sha256": old["archives_sha256"],
        "shared": digest_map(
            [
                HERE / "README.md",
                HERE / "CELLS.md",
                HERE / "PR_DRAFT.md",
                HERE / "package.py",
                BASE / "build_downloads.py",
                HERE / "SCIENCE.bundle",
                HERE / "SOURCE.json",
                HERE / "SOURCE.md",
            ]
        ),
        "rows": {
            str(n): {"verdict": "HOLD", "files": digest_map(research_files(n))}
            for n in ROWS
        },
    }


def review_binding():
    recorded = load_json(HERE / "PAYLOAD.json")
    if recorded != frozen():
        raise ValueError("The recorded scientific payload differs from the checkout")
    review = load_json(HERE / "review/REVIEW.json")
    if review["payload_sha256"] != sha((HERE / "PAYLOAD.json").read_bytes()):
        raise ValueError("The audit covers a different scientific payload")
    return recorded


def latest_entries(row, recorded):
    name = f"OW-{row}"
    base = BASE / "packages" / (name + ".zip")
    if (
        sha(base.read_bytes())
        != recorded["baseline_archives_sha256"][f"packages/{name}.zip"]
    ):
        raise ValueError(f"Original archive differs for {name}")
    with ZipFile(base) as source:
        entries = {
            member.removeprefix(name + "/"): source.read(member)
            for member in source.namelist()
        }
    entries.pop("MANIFEST.sha256")
    entries["BASELINE.md"] = entries.pop("README.md")
    for path in research_files(row):
        entries[path.relative_to(RER).as_posix()] = path.read_bytes()
    sub = study(row).relative_to(RER).as_posix()
    common = HERE.relative_to(RER).as_posix()
    review_path = f"{common}/review"
    for path in sorted((HERE / "review").glob("*")):
        if path.is_file() and not path.name.startswith("."):
            entries[f"{review_path}/{path.name}"] = path.read_bytes()
    for file in (
        "README.md",
        "PAYLOAD.json",
        "CELLS.md",
        "PR_DRAFT.md",
        "SOURCE.md",
        "SOURCE.json",
    ):
        entries[f"{common}/{file}"] = (HERE / file).read_bytes()
    # The dry, bounded calculation for OW-28 reads the same two released inputs
    # as the originally reviewed packet. The full extraction retains source paths.
    for extra in ("Lean/lean-toolchain",):
        entries[extra] = (RER / extra).read_bytes()
    checker = ROWS[row][1]
    entries["current.py"] = (
        '"""Replay the revised row from an extracted archive."""\n'
        "from pathlib import Path\nimport subprocess\nimport sys\n\n"
        f'study = Path(__file__).resolve().parent / "{sub}"\n'
        f'subprocess.run([sys.executable, "-I", "-B", str(study / "{checker}")], cwd=study, check=True)\n'
    ).encode()
    entries["README.md"] = f"""# {name} · Mamenas–Visser

**Full official criterion: HOLD.** The new controlled observations, exact implications and remaining physical premise are in the [current row report]({sub}/README.md). The [independent review]({review_path}/REVIEW.md) gives the four scientific decisions and their scope.

From the extracted directory, run the new and original bounded checks with Python 3.

```sh
python3 -I -B current.py
python3 -I -B headline.py
```

[Current protocol]({sub}/DESIGN.md) · [Current offline calculation]({sub}/{checker}) · [Updated cell wording]({common}/CELLS.md) · [Current withheld PR draft]({common}/PR_DRAFT.md) · [Original task, theorem map and checks](BASELINE.md) · [All archive fingerprints](MANIFEST.sha256)

The original local dossier is included. Its dated review applies to that version. The new review covers the added scientific studies. Larger acquisition and Lean commands use the RER checkout, the shared source bundles and the environment identified in each report. The standalone calculations use the bundled observations. No submission has been filed. [Scientific checkout and original raw inputs]({common}/SOURCE.md)
""".encode()
    entries["MANIFEST.sha256"] = "".join(
        f"{sha(data)}  {name}\n" for name, data in sorted(entries.items())
    ).encode()
    return entries


def review_hashes():
    return {
        p.name: sha(p.read_bytes())
        for p in sorted((HERE / "review").glob("*"))
        if p.is_file() and not p.name.startswith(".")
    }


def build():
    recorded = review_binding()
    output = HERE / "packages"
    output.mkdir(exist_ok=True)
    result = {
        "payload_sha256": sha((HERE / "PAYLOAD.json").read_bytes()),
        "review_files_sha256": review_hashes(),
        "archives_sha256": {},
    }
    with tempfile.TemporaryDirectory(dir=HERE) as temporary:
        stage = Path(temporary)
        for row in ROWS:
            path = stage / f"OW-{row}.zip"
            write_zip(path, row, latest_entries(row, recorded))
            result["archives_sha256"][path.name] = sha(path.read_bytes())
        for path in stage.glob("*.zip"):
            path.replace(output / path.name)
    write_json(HERE / "DELIVERY.json", result)


def verify():
    review_binding()
    delivered = load_json(HERE / "DELIVERY.json")
    if (
        delivered["payload_sha256"] != sha((HERE / "PAYLOAD.json").read_bytes())
        or delivered["review_files_sha256"] != review_hashes()
    ):
        raise ValueError("Delivery and review fingerprints differ")
    for row in ROWS:
        name = f"OW-{row}"
        path = HERE / "packages" / f"{name}.zip"
        if sha(path.read_bytes()) != delivered["archives_sha256"][path.name]:
            raise ValueError(f"Download changed at {path}")
        with tempfile.TemporaryDirectory() as fresh, ZipFile(path) as z:
            root = Path(fresh).resolve()
            for member in z.namelist():
                if not (root / member).resolve().is_relative_to(root / name):
                    raise ValueError("Archive path outside the row directory")
            z.extractall(root)
            work = root / name
            seen = set()
            for line in (work / "MANIFEST.sha256").read_text().splitlines():
                checksum, relative = line.split("  ", 1)
                if relative in seen or sha((work / relative).read_bytes()) != checksum:
                    raise ValueError(f"Archive content differs at {relative}")
                seen.add(relative)
            if {
                p.relative_to(work).as_posix() for p in work.rglob("*") if p.is_file()
            } != seen | {"MANIFEST.sha256"}:
                raise ValueError("An archive file is missing from its manifest")
            for entry in ("current.py", "headline.py"):
                subprocess.run(
                    [sys.executable, "-I", "-B", str(work / entry)],
                    cwd=work,
                    check=True,
                    timeout=120,
                    stdout=subprocess.DEVNULL,
                )
        print(f"{name} verified, both isolated offline replays passed.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    actions = parser.add_mutually_exclusive_group()
    actions.add_argument(
        "--freeze",
        action="store_true",
        help="record the completed scientific payload for review",
    )
    actions.add_argument(
        "--build",
        action="store_true",
        help="build the four reviewed downloads and receipts",
    )
    actions.add_argument(
        "--require-full",
        action="store_true",
        help="verify the downloads and fail if any scientific row is on HOLD",
    )
    args = parser.parse_args()
    if args.freeze:
        write_json(HERE / "PAYLOAD.json", frozen())
    elif args.build:
        build()
    else:
        verify()
        if args.require_full and any(
            entry["verdict"] != "SUBMITTABLE"
            for entry in load_json(HERE / "PAYLOAD.json")["rows"].values()
        ):
            print("Full scientific criteria remain on HOLD.", file=sys.stderr)
            raise SystemExit(2)
