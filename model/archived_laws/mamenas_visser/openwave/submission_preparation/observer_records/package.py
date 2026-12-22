"""Build or verify the four local packages after their independent review."""

import argparse
import hashlib
import json
import re
import subprocess
import sys
import tempfile
from pathlib import Path, PurePosixPath
from urllib.parse import unquote, urlsplit
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
PRIOR = BASE / "premise_tests"
OW = BASE.parent
RER = BASE.parents[4]
sys.path.insert(0, str(BASE))
from build_downloads import write_zip  # noqa: E402

ROWS = {
    19: ("row19_overlap/source_work", ["headline.py"]),
    26: ("row26_stationarity/regional_capacity", ["replay.py"]),
    27: ("row27_metric/arrival_records", ["check.py"]),
    28: ("row28_level/receiver_capacity", ["check.py"]),
}
COMMON = [
    "README.md",
    "CLAUSES.md",
    "PR_DRAFT.md",
    "SOURCE.md",
    "SOURCE.json",
    "SCIENCE.bundle",
    "package.py",
]
BUNDLES = {
    "00-gravity.bundle": BASE / "SCIENCE.bundle",
    "01-premises.bundle": PRIOR / "SCIENCE.bundle",
    "02-observers.bundle": HERE / "SCIENCE.bundle",
}


def data(path):
    return json.loads(path.read_bytes())


def sha(value):
    return hashlib.sha256(value).hexdigest()


def digests(directory):
    return {
        p.relative_to(directory).as_posix(): sha(p.read_bytes())
        for p in sorted(directory.rglob("*"))
        if p.is_file()
        and not any(
            k.startswith(".") or k == "__pycache__"
            for k in p.relative_to(directory).parts
        )
    }


def save(path, record):
    path.write_text(json.dumps(record, indent=2, ensure_ascii=False) + "\n")


def folder(number):
    return OW / "gravity_geometry" / ROWS[number][0]


def candidate():
    return {
        "upstream": "88bc21747808ac6acca23d35e8f2c2372a4906e5",
        "prerequisite_archives": data(PRIOR / "DELIVERY.json")["archives_sha256"],
        "shared": {k: sha((HERE / k).read_bytes()) for k in COMMON},
        "bundles": {k: sha(p.read_bytes()) for k, p in BUNDLES.items()},
        "zip_writer_sha256": sha((BASE / "build_downloads.py").read_bytes()),
        "rows": {str(n): digests(folder(n)) for n in ROWS},
    }


def binding():
    record = data(HERE / "PAYLOAD.json")
    review = data(HERE / "review/REVIEW.json")
    if record != candidate() or review["payload_sha256"] != sha(
        (HERE / "PAYLOAD.json").read_bytes()
    ):
        raise ValueError("Independent decision and local scientific records differ")
    if set(review["row_verdicts"]) != {str(n) for n in ROWS}:
        raise ValueError("The independent decision must cover all rows")
    return record, review


def previous_files(n, record):
    root = PurePosixPath(f"OW-{n}")
    previous = PRIOR / "packages" / f"OW-{n}.zip"
    if sha(previous.read_bytes()) != record["prerequisite_archives"][previous.name]:
        raise ValueError(f"Reviewed underlying archive differs for {previous.name}")
    with ZipFile(previous) as z:
        return {
            PurePosixPath(k).relative_to(root).as_posix(): z.read(k)
            for k in z.namelist()
        }


def entries(n, record, review):
    name = f"OW-{n}"
    files = previous_files(n, record)
    # Each signed review cites the common theorem chain and experiments in all four rows.
    for other in ROWS:
        if other == n:
            continue
        for k, value in previous_files(other, record).items():
            if "/" in k and files.setdefault(k, value) != value:
                raise ValueError(f"Prerequisite archives disagree on {k}")
    files.pop("MANIFEST.sha256")
    files["PRIOR.md"] = files.pop("README.md").replace(b"current.py", b"premises.py")
    files["premises.py"] = files.pop("current.py")
    for k, expected in data(HERE / "SOURCE.json")["files_sha256"].items():
        value = (RER / k).read_bytes()
        if sha(value) != expected:
            raise ValueError(f"Scientific source differs at {k}")
        files[k] = value
    dossier = HERE.relative_to(RER).as_posix()
    for rel in (
        "SOURCE.md",
        "SOURCE.json",
        "CLAUSES.md",
        "PR_DRAFT.md",
        "PAYLOAD.json",
    ):
        files[f"{dossier}/{rel}"] = (HERE / rel).read_bytes()
    for rel in digests(HERE / "review"):
        files[f"{dossier}/review/{rel}"] = (HERE / "review" / rel).read_bytes()
    for label, p in BUNDLES.items():
        files["source/" + label] = p.read_bytes()
    # The full source and its public prerequisite are provided in the source guide.
    sub = folder(n).relative_to(RER).as_posix()
    commands = ROWS[n][1]
    files["current.py"] = (
        '"""Run this row’s complete offline observer calculations."""\n'
        "from pathlib import Path\nimport subprocess\nimport sys\n\n"
        f"study = Path(__file__).resolve().parent / {sub!r}\n"
        f"for program in {commands!r}:\n"
        "    subprocess.run([sys.executable, '-I', '-B', str(study / program)], cwd=study, check=True)\n"
    ).encode()
    status = review["row_verdicts"][str(n)]["verdict"]
    files["README.md"] = f"""# {name} · Mamenas–Visser

**Full scientific criterion {status}.** [Observer experiment and results]({sub}/README.md) · [Finite implications and outstanding identifications]({dossier}/CLAUSES.md) · [Independent scientific review]({dossier}/review/REVIEW.md)

From this directory run `python3 -I -B current.py` for the current measurements. The original and intervening studies have separate bounded calculations, `python3 -I -B headline.py` and `python3 -I -B premises.py`. Each runs offline. Every file except the manifest itself is listed in [MANIFEST.sha256](MANIFEST.sha256).

The [source instructions]({dossier}/SOURCE.md) describe the included three scientific Git bundles and clean native and Lean reproduction. Each archive includes the four studies cited in the common review, including their original relative paths. [Registered local protocol]({sub}/DESIGN.md) · [Withheld local filing text]({dossier}/PR_DRAFT.md) · [Prior dossier](PRIOR.md)
""".encode()
    files["MANIFEST.sha256"] = "".join(
        f"{sha(b)}  {k}\n" for k, b in sorted(files.items())
    ).encode()
    return files


def build():
    frozen, review = binding()
    directory = HERE / "packages"
    directory.mkdir(exist_ok=True)
    outputs = {}
    with tempfile.TemporaryDirectory(dir=HERE) as temp:
        for n in ROWS:
            p = Path(temp) / f"OW-{n}.zip"
            write_zip(p, n, entries(n, frozen, review))
            outputs[p.name] = sha(p.read_bytes())
        for k in outputs:
            (Path(temp) / k).replace(directory / k)
    save(
        HERE / "DELIVERY.json",
        {
            "payload_sha256": review["payload_sha256"],
            "review": digests(HERE / "review"),
            "archives": outputs,
        },
    )


def verify_links(root):
    dossier = root / HERE.relative_to(RER)
    documents = [root / "README.md", dossier / "review/REVIEW.md"]
    documents.extend(dossier / f for f in ("SOURCE.md", "CLAUSES.md", "PR_DRAFT.md"))
    for n in ROWS:
        documents.extend((root / folder(n).relative_to(RER)).glob("*.md"))
    for doc in documents:
        for target in re.findall(r"\]\(([^)\s]+)\)", doc.read_text()):
            url = urlsplit(target)
            if url.scheme or url.netloc or not url.path:
                continue
            dest = (doc.parent / unquote(url.path)).resolve()
            if not dest.is_relative_to(root) or not dest.is_file():
                raise ValueError(
                    f"Missing reference in {doc.relative_to(root)}: {target}"
                )


def verify():
    _, review = binding()
    delivery = data(HERE / "DELIVERY.json")
    if delivery["payload_sha256"] != review["payload_sha256"] or delivery[
        "review"
    ] != digests(HERE / "review"):
        raise ValueError("The packaged audit has changed")
    for n in ROWS:
        name = f"OW-{n}"
        path = HERE / "packages" / (name + ".zip")
        if sha(path.read_bytes()) != delivery["archives"][path.name]:
            raise ValueError(f"Download differs at {name}")
        with ZipFile(path) as z, tempfile.TemporaryDirectory() as temp:
            members = z.namelist()
            if len(members) != len(set(members)) or any(
                not k.startswith(name + "/")
                or ".." in PurePosixPath(k).parts
                or "\\" in k
                for k in members
            ):
                raise ValueError("Unexpected member name")
            z.extractall(temp)
            root = Path(temp) / name
            declared = {}
            for line in (root / "MANIFEST.sha256").read_text().splitlines():
                h, k = line.split("  ", 1)
                if k in declared:
                    raise ValueError("Duplicate fingerprint")
                declared[k] = h
            observed = {
                p.relative_to(root).as_posix(): sha(p.read_bytes())
                for p in root.rglob("*")
                if p.is_file() and p != root / "MANIFEST.sha256"
            }
            if observed != declared:
                raise ValueError("Extracted files differ from manifest")
            verify_links(root.resolve())
            for script in ("current.py", "premises.py", "headline.py"):
                subprocess.run(
                    [sys.executable, "-I", "-B", str(root / script)],
                    cwd=root,
                    timeout=120,
                    check=True,
                    stdout=subprocess.DEVNULL,
                )
        print(f"{name} verified from clean extraction.", flush=True)
    return all(
        decision["verdict"] == "SUBMITTABLE"
        for decision in review["row_verdicts"].values()
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    modes = cli.add_mutually_exclusive_group()
    modes.add_argument("--freeze", action="store_true")
    modes.add_argument("--build", action="store_true")
    modes.add_argument("--require-full", action="store_true")
    args = cli.parse_args()
    if args.freeze:
        save(HERE / "PAYLOAD.json", candidate())
    elif args.build:
        build()
    else:
        ready = verify()
        if args.require_full and not ready:
            print(
                "Independent review holds the full scientific criteria.",
                file=sys.stderr,
            )
            raise SystemExit(2)
