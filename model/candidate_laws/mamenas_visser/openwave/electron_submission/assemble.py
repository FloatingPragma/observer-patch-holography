"""Bind the seven law-local dossiers and verify their standalone review downloads."""
import argparse
from hashlib import sha256
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


HERE = Path(__file__).resolve().parent
OW = HERE.parent
RER = HERE.parents[4]
STAGE = RER / "openwave/mamenas_visser"
GRADES = json.loads((OW / "assessments.json").read_bytes())
OFFICIAL = json.loads((HERE / "UPSTREAM.json").read_bytes())
ROWS = tuple(OFFICIAL["rows"])
REQUIRED = {"README.md", "CHECKLIST.md", "METHOD_NOTE.md", "CELL.md", "RECEIPT.json", "headline.py"}

# Record actual in-repository files read by each headline. The independent check
# then replays without the checkout in a separate, isolated Python process.
TRACE = """
import json, os, runpy, sys
from pathlib import Path
root, script, report = map(Path, sys.argv[1:])
files = set()
def observed(event, args):
    if event == 'socket.connect':
        raise RuntimeError('Headline attempted a network connection')
    if event == 'open' and isinstance(args[0], (str, bytes)):
        path = Path(os.fsdecode(args[0])).resolve()
        if path.is_relative_to(root) and path.is_file():
            files.add(str(path.relative_to(root)))
sys.argv = [str(script)]
sys.addaudithook(observed)
try:
    runpy.run_path(str(script), run_name='__main__')
finally:
    report.write_text(json.dumps(sorted(files)))
"""


def encoded(value):
    return (json.dumps(value, indent=2, ensure_ascii=False) + "\n").encode()


def digest(data):
    return sha256(data).hexdigest()


def row_name(row):
    return "row_" + row.removeprefix("OW-")


def dossier(row):
    return OW / row_name(row) / "submission"


def canonical_files(row):
    folder = dossier(row)
    files = {p for p in folder.rglob("*") if p.is_file() and not p.is_symlink()
             and not any(part.startswith(".") or part == "__pycache__" for part in p.relative_to(folder).parts)}
    missing = (REQUIRED | {"MANIFEST.sha256", "SOURCE_FILES.sha256"}) - {p.name for p in files if p.parent == folder}
    if missing:
        raise ValueError(f"{row} lacks required packet files {sorted(missing)}")
    manifest = folder / "MANIFEST.sha256"
    declared = {name: value for value, name in
                (line.split("  ", 1) for line in manifest.read_text().splitlines())}
    observed = {p.relative_to(folder).as_posix(): digest(p.read_bytes()) for p in files if p != manifest}
    if declared != observed:
        raise ValueError(f"{row} dossier differs from its row manifest")
    science = json.loads((HERE / "SCIENCE.json").read_bytes())
    for line in (folder / "SOURCE_FILES.sha256").read_text().splitlines():
        expected, name = line.split("  ", 1)
        if science["source_files_sha256"].get(name) != expected:
            raise ValueError(f"{row} {name} is absent or different in the common scientific snapshot")
    receipt = json.loads((folder / "RECEIPT.json").read_bytes())
    if receipt.get("source_snapshot_commit", science["source_commit"]) != science["source_commit"]:
        raise ValueError(f"{row} receipt points to another source version")
    with tempfile.TemporaryDirectory() as tmp:
        trace = Path(tmp) / "opened.json"
        result = subprocess.run(
            [sys.executable, "-I", "-B", "-c", TRACE, str(RER), str(folder / "headline.py"), str(trace)],
            cwd=folder, capture_output=True, text=True, timeout=60,
        )
        if result.returncode:
            raise ValueError(f"{row} headline failed\n{result.stdout}\n{result.stderr}")
        files.update(RER / name for name in json.loads(trace.read_bytes()))
    files.update((OW.parent / name for name in ("SPEC.md", "candidate.py")))
    files.update(HERE / name for name in ("UPSTREAM.json", "PIN.md", "COVER.md"))
    if any(not p.resolve().is_relative_to(RER) for p in files):
        raise ValueError(f"{row} input resolved outside the scientific checkout")
    return {p.relative_to(RER).as_posix(): p.read_bytes() for p in sorted(files)}


def bind():
    rows, inputs = {}, {}
    for row in ROWS:
        inputs[row] = canonical_files(row)
        manifest = {name: digest(data) for name, data in inputs[row].items()}
        rows[row] = {"sha256": digest(encoded(manifest)), "files": manifest}
    shared = {name: digest((HERE / name).read_bytes()) for name in
              ("UPSTREAM.json", "SCIENCE.json", "PIN.md", "COVER.md", "assemble.py", "verify_science.py")}
    return {"rows": rows, "shared": shared}, inputs


def guide(row, inside, verdict):
    title = OFFICIAL["rows"][row]["title"]
    mark = OFFICIAL["rows"][row]["official_cell"]
    summary = (dossier(row) / "CELL.md").read_text().strip()
    source = dossier(row).relative_to(RER).as_posix()
    docs = source if inside else "../../../" + source
    shared = HERE.relative_to(RER).as_posix()
    pkg = row + ".zip"
    review = ("" if inside else "../../../") + shared + "/REVIEW.md"
    if inside:
        command = "python3 -I -B headline.py"
        location = "Run from the extracted directory. The headline uses Python’s standard library and its included measurement inputs."
        version = "[Archive file hashes](MANIFEST.sha256)"
    else:
        command = f"python3 -m zipfile -e {pkg} .\ncd {row}\npython3 -I -B headline.py"
        location = "Copy the ZIP to an empty directory, then extract it and run the bounded offline check."
        version = f"[Download the row packet]({pkg})"
    official = OFFICIAL["upstream_sources"]["MODELS.md"]["url"] + "#L" + str(OFFICIAL["rows"][row]["m10_line"])
    return f"""# {row} · {title}

OpenWave’s M10 entry on the published Interval Echo pin is {mark}. This Mamenas–Visser dossier has local grade **{GRADES[row]['status'].capitalize()}**. Its full-criterion disposition is **{verdict}**. [Official cell]({official}) · [Row checklist]({docs}/CHECKLIST.md)

{summary}

{location}

```sh
{command}
```

{version} · [Scientific claim, source and controls]({docs}/README.md) · [Method and finite scope]({docs}/METHOD_NOTE.md) · [Measurement receipt]({docs}/RECEIPT.json) · [Independent package review]({review}) · [Local Mamenas–Visser simulator and observer Atlas](http://127.0.0.1:8765/#particles/e)
"""


def zip_bytes(row, entries):
    buf = io.BytesIO()
    with ZipFile(buf, "w") as z:
        for name, data in sorted(entries.items()):
            info = ZipInfo(f"{row}/{name}", date_time=(2026, 11, 29, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            z.writestr(info, data, compress_type=ZIP_DEFLATED, compresslevel=9)
    return buf.getvalue()


def download(row, source, verdict):
    files = dict(source)
    relative = (dossier(row) / "headline.py").relative_to(RER).as_posix()
    files["headline.py"] = (
        '"""Run this row’s bounded offline check from the unpacked dossier."""\n'
        "from pathlib import Path\nimport runpy\n\n"
        f'runpy.run_path(str(Path(__file__).resolve().parent / "{relative}"), run_name="__main__")\n'
    ).encode()
    files["README.md"] = guide(row, inside=True, verdict=verdict).encode()
    review = json.loads((HERE / "REVIEW.json").read_bytes())
    audit_files = review["rows"][row]["review_files"]
    for name in ("REVIEW.md", "REVIEW.json", "SCIENCE.json", "verify_science.py", "VERIFICATION.md", *audit_files):
        path = HERE / name
        files[path.relative_to(RER).as_posix()] = path.read_bytes()
    files["MANIFEST.sha256"] = "".join(f"{digest(data)}  {name}\n" for name, data in sorted(files.items())).encode()
    return zip_bytes(row, files)


def verify_download(path, row):
    with tempfile.TemporaryDirectory() as tmp, ZipFile(path) as z:
        root = Path(tmp).resolve()
        names = z.namelist()
        if len(names) != len(set(names)) or any(not (root / n).resolve().is_relative_to(root / row) for n in names):
            raise ValueError(f"{row} invalid archive paths")
        z.extractall(root)
        work = root / row
        manifest = work / "MANIFEST.sha256"
        covered = {manifest}
        for line in manifest.read_text().splitlines():
            expected, name = line.split("  ", 1)
            file = (work / name).resolve()
            if file in covered or not file.is_relative_to(work) or digest(file.read_bytes()) != expected:
                raise ValueError(f"{row} manifest mismatch at {name}")
            covered.add(file)
        if covered != {p for p in work.rglob("*") if p.is_file()}:
            raise ValueError(f"{row} incomplete manifest")
        subprocess.run([sys.executable, "-I", "-B", "headline.py"], cwd=work, check=True,
                       timeout=60, stdout=subprocess.DEVNULL)


def publish_local_or_compare(target, data, write):
    if not write:
        if target.read_bytes() != data:
            raise ValueError(f"Stale local artifact {target}")
        return
    target.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as f:
        staged = Path(f.name)
        try:
            f.write(data)
        except BaseException:
            staged.unlink(missing_ok=True)
            raise
    try:
        staged.chmod(0o644)
        os.replace(staged, target)
    finally:
        staged.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--bind", action="store_true", help="write exact inputs before independent review")
    mode.add_argument("--build", action="store_true", help="build reviewer archives from a bound, audited payload")
    args = parser.parse_args()
    payload, inputs = bind()
    payload_bytes = encoded(payload)
    if args.bind:
        publish_local_or_compare(HERE / "PAYLOAD.json", payload_bytes, True)
        print("Bound seven scientific dossiers", digest(payload_bytes))
        return
    publish_local_or_compare(HERE / "PAYLOAD.json", payload_bytes, False)
    review = json.loads((HERE / "REVIEW.json").read_bytes())
    if review["payload_sha256"] != digest(payload_bytes) or set(review["rows"]) != set(ROWS):
        raise ValueError("The independent review covers a different set or version of the dossiers")
    for name, expected in review["review_files_sha256"].items():
        path = (HERE / name).resolve()
        if not path.is_relative_to(HERE / "reviews") or digest(path.read_bytes()) != expected:
            raise ValueError(f"Independent reviewer artifact changed: {name}")
    science = json.loads((HERE / "SCIENCE.json").read_bytes())
    if digest((HERE / science["bundle"]).read_bytes()) != science["bundle_sha256"]:
        raise ValueError("Scientific source bundle failed its digest check")
    deliveries = {}
    for row, source in inputs.items():
        decision = review["rows"][row]
        verdict = decision["verdict"]
        if verdict not in {"HOLD", "SUBMITTABLE"} or decision["local_grade"] != GRADES[row]["status"]:
            raise ValueError(f"{row} review and law scorecard differ")
        if (decision["packet_sha256"] != payload["rows"][row]["sha256"]
                or not decision["review_files"]
                or any(name not in review["review_files_sha256"] for name in decision["review_files"])):
            raise ValueError(f"{row} disposition lacks the matching evidence review")
        stage = STAGE / row_name(row)
        archive = stage / (row + ".zip")
        data = download(row, source, verdict)
        publish_local_or_compare(archive, data, args.build)
        readme = guide(row, inside=False, verdict=verdict).encode()
        publish_local_or_compare(stage / "README.md", readme, args.build)
        verify_download(archive, row)
        deliveries[row] = {"archive": archive.relative_to(RER).as_posix(), "bytes": len(data),
                           "sha256": digest(data), "staging_readme_sha256": digest(readme),
                           "packet_sha256": payload["rows"][row]["sha256"]}
        print(f"{row} offline extraction, manifest and headline passed", flush=True)
    delivery = {"payload_sha256": digest(payload_bytes), "review_sha256": digest((HERE / "REVIEW.json").read_bytes()),
                "review_report_sha256": digest((HERE / "REVIEW.md").read_bytes()), "rows": deliveries}
    publish_local_or_compare(HERE / "DELIVERY.json", encoded(delivery), args.build)


if __name__ == "__main__":
    main()
