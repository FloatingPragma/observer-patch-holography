"""Freeze, assemble and verify the independently reviewed local gravity studies."""

import argparse
from hashlib import file_digest, sha256
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
import tempfile
from urllib.parse import unquote, urlsplit
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "observer_records"
OW = HERE.parents[1]
RER = HERE.parents[5]
sys.path.insert(0, str(PRIOR))
import package as earlier  # noqa: E402

ROWS = {
    19: ("row19_overlap/tagged_volume", "check.py"),
    26: ("row26_stationarity/physical_boundary", "replay.py"),
    27: ("row27_metric/common_rulers", "check.py"),
    28: ("row28_level/distributed_records", "check.py"),
}
COMMON = (
    "README.md",
    "CLAIMS.md",
    "FILING.md",
    "SOURCE.md",
    "SOURCE.json",
    "SCIENCE.bundle",
    "release.py",
)
UPSTREAM = "88bc21747808ac6acca23d35e8f2c2372a4906e5"
GALAXIES = OW / "gravity_geometry/row19_overlap/paid_shells"


def file_sha(path):
    with path.open("rb") as f:
        return file_digest(f, "sha256").hexdigest()


def study(n):
    return OW / "gravity_geometry" / ROWS[n][0]


def hashes(root):
    return earlier.digests(root)


def frozen():
    return {
        "official_comparison": UPSTREAM,
        "prior_delivery_sha256": file_sha(PRIOR / "DELIVERY.json"),
        "prior_archives": earlier.data(PRIOR / "DELIVERY.json")["archives"],
        "shared": {k: file_sha(HERE / k) for k in COMMON},
        "studies": {str(n): hashes(study(n)) for n in ROWS},
        "row19_galaxies": hashes(GALAXIES),
        "prerequisite_writer_sha256": file_sha(PRIOR / "package.py"),
    }


def bound():
    record = earlier.data(HERE / "FROZEN.json")
    audit = earlier.data(HERE / "review/REVIEW.json")
    if record != frozen() or audit["payload_sha256"] != file_sha(HERE / "FROZEN.json"):
        raise ValueError(
            "Independent review and the current scientific payload disagree"
        )
    if set(audit["row_verdicts"]) != {str(n) for n in ROWS}:
        raise ValueError("Incomplete row review")
    for p, digest in audit.get("checked_files_sha256", {}).items():
        if file_sha(HERE / "review" / p) != digest:
            raise ValueError(f"Reviewed evidence differs at {p}")
    return record, audit


def entries(n, record, audit):
    name = f"OW-{n}"
    old = PRIOR / "packages" / (name + ".zip")
    if file_sha(old) != record["prior_archives"][old.name]:
        raise ValueError(f"Changed prerequisite {old}")
    with ZipFile(old) as archive:
        files = {
            PurePosixPath(k).relative_to(name).as_posix(): archive.read(k)
            for k in archive.namelist()
        }
    files.pop("MANIFEST.sha256")
    files["OBSERVERS.md"] = files.pop("README.md").replace(
        b"current.py", b"observer_records.py"
    )
    files["observer_records.py"] = files.pop("current.py")
    for rel, expected in earlier.data(HERE / "SOURCE.json")["files_sha256"].items():
        val = (RER / rel).read_bytes()
        if sha256(val).hexdigest() != expected:
            raise ValueError(f"Changed scientific source {rel}")
        files[rel] = val
    loc = HERE.relative_to(RER).as_posix()
    for k in ("CLAIMS.md", "FILING.md", "SOURCE.md", "SOURCE.json", "FROZEN.json"):
        files[f"{loc}/{k}"] = (HERE / k).read_bytes()
    for k in hashes(HERE / "review"):
        files[f"{loc}/review/{k}"] = (HERE / "review" / k).read_bytes()
    files["source/03-physical.bundle"] = (HERE / "SCIENCE.bundle").read_bytes()
    sub = study(n).relative_to(RER).as_posix()
    programs = [(sub, ROWS[n][1])]
    if n == 19:
        programs.append((GALAXIES.relative_to(RER).as_posix(), "check.py"))
    files["current.py"] = (
        '"""Replay the current observer experiment offline."""\n'
        "from pathlib import Path\nimport subprocess\nimport sys\n\n"
        "root = Path(__file__).resolve().parent\n"
        f"for folder, program in {programs!r}:\n"
        "    study = root / folder\n"
        "    subprocess.run([sys.executable, '-I', '-B', str(study / program)], cwd=study, check=True)\n"
    ).encode()
    decision = audit["row_verdicts"][str(n)]["verdict"]
    files["README.md"] = f"""# {name} · Mamenas–Visser

**Full official criterion {decision}.** [Observer experiment and results]({sub}/README.md) · [Numbered theorems and criterion]({loc}/CLAIMS.md) · [Independent scientific review]({loc}/review/REVIEW.md)

Run `python3 -I -B current.py` from this directory. It replays the registered measurements using the Python standard library. The earlier measurements also replay offline through `observer_records.py`, `premises.py` and `headline.py`. The four bundled Git increments restore the scientific source from the public RER prerequisite. [Clean source and acquisition]({loc}/SOURCE.md) · [Withheld local filing text]({loc}/FILING.md) · [Previous experiments](OBSERVERS.md) · [File fingerprints](MANIFEST.sha256)
""".encode()
    files["MANIFEST.sha256"] = "".join(
        f"{sha256(v).hexdigest()}  {k}\n" for k, v in sorted(files.items())
    ).encode()
    return files


def build():
    record, audit = bound()
    target = HERE / "packages"
    target.mkdir(exist_ok=True)
    archives = {}
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        for n in ROWS:
            p = Path(tmp) / f"OW-{n}.zip"
            earlier.write_zip(p, n, entries(n, record, audit))
            archives[p.name] = file_sha(p)
        for k in archives:
            (Path(tmp) / k).replace(target / k)
    earlier.save(
        HERE / "DELIVERY.json",
        {
            "payload_sha256": audit["payload_sha256"],
            "archives": archives,
            "review": hashes(HERE / "review"),
        },
    )


def check_links(root):
    loc = root / HERE.relative_to(RER)
    docs = [
        root / "README.md",
        loc / "review/REVIEW.md",
        loc / "CLAIMS.md",
        loc / "FILING.md",
        loc / "SOURCE.md",
    ]
    for n in ROWS:
        docs.extend((root / study(n).relative_to(RER)).glob("*.md"))
    docs.extend((root / GALAXIES.relative_to(RER)).glob("*.md"))
    for doc in docs:
        for target in re.findall(r"\]\(([^)\s]+)\)", doc.read_text()):
            url = urlsplit(target.strip("<>"))
            if url.scheme or url.netloc or not url.path:
                continue
            p = (doc.parent / unquote(url.path)).resolve()
            if not p.is_relative_to(root) or not p.is_file():
                raise ValueError(
                    f"Missing citation in {doc.relative_to(root)}: {target}"
                )


def verify():
    _, audit = bound()
    release = earlier.data(HERE / "DELIVERY.json")
    if (
        release["review"] != hashes(HERE / "review")
        or release["payload_sha256"] != audit["payload_sha256"]
    ):
        raise ValueError("Packaged review has changed")
    for n in ROWS:
        name = f"OW-{n}"
        path = HERE / "packages" / (name + ".zip")
        if file_sha(path) != release["archives"][path.name]:
            raise ValueError(f"Different archive {name}")
        with tempfile.TemporaryDirectory() as tmp, ZipFile(path) as archive:
            members = archive.namelist()
            if len(set(members)) != len(members) or any(
                not k.startswith(name + "/")
                or ".." in PurePosixPath(k).parts
                or "\\" in k
                for k in members
            ):
                raise ValueError("Invalid archive member")
            archive.extractall(tmp)
            root = (Path(tmp) / name).resolve()
            lines = (root / "MANIFEST.sha256").read_text().splitlines()
            expected = {k: h for h, k in (line.split("  ", 1) for line in lines)}
            observed = {
                p.relative_to(root).as_posix(): file_sha(p)
                for p in root.rglob("*")
                if p.is_file() and p != root / "MANIFEST.sha256"
            }
            if len(expected) != len(lines) or observed != expected:
                raise ValueError(f"Incomplete archive manifest {name}")
            check_links(root)
            for cmd in (
                "current.py",
                "observer_records.py",
                "premises.py",
                "headline.py",
            ):
                subprocess.run(
                    [sys.executable, "-I", "-B", str(root / cmd)],
                    cwd=root,
                    check=True,
                    timeout=180,
                    stdout=subprocess.DEVNULL,
                )
            print(f"{name} verified from clean extraction.", flush=True)
    return all(r["verdict"] == "SUBMITTABLE" for r in audit["row_verdicts"].values())


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    modes = cli.add_mutually_exclusive_group()
    for name in ("--freeze", "--build", "--require-full"):
        modes.add_argument(name, action="store_true")
    flags = cli.parse_args()
    if flags.freeze:
        earlier.save(HERE / "FROZEN.json", frozen())
    elif flags.build:
        build()
    else:
        full = verify()
        if flags.require_full and not full:
            print("The scientific review holds full credit.", file=sys.stderr)
            raise SystemExit(2)
