"""Build and replay the four locally reviewed Mamenas–Visser row dossiers."""

import argparse
from hashlib import sha256
import importlib.util
from pathlib import Path, PurePosixPath
import re
import subprocess
import sys
import tempfile
from urllib.parse import unquote, urlsplit
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
PREVIOUS = HERE.parent / "physical_observables"
_spec = importlib.util.spec_from_file_location(
    "mv_physical_observables_release", PREVIOUS / "release.py"
)
if _spec is None or _spec.loader is None:
    raise ImportError("Cannot load the preceding archive format")
previous = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(previous)

util = previous.earlier
RER = previous.RER
OW = previous.OW
STUDIES = {
    19: ("row19_overlap/stress_balance", "check.py"),
    26: ("row26_stationarity/proper_ball", "replay.py"),
    27: ("row27_metric/source_rays", "check.py"),
    28: ("row28_level/survey_clocks", "check.py"),
}
COMMON = (
    "README.md",
    "CLAIMS.md",
    "UPSTREAM.json",
    "SOURCE.md",
    "SOURCE.json",
    "SCIENCE.bundle",
    "release.py",
)
ENTRY_POINTS = (
    "current.py",
    "physical_observables.py",
    "observer_records.py",
    "premises.py",
    "headline.py",
)


def filing(n):
    return f"OW-{n}/FILING.md"


def study(n):
    return OW / "gravity_geometry" / STUDIES[n][0]


def programs(n):
    tasks = [(study(n), STUDIES[n][1])]
    if n == 28:
        tasks.append((study(n).parent / "level202_gateway", "check.py"))
    return tasks


def frozen():
    latest = util.data(PREVIOUS / "DELIVERY.json")
    return {
        "official_comparison": previous.UPSTREAM,
        "prior_reviewed_payload": latest["payload_sha256"],
        "prior_archives": latest["archives"],
        "shared": {
            k: previous.file_sha(HERE / k)
            for k in (*COMMON, *(filing(n) for n in STUDIES))
        },
        "studies": {str(n): util.digests(study(n)) for n in STUDIES},
        "level202_angular_construction": util.digests(
            study(28).parent / "level202_gateway"
        ),
    }


def bound():
    record = util.data(HERE / "FROZEN.json")
    audit = util.data(HERE / "review/REVIEW.json")
    if record != frozen() or audit["payload_sha256"] != previous.file_sha(
        HERE / "FROZEN.json"
    ):
        raise ValueError("The independent review covers a different payload")
    if set(audit["row_verdicts"]) != {str(n) for n in STUDIES}:
        raise ValueError("Incomplete scientific decision")
    for k, digest in audit.get("checked_files_sha256", {}).items():
        if previous.file_sha(HERE / "review" / k) != digest:
            raise ValueError(f"Changed independent check {k}")
    return record, audit


def disposition(audit, n):
    row = audit["row_verdicts"][str(n)]
    return row["verdict"] if isinstance(row, dict) else row


def entries(n, record, audit):
    name = f"OW-{n}"
    source = PREVIOUS / "packages" / (name + ".zip")
    if previous.file_sha(source) != record["prior_archives"][source.name]:
        raise ValueError(f"Changed predecessor archive {source}")
    with ZipFile(source) as old:
        files = {
            PurePosixPath(k).relative_to(name).as_posix(): old.read(k)
            for k in old.namelist()
        }
    files.pop("MANIFEST.sha256")
    files["PHYSICAL.md"] = files.pop("README.md").replace(
        b"current.py", b"physical_observables.py"
    )
    files["physical_observables.py"] = files.pop("current.py")
    for rel, digest in util.data(HERE / "SOURCE.json")["files_sha256"].items():
        raw = (RER / rel).read_bytes()
        if sha256(raw).hexdigest() != digest:
            raise ValueError(f"Changed scientific source {rel}")
        files[rel] = raw
    loc = HERE.relative_to(RER).as_posix()
    for k in (
        "CLAIMS.md",
        "UPSTREAM.json",
        "SOURCE.md",
        "SOURCE.json",
        "FROZEN.json",
        *(filing(i) for i in STUDIES),
    ):
        files[f"{loc}/{k}"] = (HERE / k).read_bytes()
    for k in util.digests(HERE / "review"):
        files[f"{loc}/review/{k}"] = (HERE / "review" / k).read_bytes()
    files["source/04-active.bundle"] = (HERE / "SCIENCE.bundle").read_bytes()
    rel = study(n).relative_to(RER).as_posix()
    bootstrap = (
        "from pathlib import Path\nimport runpy\nimport sys\n\n"
        "script = Path(sys.argv[1]).resolve()\n"
        "sys.path.insert(0, str(script.parent))\nsys.argv = sys.argv[1:]\n"
        "runpy.run_path(str(script), run_name='__main__')\n"
    )
    files["current.py"] = (
        '"""Replay the current observer measurements and physical comparisons offline."""\n'
        "from pathlib import Path\nimport subprocess\nimport sys\n\n"
        f"runner = {bootstrap!r}\n"
        "root = Path(__file__).resolve().parent\n"
        f"for folder, program in {[(path.relative_to(RER).as_posix(), prog) for path, prog in programs(n)]!r}:\n"
        "    study = root / folder\n"
        "    subprocess.run([sys.executable, '-I', '-B', '-c', runner, str(study / program)], cwd=study, check=True)\n"
    ).encode()
    files["README.md"] = (
        f"# {name} · Mamenas–Visser\n\n"
        f"**Full-credit review — {disposition(audit, n)}.** [Local cell and complete submission text]({loc}/{filing(n)}) · "
        f"[Native experiment, results and controls]({rel}/README.md) · [Independent row decision]({loc}/review/REVIEW.md)\n\n"
        "Run \x60python3 -I -B current.py\x60 here for the current offline replay. Earlier measurements replay with "
        "\x60physical_observables.py\x60, \x60observer_records.py\x60, \x60premises.py\x60 and \x60headline.py\x60. "
        f"[Numbered theorems and scope]({loc}/CLAIMS.md) · [Restore the five Git increments]({loc}/SOURCE.md) · "
        "[Preceding observer measurements](PHYSICAL.md) · [Every file fingerprint](MANIFEST.sha256)\n"
    ).encode()
    files["MANIFEST.sha256"] = "".join(
        f"{sha256(v).hexdigest()}  {k}\n" for k, v in sorted(files.items())
    ).encode()
    return files


def build():
    record, audit = bound()
    out = HERE / "packages"
    out.mkdir(exist_ok=True)
    archives = {}
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        for n in STUDIES:
            z = Path(tmp) / f"OW-{n}.zip"
            util.write_zip(z, n, entries(n, record, audit))
            archives[z.name] = previous.file_sha(z)
        for name in archives:
            (Path(tmp) / name).replace(out / name)
    util.save(
        HERE / "DELIVERY.json",
        {
            "payload_sha256": audit["payload_sha256"],
            "archives": archives,
            "review": util.digests(HERE / "review"),
        },
    )


def links(root):
    loc = root / HERE.relative_to(RER)
    docs = [
        root / "README.md",
        loc / "CLAIMS.md",
        loc / "SOURCE.md",
        loc / "review/REVIEW.md",
    ]
    docs += [loc / filing(n) for n in STUDIES]
    for n in STUDIES:
        for path, _ in programs(n):
            docs += list((root / path.relative_to(RER)).glob("*.md"))
    for doc in docs:
        for ref in re.findall(r"\]\(([^)\s]+)\)", doc.read_text()):
            url = urlsplit(ref.strip("<>"))
            if url.scheme or url.netloc or not url.path:
                continue
            path = (doc.parent / unquote(url.path)).resolve()
            if not path.is_relative_to(root) or not path.is_file():
                raise ValueError(f"{doc.relative_to(root)} links to missing {ref}")


def verify(rows):
    _, audit = bound()
    delivery = util.data(HERE / "DELIVERY.json")
    if (
        delivery["review"] != util.digests(HERE / "review")
        or delivery["payload_sha256"] != audit["payload_sha256"]
    ):
        raise ValueError("Packaged review has changed")
    for n in rows:
        name = f"OW-{n}"
        z = HERE / "packages" / (name + ".zip")
        if previous.file_sha(z) != delivery["archives"][z.name]:
            raise ValueError(f"Different ZIP at {name}")
        with tempfile.TemporaryDirectory() as temp, ZipFile(z) as full:
            paths = full.namelist()
            if len(paths) != len(set(paths)) or any(
                not k.startswith(name + "/")
                or ".." in PurePosixPath(k).parts
                or "\\" in k
                for k in paths
            ):
                raise ValueError("Unsafe or duplicate member")
            full.extractall(temp)
            root = (Path(temp) / name).resolve()
            rows_hash = (root / "MANIFEST.sha256").read_text().splitlines()
            expected = {k: h for h, k in (s.split("  ", 1) for s in rows_hash)}
            got = {
                p.relative_to(root).as_posix(): previous.file_sha(p)
                for p in root.rglob("*")
                if p.is_file() and p != root / "MANIFEST.sha256"
            }
            if got != expected or len(expected) != len(rows_hash):
                raise ValueError("Unverified archive contents")
            links(root)
            for cmd in ENTRY_POINTS:
                subprocess.run(
                    [sys.executable, "-I", "-B", str(root / cmd)],
                    cwd=root,
                    check=True,
                    timeout=60 if cmd == "current.py" else 180,
                    stdout=subprocess.DEVNULL,
                )
            print(
                f"{name} verified after extraction with {len(paths)} members and {len(ENTRY_POINTS)} replays.",
                flush=True,
            )
    return all(disposition(audit, n) == "SUBMITTABLE" for n in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    for flag in ("--freeze", "--build", "--require-full"):
        mode.add_argument(flag, action="store_true")
    parser.add_argument("--row", type=int, choices=STUDIES)
    args = parser.parse_args()
    if args.freeze:
        util.save(HERE / "FROZEN.json", frozen())
    elif args.build:
        build()
    else:
        result = verify([args.row] if args.row else STUDIES)
        if args.require_full and not result:
            print(
                "The independent scientific review holds full credit.", file=sys.stderr
            )
            raise SystemExit(2)
