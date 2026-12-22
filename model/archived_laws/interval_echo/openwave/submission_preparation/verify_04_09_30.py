"""Offline custody, candidate and scratch-platform checks for the three local submissions."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
BASE = "c9b5707ac03285eb4c885115245ac2cd5e90273d"
RESEARCH = Path("openwave/xperiments/m10_oph/research")


def require(condition, error):
    if not condition:
        raise ValueError(error)


def command(args, **kwargs):
    return subprocess.check_output([str(v) for v in args], **kwargs)


def git(repo, *args):
    return command(["git", "-C", repo, *args])


def checksum(path):
    return sha256(path.read_bytes()).hexdigest()


def custody(row):
    index = row / ("SHA256SUMS" if row.name == "row_04" else "MANIFEST.sha256")
    bound = set()
    for line in index.read_text().splitlines():
        digest, name = line.split("  ", 1)
        p = (row / name).resolve()
        require(
            p.is_relative_to(row) and name not in bound and checksum(p) == digest,
            f"{row.name} checksum mismatch {name}",
        )
        bound.add(name)
    observed = {
        p.relative_to(row).as_posix()
        for p in row.rglob("*")
        if p.is_file() and "__pycache__" not in p.parts and p.name != ".DS_Store"
    }
    aliases = {"SHA256SUMS", "MANIFEST.sha256"}
    require(
        observed - aliases == bound - aliases,
        f"{row.name} manifest coverage differs: {sorted((observed ^ bound) - aliases)}",
    )
    if (row / "SHA256SUMS").is_file() and (row / "MANIFEST.sha256").is_file():
        require(
            (row / "SHA256SUMS").read_bytes() == (row / "MANIFEST.sha256").read_bytes(),
            "Custody lists disagree",
        )
    return len(bound)


def public_spectroscopy(destination=None):
    expected = {}
    for line in (HERE / "row_04/PUBLIC_SOURCE.sha256").read_text().splitlines():
        digest, name = line.split("  ", 1)
        expected[name] = digest
    with ZipFile(HERE / "row_04_source.zip") as included:
        require(
            sorted(included.namelist()) == sorted(expected),
            "Row 4 public source inventory differs",
        )
        for name, digest in expected.items():
            require(
                sha256(included.read(name)).hexdigest() == digest,
                f"Row 4 public source bytes differ for {name}",
            )
        if destination is not None:
            included.extractall(destination)
    print(
        f"Row 4 public source export: {len(expected)} bound files verified.", flush=True
    )


def local_measurements(row, packet, checkout, python, env):
    """Run separate, unregistered research with the candidate's native source."""
    research = row / "local_research"
    independent = row / ("reservoir_read" if row.name == "row_09" else "independent_read")
    for path in independent.iterdir():
        if path.suffix in {".py", ".lean", ".json"}:
            require(checksum(path) == checksum(HERE / "review_09_30_local" / path.name),
                    f"Row-local copy of the independent audit differs for {path.name}")
    if row.name == "row_09":
        command([python, "-IBWerror", row / "full_band/read.py"], env=env)
        command([python, "-IBWerror", row / "full_band/test_read.py"], env=env)
        command([python, "-BWerror", independent / "full_band_audit.py", row], env=env)
        command([python, "-IBWerror", research / "verify.py", research / "records.json.gz"], env=env)
        command([python, "-BWerror", research / "audit.py", "--rer", checkout], env=env)
        herald = command([python, "-BWerror", research / "herald.py", "--rer", checkout], env=env)
        require(json.loads(herald) == json.loads((research / "herald.json").read_bytes()),
                "Native parent preparation or its directed error certificate differs")
        command([python, "-BWerror", independent / "bath_only.py", checkout, "--compile-reader"], env=env)
    else:
        # The replay discovers the native model and the frozen confirmation
        # modules beside it. Only the disposable checkout gets this overlay.
        staged = packet / "local_research"
        shutil.copytree(research, staged)
        command([python, "-IBWerror", staged / "run.py", "--negative"], env=env)
        command([python, "-IBWerror", staged / "run.py", "--reacquire"], env=env)
        command([python, "-IBWerror", staged / "check_counts.py"], env=env)
        command([python, "-IBWerror", independent / "prism_audit.py", staged], env=env)
    print(f"{row.name} local observer records and controls verified", flush=True)


def source(room, row, base, python, full):
    record = json.loads((row / "release/SOURCE.json").read_bytes())
    checkout = room / row.name
    command(["git", "clone", "-q", "--shared", "--no-checkout", base, checkout])
    bundle = row / "release" / record["bundle_file"]
    require(
        checksum(bundle) == record["bundle_sha256"], "Candidate bundle checksum differs"
    )
    git(checkout, "bundle", "verify", bundle)
    git(checkout, "fetch", "-q", bundle, record["bundle_reference"])
    git(
        checkout,
        "sparse-checkout",
        "set",
        "model",
        "openwave/interval_echo",
        "Lean/Screen",
        "Lean/SourceLaw",
        "docs",
    )
    git(checkout, "checkout", "-q", "--detach", "FETCH_HEAD")
    sha = git(checkout, "rev-parse", "HEAD").decode().strip()
    require(
        sha == record["candidate"]
        and git(checkout, "rev-parse", "HEAD^").decode().strip()
        == record["prerequisite"],
        "Wrong candidate or public parent",
    )
    require(
        git(checkout, "rev-parse", "HEAD^{tree}").decode().strip() == record["tree"],
        "Wrong frozen tree",
    )
    packet = checkout / record["author_packet_path"]
    folders = [
        "confirmation",
        "development_headline",
        "parent_preparation" if row.name == "row_09" else "source_preparation",
    ]
    if row.name == "row_09":
        folders.append("clock_resolution")
    for folder in folders:
        for file in sorted((row / folder).rglob("*")):
            if (
                file.is_file()
                and "__pycache__" not in file.parts
                and file.name != ".DS_Store"
            ):
                rel = file.relative_to(row)
                require(
                    file.read_bytes() == (packet / rel).read_bytes(),
                    f"Frozen {rel} differs",
                )
    for name in (
        "PREREG.json",
        "PIN.md",
        "TASK_DRAFT.md",
        "DESIGN.md",
        "CLAUSES.md",
        "CONTROLS.md",
    ):
        require(
            (packet / name).read_bytes() == (row / name).read_bytes(),
            f"Frozen terms differ for {name}",
        )
    if full:
        env = os.environ | dict.fromkeys(
            ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"), "1"
        )
        supplement = (
            "parent_preparation" if row.name == "row_09" else "source_preparation"
        )
        calculated = json.loads(
            command(
                [
                    python,
                    "-IBWerror",
                    packet / supplement / "read.py",
                    "--source",
                    checkout,
                ],
                env=env,
            )
        )
        require(
            calculated
            == json.loads((packet / supplement / "records.json").read_bytes()),
            "Native preparation replay differs",
        )
        banks = room / (row.name + "-banks")
        banks.mkdir()
        with ZipFile(row / "release/development-banks.zip") as data:
            for entry in data.infolist():
                require(
                    entry.filename == Path(entry.filename).name,
                    "Archive contains nested or absolute path",
                )
            data.extractall(banks)
        runner = packet / "confirmation/run.py"
        if row.name == "row_09":
            rec = json.loads((packet / "confirmation/development.json").read_bytes())[
                "regeneration"
            ]
            for name, rule in rec.items():
                file = banks / Path(rule["subcommand"][-1]).name
                require(
                    checksum(file) == rule["complete_tape_sha256"],
                    "Joined record bank changed",
                )
                if name in ("4", "9"):
                    command(
                        [
                            python,
                            "-BWerror",
                            runner,
                            "--rer",
                            checkout,
                            "verify",
                            file,
                        ],
                        env=env,
                    )
        else:
            command([python, "-IBWerror", runner, "--replay-raw", banks], env=env)
            command([python, "-IBWerror", runner, "--audit-gates"], env=env)
        flag = "--compare-source" if row.name == "row_09" else "--rer"
        command(
            [
                python,
                "-BWerror",
                row / "replay.py",
                flag,
                checkout,
                "--full",
                "--python",
                python,
            ],
            env=env,
        )
        local_measurements(row, packet, checkout, python, env)
    print(f"{row.name} clean candidate {sha}", flush=True)
    return checkout


def platform(room, upstream):
    checkout = room / "openwave"
    command(["git", "clone", "-q", "--shared", "--no-checkout", upstream, checkout])
    git(checkout, "sparse-checkout", "set", str(RESEARCH))
    git(checkout, "checkout", "-q", "--detach", BASE)
    base_matrix = git(checkout, "show", f"{BASE}:MODELS.md")
    for row, patch in [
        ("row_04", "01-row-04-registration.patch"),
        ("row_09", "release/01-registration.patch"),
        ("row_30", "release/01-registration.patch"),
        ("row_04", "02-row-04-reproduction.patch"),
        ("row_09", "release/02-development-reproduction.patch"),
        ("row_30", "release/02-development-reproduction.patch"),
    ]:
        path = HERE / row / patch
        git(checkout, "apply", "--check", path)
        git(checkout, "apply", path)
    require(
        (checkout / "MODELS.md").read_bytes() == base_matrix,
        "The rehearsal changed the official matrix",
    )
    for n, slug, id in [(9, "decay", 6), (30, "prism", 7)]:
        row = HERE / f"row_{n:02}"
        task = checkout / RESEARCH / f"tasks/m10_{id}_task_details.md"
        regs = json.loads(
            (row / "release/AUTHOR_REGISTRATION_TEMPLATE.json").read_bytes()
        )
        if n == 9:
            require(
                checksum(task) == regs["confirmation"]["official_task_sha256"],
                "Row 9 task/template digest differs",
            )
        else:
            keys = (
                "official_task_id",
                "author_frozen_source_commit",
                "confirmation_source_sha256",
                "confirmation_terms_sha256",
            )
            payload = {key: regs[key] for key in keys}
            require(
                sha256((json.dumps(payload, indent=2) + "\n").encode()).hexdigest()
                in task.read_text(),
                "Row 30 task/manifest binding differs",
            )
        official = checkout / RESEARCH / f"scripts/m10_{id}_{slug}.py"
        expected = json.loads((row / "release/PLATFORM_REPLAY.json").read_bytes())[
            "stdout_sha256"
        ]
        require(
            sha256(command([sys.executable, "-IBWerror", official])).hexdigest()
            == expected,
            "Staged scientific output differs",
        )
    print(
        "All six patch stages apply. Both staged development readers reproduce their settled outputs."
    )


def main():
    opts = argparse.ArgumentParser(description=__doc__)
    opts.add_argument(
        "--rer",
        type=Path,
        help="Local RER Git checkout containing the public prerequisite",
    )
    opts.add_argument(
        "--platform",
        type=Path,
        help="Local OpenWave Git checkout containing the official base",
    )
    opts.add_argument(
        "--python",
        type=Path,
        default=Path(sys.executable),
        help="RER Python for native and full reads",
    )
    opts.add_argument(
        "--full",
        action="store_true",
        help="Replay the recorded local measurements and controls, and regenerate exposed historical banks",
    )
    args = opts.parse_args()
    require(not args.full or args.rer, "--full requires --rer")
    for name in ("row_04", "row_09", "row_30"):
        row = HERE / name
        print(f"{name}: {custody(row)} manifest entries verified", flush=True)
        if name != "row_04":
            command([sys.executable, "-IBWerror", row / "headline.py"])
    print(f"Independent review: {custody(HERE / 'review_09_30_local')} manifest entries verified", flush=True)
    with TemporaryDirectory() as plain:
        room = Path(plain)
        public_spectroscopy(room / "spectroscopy" if args.full else None)
        if args.full:
            command(
                [
                    args.python.absolute(),
                    "-BWerror",
                    HERE / "row_04/headline.py",
                    room / "spectroscopy",
                ]
            )
        if args.rer:
            rer = args.rer.resolve()
            python = args.python.absolute()
            command(
                [
                    python,
                    "-BWerror",
                    HERE / "row_04/replay.py",
                    "--repository",
                    rer,
                    "--public-source",
                ]
            )
            for name in ("row_09", "row_30"):
                source(room, HERE / name, rer, python, args.full)
        if args.platform:
            platform(room, args.platform.resolve())
    print("Local verification passed.")


if __name__ == "__main__":
    main()
