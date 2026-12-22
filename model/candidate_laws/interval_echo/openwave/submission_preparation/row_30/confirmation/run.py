"""Replay exposed evidence or open a separately registered prism acquisition."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
import subprocess
import sys
from time import monotonic

import numpy as np


HERE = Path(__file__).resolve().parent
RER = next(
    candidate
    for p in HERE.parents
    for candidate in (p, p / "reverse-engineering-reality")
    if (candidate / "model/candidate_laws/interval_echo").is_dir()
)
sys.path[:0] = [str(HERE.parent), str(RER)]

from confirmation import pipeline, terms  # noqa: E402

RECEIPT = HERE / "development.json"
OFFICIAL_REMOTES = {
    "https://github.com/openwave-labs/openwave",
    "https://github.com/openwave-labs/openwave.git",
    "git@github.com:openwave-labs/openwave.git",
    "ssh://git@github.com/openwave-labs/openwave.git",
}
SOURCE_FILES = (
    "__init__.py",
    "run.py",
    "terms.py",
    "finite_source.py",
    "reader.py",
    "pipeline.py",
    "power.py",
    "adversarial.py",
)


def json_bytes(data):
    return (json.dumps(data, indent=2, allow_nan=False) + "\n").encode("utf-8")


def registration_payload(registered):
    return {
        "official_task_id": registered["official_task_id"],
        "author_frozen_source_commit": registered["author_frozen_source_commit"],
        "confirmation_source_sha256": registered["confirmation_source_sha256"],
        "confirmation_terms_sha256": registered["confirmation_terms_sha256"],
    }


def source_manifest():
    return {p: sha256((HERE / p).read_bytes()).hexdigest() for p in SOURCE_FILES}


def git(repo, *args):
    return subprocess.check_output(
        ["git", "-C", str(repo), *args], text=True, stderr=subprocess.PIPE
    ).strip()


def authorize(path, upstream, remote):
    registered = json.loads(path.read_bytes())
    task_id = registered.get("official_task_id")
    public_commit = registered.get("public_preregistration_commit")
    if not isinstance(task_id, str) or re.fullmatch(r"M10\.\d+", task_id) is None:
        raise ValueError(
            "An official prospective task identifier is required before acquisition"
        )
    if (
        not isinstance(public_commit, str)
        or re.fullmatch(r"[0-9a-f]{40}", public_commit) is None
    ):
        raise ValueError(
            "An immutable public registration commit is required before acquisition"
        )
    if (
        upstream is None
        or git(upstream, "remote", "get-url", remote) not in OFFICIAL_REMOTES
    ):
        raise ValueError(
            "Supply the locally fetched official OpenWave registration source"
        )
    refs = git(
        upstream, "for-each-ref", "--contains", public_commit, f"refs/remotes/{remote}"
    )
    if not refs:
        raise ValueError(
            "The registration commit is absent from the fetched official history"
        )
    package = registration_payload(registered)
    pinned = package["author_frozen_source_commit"]
    if (
        re.fullmatch(r"[0-9a-f]{40}", pinned) is None
        or git(RER, "rev-parse", "HEAD") != pinned
    ):
        raise ValueError("The active author source is not the exact frozen commit")
    if source_manifest() != package["confirmation_source_sha256"]:
        raise ValueError("Confirmation source differs from the registered hashes")
    terms_doc = path.resolve().parent / "TASK_DRAFT.md"
    if (
        sha256(terms_doc.read_bytes()).hexdigest()
        != package["confirmation_terms_sha256"]
    ):
        raise ValueError(
            "The consented local task terms differ from the registered version"
        )
    task_path = registered["official_task_path"]
    if not re.fullmatch(
        r"openwave/xperiments/m10_oph/research/tasks/m10_\d+_task_details\.md",
        task_path,
    ):
        raise ValueError("Unexpected registered OpenWave task path")
    task = git(upstream, "show", public_commit + ":" + task_path)
    digest = sha256(json_bytes(package)).hexdigest()
    if digest not in task or task_id not in task:
        raise ValueError(
            "The public task does not bind the exact confirmation manifest"
        )
    subprocess.run(
        [
            "git",
            "-C",
            str(RER),
            "diff",
            "--exit-code",
            "--quiet",
            pinned,
            "--",
            "model",
        ],
        check=True,
    )
    return registered


def print_results(result):
    for key, gate in result["gates"].items():
        print(key, json.dumps(gate, sort_keys=True))
    print("All signed-count bank digest", result["raw_count_sha256"])


def replay_raw(directory):
    known = json.loads((directory / "result.json").read_bytes())
    notices = json.loads((directory / "source_audit.json").read_bytes())
    enrolled = terms.arms(known["development"])
    banks = {}
    for arm in enrolled:
        with np.load(directory / (arm.key + ".npz"), allow_pickle=False) as raw:
            banks[arm.key] = dict(raw)
    checked = pipeline.analyze(enrolled, banks, notices)
    if checked != known:
        raise ValueError("Raw count replay differs from the archived result")
    return checked


def record_held(arguments):
    if arguments.registration is None:
        raise ValueError("The unopened cohort requires an exact registered source")
    registered = authorize(arguments.registration, arguments.openwave, arguments.remote)
    output = arguments.acquire.resolve()
    output.mkdir(parents=True, exist_ok=False)
    (output / "registration.json").write_bytes(json_bytes(registered))
    enrolled = terms.arms(False)
    banks, notices = {}, {}
    for arm in enrolled:
        try:
            banks[arm.key], notices[arm.key] = pipeline.acquire_arm(arm)
        except (ArithmeticError, AssertionError, ValueError) as exc:
            (output / "execution_failure.json").write_bytes(
                json_bytes(
                    {
                        "arm": arm.key,
                        "error_type": type(exc).__name__,
                        "detail": str(exc),
                    }
                )
            )
            raise
        with (output / (arm.key + ".npz")).open("xb") as sink:
            np.savez_compressed(sink, **banks[arm.key])
    (output / "source_audit.json").write_bytes(json_bytes(notices))
    try:
        result = pipeline.analyze(enrolled, banks, notices)
    except pipeline.reader.Refused as exc:
        (output / "refusal.json").write_bytes(
            json_bytes({"scientific_refusal": str(exc)})
        )
        raise
    (output / "result.json").write_bytes(json_bytes(result))
    print_results(result)
    if not all(gate.get("passes", True) for gate in result["gates"].values()):
        raise SystemExit(1)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--check",
        action="store_true",
        help="Regenerate and check exposed development results",
    )
    mode.add_argument(
        "--write-development",
        action="store_true",
        help="Freeze a new development receipt once",
    )
    mode.add_argument(
        "--export-development",
        type=Path,
        help="Regenerate every original development count",
    )
    mode.add_argument(
        "--replay-raw", type=Path, help="Decode a complete archived count bundle"
    )
    mode.add_argument(
        "--audit-gates",
        action="store_true",
        help="Run planted and adverse observer inputs",
    )
    mode.add_argument(
        "--power",
        action="store_true",
        help="Check eligibility and power from geometry only",
    )
    mode.add_argument(
        "--source-manifest",
        action="store_true",
        help="Print the confirmation filename hashes",
    )
    mode.add_argument(
        "--acquire",
        type=Path,
        help="Acquire the prospective arms only from an exact public registration",
    )
    parser.add_argument("--registration", type=Path)
    parser.add_argument("--openwave", type=Path)
    parser.add_argument("--remote", default="origin")
    args = parser.parse_args()
    if args.acquire:
        record_held(args)
        return
    if args.replay_raw:
        print_results(replay_raw(args.replay_raw))
        return
    if args.source_manifest:
        print(json_bytes(source_manifest()).decode(), end="")
        return
    if args.power:
        from confirmation import power

        print(json_bytes(power.check()).decode(), end="")
        return
    if args.audit_gates:
        from confirmation import adversarial

        print(json_bytes(adversarial.run()).decode(), end="")
        return

    start = monotonic()
    enrolled = terms.arms(True)
    banks, notices = pipeline.acquire(enrolled)
    result = pipeline.analyze(enrolled, banks, notices)
    if args.write_development:
        with RECEIPT.open("xb") as sink:
            sink.write(json_bytes(result))
    else:
        known = json.loads(RECEIPT.read_bytes())
        if known != result:
            raise ValueError("The exposed count banks or scientific results differ")
        if args.export_development:
            output = args.export_development
            output.mkdir(parents=True, exist_ok=False)
            for key, bank in banks.items():
                with (output / (key + ".npz")).open("xb") as sink:
                    np.savez_compressed(sink, **bank)
            (output / "source_audit.json").write_bytes(json_bytes(notices))
            (output / "result.json").write_bytes(json_bytes(result))
    print_results(result)
    print(f"Exposed model replay seconds {monotonic() - start:.3f}")


if __name__ == "__main__":
    main()
