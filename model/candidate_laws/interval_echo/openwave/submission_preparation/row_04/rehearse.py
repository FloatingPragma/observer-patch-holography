"""Exercise the exact historical Row 4 drafts in a disposable full platform checkout."""

import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter

import networkx
import numpy
import scipy

import replay


HERE = Path(__file__).resolve().parent
M10 = replay.M10
HEADLINE = M10 / "scripts/m10_5_spectroscopy.py"
CONTROL = M10 / "scripts/m10_5_reference_control.py"
CONTROL_BANK = M10 / "data/m10_5_reference_control.json"
SOURCE_MANIFEST = M10 / "data/m10_5_public_source.sha256"
TASK = M10 / "tasks/m10_5_task_details.md"
MODULE = "model.candidate_laws.interval_echo.openwave.row_04_spectral"
BASE = replay.OPENWAVE


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def git(repository, *args, **kwargs):
    return replay.run(["git", "-C", repository, *args], **kwargs).decode().strip()


def timed(command, cwd, env):
    start = perf_counter()
    result = subprocess.run(command, cwd=cwd, env=env, capture_output=True, check=False)
    receipt = {
        "command": [str(part) for part in command],
        "exit_code": result.returncode,
        "seconds": round(perf_counter() - start, 3),
        "stdout": result.stdout.decode().strip(),
        "stderr": result.stderr.decode().strip(),
        "stdout_sha256": sha256(result.stdout).hexdigest(),
    }
    if result.returncode:
        raise ArithmeticError(receipt)
    return receipt


def snapshot():
    terms_file = HERE / "PREREG.json"
    terms = json.loads(terms_file.read_bytes())
    for name, expected in terms["packet_files_sha256"].items():
        if digest(HERE / name) != expected:
            raise ValueError(f"Locally frozen terms changed at {name}")
    if terms["OpenWave_base"] != BASE or terms["RER_source"] != replay.PUBLIC_SOURCE:
        raise ValueError("Unexpected replay source versions")
    return terms_file, terms


def run(source, platform_repository):
    terms_file, terms = snapshot()
    archive = replay.manifest((HERE / "PUBLIC_SOURCE.sha256").read_bytes())
    for name, expected in archive.items():
        if digest(source / name) != expected:
            raise ValueError(f"The proposed source differs at {name}")

    environment = dict(
        os.environ, OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1", MKL_NUM_THREADS="1",
    )
    python = [sys.executable, "-B", "-W", "error"]
    with TemporaryDirectory(prefix="oph-row-4-platform-") as clean:
        tree = Path(clean) / "OpenWave"
        replay.run(["git", "clone", "--quiet", "--shared", "--no-checkout", "--",
                    platform_repository, tree])
        git(tree, "checkout", "--quiet", "--detach", BASE)
        if git(tree, "rev-parse", "HEAD") != BASE or git(tree, "status", "--porcelain"):
            raise ValueError("Expected a clean full checkout of the actual OpenWave base")

        first, second = (HERE / patch for patch in replay.PATCHES)
        git(tree, "apply", "--check", "--index", first)
        git(tree, "apply", "--index", first)
        registration_paths = git(tree, "diff", "--cached", "--name-only").splitlines()
        if TASK.as_posix() not in registration_paths or (tree / HEADLINE).exists():
            raise ValueError("Local task step must create the task before the reproduction")
        if digest(tree / SOURCE_MANIFEST) != digest(HERE / "PUBLIC_SOURCE.sha256"):
            raise ValueError("Platform task inventory differs from the nominated source")
        git(tree, "-c", "user.name=Local Row 4 rehearsal", "-c", "user.email=local@example.invalid",
            "commit", "--quiet", "-m", "Apply draft task terms for local historical rehearsal")
        registration = git(tree, "rev-parse", "HEAD")
        registration_tree = git(tree, "rev-parse", "HEAD^{tree}")

        git(tree, "apply", "--check", "--index", second)
        git(tree, "apply", "--index", second)
        git(tree, "diff", "--cached", "--check")
        reproduction_paths = git(tree, "diff", "--cached", "--name-only").splitlines()
        if not all(path.startswith(f"{M10}/") for path in registration_paths + reproduction_paths):
            raise ValueError("A rehearsal patch escapes the M10 research tree")
        for name, expected in terms["platform_added_files_sha256"].items():
            if digest(tree / name) != expected:
                raise ValueError(f"The staged file differs from the packet at {name}")

        canonical = git(tree, "show", f"{BASE}:MODELS.md")
        if canonical != (tree / "MODELS.md").read_text().strip():
            raise ValueError("The rehearsal touched the official score")
        commands = {
            "staged_headline": timed([*python, str(HEADLINE), str(source)], tree, environment),
            "staged_control": timed(
                [*python, str(CONTROL), str(source), "--headline", str(HEADLINE),
                 "--check", str(CONTROL_BANK)], tree, environment
            ),
        }
        second_run = timed([*python, str(HEADLINE), str(source)], tree, environment)
        assert commands["staged_headline"]["stdout_sha256"] == second_run["stdout_sha256"]
        reference = json.loads((HERE / "PUBLIC_REPLAY.json").read_bytes())
        result = json.loads(commands["staged_headline"]["stdout"])
        control_at_37 = json.loads(commands["staged_control"]["stdout"])["37"]
        if result != reference["headline"] or control_at_37 != reference["coherent_flight_at_37"]:
            raise ArithmeticError("Exact staged scripts differ from the known historical findings")
        for leaf in ("provenance.menu", "provenance.terminal", "phase_reader", "donor_release"):
            commands[leaf] = timed(
                [*python, "-m", f"{MODULE}.{leaf}"], source, environment
            )
        window = timed(
            [*python, str(HERE / "audit_window.py"), str(source), "--check",
             str(HERE / "WINDOW.json")], tree, environment
        )
        del window["stdout"]
        commands["independent_late_window"] = window
        result_tree = git(tree, "write-tree")

    return {
        "classification": "local rehearsal of historical reproduction on actual OpenWave checkout",
        "prior_outcomes_known": True,
        "upstream_registration": None,
        "upstream_execution_receipt": None,
        "official_score_changed": False,
        "OpenWave_base": BASE,
        "RER_source": replay.PUBLIC_SOURCE,
        "public_source_files_checked": len(archive),
        "PREREG_sha256": digest(terms_file),
        "local_task_commit": registration,
        "local_task_tree": registration_tree,
        "local_reproduction_tree": result_tree,
        "local_task_commit_precedes_local_stage_and_run": True,
        "local_registration_diff_paths": registration_paths,
        "local_reproduction_diff_paths": reproduction_paths,
        "inputs_and_drafts_sha256": terms["packet_files_sha256"],
        "platform_manifest_sha256": terms["packet_files_sha256"]["PUBLIC_SOURCE.sha256"],
        "environment": {"python": platform.python_version(), "numpy": numpy.__version__,
                        "scipy": scipy.__version__, "networkx": networkx.__version__,
                        "system": f"{platform.system()} {platform.machine()}",
                        "numeric_threads": 1},
        "identical_repeat_headline_stdout_sha256": second_run["stdout_sha256"],
        "commands": commands,
        "result": result,
        "coherent_flight_control_at_37": control_at_37,
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("platform_repository", type=Path)
    cli.add_argument("--record", type=Path)
    args = cli.parse_args()
    result = run(args.source.resolve(), args.platform_repository.resolve())
    if args.record:
        with args.record.open("x") as output:
            json.dump(result, output, indent=2, allow_nan=False)
            output.write("\n")
    print(json.dumps(
        {k: v for k, v in result.items() if k != "commands"}, indent=2, allow_nan=False
    ))


if __name__ == "__main__":
    main()
