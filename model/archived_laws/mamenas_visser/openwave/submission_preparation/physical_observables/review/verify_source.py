"""Restore the four immutable local Git bundles and run the numerical checks from their files."""

import argparse
from hashlib import sha256
import importlib.util
import json
import os
from pathlib import Path
import posixpath
import re
import subprocess
import sys
import tempfile
from urllib.parse import urlsplit

HERE = Path(__file__).resolve().parent
COMMON = HERE.parent
PREP = COMMON.parent
OW = PREP.parent
RER = HERE.parents[6]
STUDIES = {
    "19": "row19_overlap/tagged_volume",
    "26": "row26_stationarity/physical_boundary",
    "27": "row27_metric/common_rulers",
    "28": "row28_level/distributed_records",
}
EXTRA = "row19_overlap/paid_shells"
ROOT = OW / "gravity_geometry"


def file_sha(f):
    return sha256(f.read_bytes()).hexdigest()


def read(p):
    return json.loads(p.read_bytes())


def execute(root, *args, env=None, success=True):
    result = subprocess.run(args, cwd=root, env=env, capture_output=True)
    if (result.returncode == 0) != success:
        raise ValueError(
            (tuple(args), result.returncode, result.stderr.decode()[-800:])
        )
    return result.stdout


def archive_checks(frozen):
    info = importlib.util.spec_from_file_location(
        "physical_release", COMMON / "release.py"
    )
    module = importlib.util.module_from_spec(info)
    info.loader.exec_module(module)
    coord = COMMON.relative_to(RER).as_posix()
    checks = {}
    for key in STUDIES:
        files = module.entries(
            int(key),
            frozen,
            {"row_verdicts": {n: {"verdict": "HOLD"} for n in STUDIES}},
        )
        docs = ["README.md"] + [
            f"{coord}/{path}"
            for path in ["review/REVIEW.md", "CLAIMS.md", "FILING.md", "SOURCE.md"]
        ]
        for folder in [*STUDIES.values(), EXTRA]:
            start = (ROOT / folder).relative_to(RER).as_posix() + "/"
            docs += [
                name
                for name in files
                if name.startswith(start) and name.endswith(".md")
            ]
        links = 0
        for d in docs:
            for target in re.findall(r"\]\(([^)\s]+)\)", files[d].decode()):
                u = urlsplit(target)
                if u.scheme or u.netloc or not u.path:
                    continue
                s = posixpath.normpath(posixpath.join(posixpath.dirname(d), u.path))
                assert s in files and not s.startswith("../"), (d, target)
                links += 1
        checks[key] = dict(documents=len(docs), links=links)
    return checks


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("expected_sha256")
    opts = cli.parse_args()
    frozen = read(COMMON / "FROZEN.json")
    src = read(COMMON / "SOURCE.json")
    commit = src["commit"]
    assert file_sha(COMMON / "FROZEN.json") == opts.expected_sha256
    assert (
        file_sha(PREP / "observer_records/DELIVERY.json")
        == frozen["prior_delivery_sha256"]
    )
    assert (
        file_sha(PREP / "observer_records/package.py")
        == frozen["prerequisite_writer_sha256"]
    )
    for k, h in frozen["prior_archives"].items():
        assert file_sha(PREP / "observer_records/packages" / k) == h
    for k, h in frozen["shared"].items():
        assert file_sha(COMMON / k) == h
    for root, files in [
        (ROOT / STUDIES[n], v) for n, v in frozen["studies"].items()
    ] + [(ROOT / EXTRA, frozen["row19_galaxies"])]:
        for name, h in files.items():
            assert (
                file_sha(root / name)
                == h
                == src["files_sha256"][(root / name).relative_to(RER).as_posix()]
            )
    refs = [
        "mv-gravity-science",
        "mv-gravity-premise-tests",
        "mv-gravity-observer-records",
        "mv-gravity-physical-observables",
    ]
    bundles = [
        PREP / "SCIENCE.bundle",
        PREP / "premise_tests/SCIENCE.bundle",
        PREP / "observer_records/SCIENCE.bundle",
        COMMON / "SCIENCE.bundle",
    ]
    with tempfile.TemporaryDirectory(dir=HERE) as tmp:
        stage = Path(tmp)
        repo = stage / "audit.git"
        execute(stage, "git", "init", "--bare", "--quiet", str(repo))
        upstream = (
            execute(
                RER,
                "git",
                "rev-parse",
                "--path-format=absolute",
                "--git-path",
                "objects",
            )
            .decode()
            .strip()
        )
        env = {
            **os.environ,
            "GIT_ALTERNATE_OBJECT_DIRECTORIES": upstream,
            "GIT_TERMINAL_PROMPT": "0",
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
            "PYTHONDONTWRITEBYTECODE": "1",
        }

        def git(*params):
            return execute(stage, "git", "--git-dir", str(repo), *params, env=env)

        for b, ref in zip(bundles, refs):
            git("bundle", "verify", str(b))
            git("fetch", "--quiet", str(b), f"refs/heads/{ref}:refs/heads/{ref}")
        assert git("rev-parse", "refs/heads/" + refs[-1]).decode().strip() == commit
        assert git("rev-parse", f"{commit}^{{tree}}").decode().strip() == src["tree"]
        git("merge-base", "--is-ancestor", src["prerequisite"], commit)
        deck = stage / "extracted"
        for fn, h in src["files_sha256"].items():
            b = git("show", f"{commit}:{fn}")
            assert sha256(b).hexdigest() == h
            p = deck / fn
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(b)
        sg = deck / ROOT.relative_to(RER)
        commands = [
            (folder, ("replay.py" if n == "26" else "check.py",))
            for n, folder in STUDIES.items()
        ] + [(EXTRA, ("check.py",))]
        runs = {}
        for folder, args in commands:
            val = execute(sg / folder, sys.executable, "-I", "-B", *args, env=env)
            runs[folder] = sha256(val).hexdigest()
        for control in ("ruler", "feedback"):
            execute(
                sg / STUDIES["19"],
                sys.executable,
                "-I",
                "-B",
                "check.py",
                "--mutate",
                control,
                env=env,
                success=False,
            )
        execute(
            sg / EXTRA,
            sys.executable,
            "-I",
            "-B",
            "check.py",
            "--mutate-sign",
            env=env,
            success=False,
        )
        execute(sg / STUDIES["27"], sys.executable, "-I", "-B", "controls.py", env=env)
        restored = execute(
            HERE,
            sys.executable,
            "-B",
            str(HERE / "independent.py"),
            "--gravity",
            str(sg),
            env=env,
        )
        assert json.loads(restored) == read(HERE / "independent-results.json")
    result = dict(
        payload_sha256=opts.expected_sha256,
        source_commit=commit,
        tree=src["tree"],
        source_blobs=len(src["files_sha256"]),
        sha256_four_bundles=[file_sha(b) for b in bundles],
        clean_bounded_replays=runs,
        five_scientific_receipts=True,
        raw_material_alterations_rejected=[
            "cross-only feedback",
            "dimmed range",
            "reversed signed host energy",
            "aligned transport",
            "mislabelled material turn",
        ],
        clean_reviewer_replay_matches=True,
        signed_science_inputs={k: len(v) for k, v in frozen["studies"].items()},
        shared=len(frozen["shared"]),
        paid_shells_inputs=len(frozen["row19_galaxies"]),
        verified_relative_links=archive_checks(frozen),
    )
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
