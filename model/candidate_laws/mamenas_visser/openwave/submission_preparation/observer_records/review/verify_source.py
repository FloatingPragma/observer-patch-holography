"""Verify the frozen source, assemble four clean studies and redo both independent and producer reductions."""

import hashlib
import importlib.util
import posixpath
import re
from urllib.parse import urlsplit
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile

REVIEW = Path(__file__).resolve().parent
COMMON = REVIEW.parent
PREP = COMMON.parent
RER = REVIEW.parents[6]
G = PREP.parent / "gravity_geometry"
EXPECTED = "444407a7e1f47b6e333e5b524cb05acf24541abf698ef4cb8d127ce6c2076ff2"
ROWS = {
    "19": ("row19_overlap/source_work", "headline.py"),
    "26": ("row26_stationarity/regional_capacity", "replay.py"),
    "27": ("row27_metric/arrival_records", "check.py"),
    "28": ("row28_level/receiver_capacity", "check.py"),
}


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def run(cwd, *args, env=None):
    p = subprocess.run(
        args, cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env
    )
    if p.returncode:
        raise RuntimeError(
            f"{args!r} exited {p.returncode}: {p.stderr.decode()[-1000:]}"
        )
    return p.stdout


def archive_links(payload):
    canonical = COMMON.relative_to(RER).as_posix()
    spec = importlib.util.spec_from_file_location(
        "reviewed_archive_builder", COMMON / "package.py"
    )
    builder = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(builder)
    # Inspect each row's own public-facing index, every new methods document,
    # and the signed combined review at its canonical internal location.
    reports = {}
    for row in ROWS:
        vote = {"row_verdicts": {n: {"verdict": "HOLD"} for n in ROWS}}
        members = builder.entries(int(row), payload, vote)
        docs = ["README.md", f"{canonical}/review/REVIEW.md"]
        docs += [f"{canonical}/{f}" for f in ("CLAUSES.md", "SOURCE.md", "PR_DRAFT.md")]
        for folder, _ in ROWS.values():
            prefix = str((G / folder).relative_to(RER))
            docs += [
                k for k in members if k.startswith(prefix + "/") and k.endswith(".md")
            ]
        num = 0
        for name in docs:
            for link in re.findall(r"\]\(([^)\s]+)\)", members[name].decode()):
                url = urlsplit(link)
                if url.scheme or url.netloc or not url.path:
                    continue
                resolved = posixpath.normpath(
                    posixpath.join(posixpath.dirname(name), url.path)
                )
                assert not resolved.startswith("../") and resolved in members, (
                    row,
                    name,
                    link,
                )
                num += 1
        reports[row] = dict(
            materialized_members=len(members),
            documents=len(docs),
            existing_relative_links=num,
        )
    return reports


def main():
    manifest = (COMMON / "PAYLOAD.json").read_bytes()
    assert sha(manifest) == EXPECTED
    data = json.loads(manifest)
    source = json.loads((COMMON / "SOURCE.json").read_bytes())
    for f, checksum in data["shared"].items():
        assert sha((COMMON / f).read_bytes()) == checksum
    for f, checksum in data["prerequisite_archives"].items():
        assert sha((PREP / "premise_tests/packages" / f).read_bytes()) == checksum
    assert sha((PREP / "build_downloads.py").read_bytes()) == data["zip_writer_sha256"]
    for row, files in data["rows"].items():
        root = G / ROWS[row][0]
        assert set(files) == {
            p.name for p in root.iterdir() if p.is_file() and not p.name.startswith(".")
        }
        for f, checksum in files.items():
            path = root / f
            assert (
                sha(path.read_bytes())
                == checksum
                == source["files_sha256"][str(path.relative_to(RER))]
            )
    bundles = [
        (PREP / "SCIENCE.bundle", "mv-gravity-science"),
        (PREP / "premise_tests/SCIENCE.bundle", "mv-gravity-premise-tests"),
        (COMMON / "SCIENCE.bundle", "mv-gravity-observer-records"),
    ]
    with tempfile.TemporaryDirectory(dir=REVIEW) as tmp:
        stage = Path(tmp)
        repo = stage / "read.git"
        run(stage, "git", "init", "--bare", "--quiet", str(repo))
        # The local object directory supplies the public prerequisite. No remote ref is used.
        obj = (
            run(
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
            "GIT_ALTERNATE_OBJECT_DIRECTORIES": obj,
            "GIT_TERMINAL_PROMPT": "0",
            "PYTHONDONTWRITEBYTECODE": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
        }

        def git(*args):
            return run(stage, "git", "--git-dir", str(repo), *args, env=env)

        for key, (bundle, ref) in zip(
            ("00-gravity.bundle", "01-premises.bundle", "02-observers.bundle"), bundles
        ):
            assert sha(bundle.read_bytes()) == data["bundles"][key]
            git("bundle", "verify", str(bundle))
            git("fetch", "--quiet", str(bundle), f"refs/heads/{ref}:refs/heads/{ref}")
        commit = source["commit"]
        assert git("rev-parse", source["ref"]).decode().strip() == commit
        assert git("rev-parse", f"{commit}^{{tree}}").decode().strip() == source["tree"]
        git("merge-base", "--is-ancestor", source["prerequisite"], commit)
        increments = int(
            git("rev-list", "--count", source["prerequisite"] + ".." + commit)
        )
        source_paths = source["files_sha256"]
        required = set(source_paths)
        required.add(str((G / "row28_level/bao-cmb-columns.txt.gz").relative_to(RER)))
        clean = stage / "source"
        for f in required:
            raw = git("show", f"{commit}:{f}")
            if f in source_paths:
                assert sha(raw) == source_paths[f]
            dest = clean / f
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(raw)
        frozen_g = clean / G.relative_to(RER)
        checks = {}
        for row, (study, command) in ROWS.items():
            out = run(frozen_g / study, sys.executable, "-I", "-B", command, env=env)
            checks[row] = dict(command=command, exit=0, stdout_sha256=sha(out))
        out = run(
            REVIEW,
            sys.executable,
            "-B",
            str(REVIEW / "independent.py"),
            "--gravity",
            str(frozen_g),
            env=env,
        )
        reconstructed = json.loads(out)
        official = json.loads((REVIEW / "independent-results.json").read_bytes())
        # The optional USB readback writes the 16 original file hashes to the receipt.
        assert len(official["row28"].pop("input_usb_sha256")) == 16
        assert reconstructed["row28"].pop("input_usb_sha256") == {}
        assert reconstructed == official
    print(
        json.dumps(
            dict(
                payload_sha256=EXPECTED,
                source_commit=commit,
                source_tree=source["tree"],
                scientific_commits_over_prerequisite=increments,
                source_sha256=source["bundle_sha256"],
                distinct_source_files=len(source_paths),
                reread_prior_blobs=len(required) - len(source_paths),
                binaries=data["bundles"],
                final_preparation_read=[
                    "README.md",
                    "CLAUSES.md",
                    "PR_DRAFT.md",
                    "SOURCE.md",
                ],
                row_file_counts={k: len(v) for k, v in data["rows"].items()},
                shared=len(data["shared"]),
                previous_owner_archives=len(data["prerequisite_archives"]),
                clean_producer_replay=checks,
                row_archive_links=archive_links(data),
                clean_independent_from_Git_matches_original=True,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
