"""Verify the staged row 4 source and replay its two review checks offline."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
from time import perf_counter
from urllib.request import urlopen
import os


HERE = Path(__file__).resolve().parent
REVIEW = Path("openwave/interval_echo/preparation/acceptance_review")
RELEASE = Path("openwave/interval_echo/row_04/spectroscopy_release")
BRANCH = "refs/heads/preparation/spectroscopy-release"
SOURCE = "e2810645c67ca634a05ea005f84bf95dc922d66d"
PUBLIC_SOURCE = "d1108910a827557d95858d0decd79e579af49b34"
PUBLIC_MANIFEST_SHA256 = "3dd44bc27ea01abeff26e18b00cea7e9e4eca3f0e6d3c86a80f5610feae23cc8"
PARENT = "9ade2801a7d0b5ebe16a9fc01923b93926246833"
BUNDLE = "row_04_source.bundle"
OPENWAVE = "c9b5707ac03285eb4c885115245ac2cd5e90273d"
M10 = Path("openwave/xperiments/m10_oph/research")
PATCHES = ("01-row-04-registration.patch", "02-row-04-reproduction.patch")
BASE_BLOBS = {
    M10 / "m10_roadmap.md": "245d49d772bcc26a060133013fa2a91a871eee5e",
    M10 / "m10_theory_canonical.md": "35e0adeddf4cb735458fdc2686d91b437eeb5548",
}


def digest(data):
    return sha256(data).hexdigest()


def manifest(entries):
    result = {}
    for line in entries.decode().splitlines():
        expected, name = line.split("  ", 1)
        relative = Path(name)
        if (
            len(expected) != 64
            or relative.is_absolute()
            or ".." in relative.parts
            or relative in result
        ):
            raise ValueError(f"Invalid manifest entry: {name}")
        result[relative] = expected
    return result


def run(args, **kwargs):
    return subprocess.check_output([str(a) for a in args], **kwargs)


def checked_files(repository, revision, files, export):
    for path, expected in files.items():
        content = run(["git", "-C", repository, "show", f"{revision}:{path}"])
        if digest(content) != expected:
            raise ValueError(f"Source digest mismatch: {path}")
        output = export / path
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_bytes(content)


def verified_export(repository, directory, review):
    bundle = repository / REVIEW / BUNDLE
    git_path = directory / "git"
    export = directory / "source"
    run(["git", "clone", "--quiet", "--shared", "--no-checkout", repository, git_path])
    subprocess.run(
        ["git", "-C", str(git_path), "bundle", "verify", str(bundle)],
        check=True,
        stdout=subprocess.DEVNULL,
        stderr=subprocess.PIPE,
    )
    run(["git", "-C", git_path, "fetch", "--quiet", bundle, BRANCH])

    def git(*args):
        return run(["git", "-C", git_path, *args])

    if git("rev-parse", "FETCH_HEAD").decode().strip() != SOURCE:
        raise ValueError("The bundle did not resolve to the expected staged source")
    if git("merge-base", PARENT, SOURCE).decode().strip() != PARENT:
        raise ValueError("The restored source does not descend from the public parent")
    lineage = (
        git("log", "--format=%H", "--reverse", f"{PARENT}..{SOURCE}")
        .decode()
        .splitlines()
    )
    bound = git("show", f"{SOURCE}:{RELEASE / 'MANIFEST.sha256'}")
    expected = review["source_manifest"]
    files = manifest(bound)
    if digest(bound) != expected["sha256"] or len(files) != expected["entries"]:
        raise ValueError("Unexpected source-manifest identity")
    checked_files(git_path, SOURCE, files, export)
    return export, len(files), lineage


def public_export(repository, directory):
    data = (HERE / "PUBLIC_SOURCE.sha256").read_bytes()
    if digest(data) != PUBLIC_MANIFEST_SHA256:
        raise ValueError("Unexpected public source manifest digest")
    files = manifest(data)
    inherited = manifest(run([
        "git", "-C", repository, "show", f"{PUBLIC_SOURCE}:{RELEASE / 'MANIFEST.sha256'}"
    ]))
    changed = {path for path in inherited if files[path] != inherited[path]}
    if files.keys() != inherited.keys() or changed != {
        Path("model/candidate_laws/interval_echo/openwave/row_04_spectral/README.md")
    }:
        raise ValueError("The public source changed more than the explanatory README")
    export = directory / "source"
    checked_files(repository, PUBLIC_SOURCE, files, export)
    lineage = run([
        "git", "-C", repository, "log", "--format=%H", "--reverse", f"{PARENT}..{PUBLIC_SOURCE}"
    ]).decode().splitlines()
    return export, len(files), lineage


def verify_platform(staging, platform, source, python, environment, review):
    """Apply both staged patches to the exact public blobs in a temporary repository."""
    platform.mkdir()
    run(["git", "-C", platform, "init", "--quiet"])
    for relative, expected in BASE_BLOBS.items():
        url = f"https://raw.githubusercontent.com/openwave-labs/openwave/{OPENWAVE}/{relative}"
        with urlopen(url, timeout=30) as response:
            contents = response.read(1 << 20)
        blob = run(["git", "-C", platform, "hash-object", "--stdin"], input=contents)
        if blob.decode().strip() != expected:
            raise ValueError(f"Upstream base blob mismatch: {relative}")
        target = platform / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        target.write_bytes(contents)
    run(["git", "-C", platform, "add", "."])
    for patch in PATCHES:
        run(["git", "-C", platform, "apply", "--check", "--index", staging / patch])
        run(["git", "-C", platform, "apply", "--index", staging / patch])
    paths = run(["git", "-C", platform, "ls-files"]).decode().splitlines()
    if not all(str(M10) + "/" in path for path in paths):
        raise ValueError("Unexpected changed path outside the M10 research tree")
    script = platform / M10 / "scripts/m10_5_spectroscopy.py"
    result = json.loads(run([*python, script, source], env=environment))
    if result != review["headline"]:
        raise ValueError("The staged platform script differs from the source headline")
    memo = json.loads(
        run(
            [
                *python,
                platform / M10 / "scripts/m10_5_reference_control.py",
                source,
                "--headline",
                script,
                "--check",
                platform / M10 / "data/m10_5_reference_control.json",
            ],
            env=environment,
        )
    )
    if memo["37"] != review["coherent_flight_control_at_37"]:
        raise ValueError("The staged platform control differs from the source replay")
    return {
        "public_OpenWave_base": OPENWAVE,
        "only_touched_path_export": True,
        "verified_base_blobs": len(BASE_BLOBS),
        "two_patch_application": "passed in order",
        "staged_script_and_control": "matched the frozen evidence",
        "files_after_applying_patches": len(paths),
    }


def replay(repository, check_platform=False, public_source=False):
    begin = perf_counter()
    staging = repository / REVIEW
    review = json.loads((staging / "REVIEW.json").read_text())
    if (
        review["local_row_4_source"] != SOURCE
        or review["public_parent"]["commit"] != PARENT
    ):
        raise ValueError("Unexpected candidate or parent identity")
    package = manifest((staging / "MANIFEST.sha256").read_bytes())
    for name, expected in review["outgoing_files_sha256"].items():
        if (
            package.get(REVIEW / name) != expected
            or digest((staging / name).read_bytes()) != expected
        ):
            raise ValueError(f"Artifact digest mismatch: {name}")
    environment = dict(
        os.environ,
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        VECLIB_MAXIMUM_THREADS="1",
    )
    python = [sys.executable, "-B", "-W", "error"]
    with TemporaryDirectory(prefix="openwave-row-4-") as clean:
        if public_source:
            source, count, lineage = public_export(repository, Path(clean))
        else:
            source, count, lineage = verified_export(repository, Path(clean), review)
        headline = source / RELEASE / "headline.py"
        start = perf_counter()
        computed = json.loads(run([*python, headline, source], env=environment))
        headline_seconds = perf_counter() - start
        if computed != review["headline"]:
            raise ValueError("Headline differs from the frozen local audit")
        start = perf_counter()
        control = json.loads(
            run(
                [
                    *python,
                    staging / "reference_control.py",
                    source,
                    "--headline",
                    headline,
                    "--check",
                    staging / "reference_control.json",
                ],
                env=environment,
            )
        )
        control_seconds = perf_counter() - start
        if control["37"] != review["coherent_flight_control_at_37"]:
            raise ValueError(
                "The changed-law control at exposure 37 differs from the audit"
            )
        platform = (
            verify_platform(
                HERE if public_source else staging, Path(clean) / "platform",
                source, python, environment, review
            )
            if check_platform
            else None
        )
    return {
        "classification": "offline, pre-registration historical reproduction",
        "public_parent": PARENT,
        "proposed_source": PUBLIC_SOURCE if public_source else SOURCE,
        "source_lineage_after_public_parent": lineage,
        "source_manifest_entries_verified": count,
        "bound_release_artifacts_verified": len(review["outgoing_files_sha256"]),
        "headline": computed,
        "coherent_flight_at_37": control["37"],
        "staged_platform_check": platform,
        "wall_seconds": {
            "headline": round(headline_seconds, 3),
            "coherent_control": round(control_seconds, 3),
            "complete_wrapper": round(perf_counter() - begin, 3),
        },
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--repository",
        type=Path,
        default=HERE.parents[1] / "reverse-engineering-reality",
    )
    parser.add_argument(
        "--check-platform",
        action="store_true",
        help="Also fetch only the exact public base blobs and replay both local patches",
    )
    parser.add_argument(
        "--public-source",
        action="store_true",
        help="Replay the nominated public RER commit and the local public-source drafts",
    )
    args = parser.parse_args()
    print(
        json.dumps(
            replay(args.repository.resolve(), args.check_platform, args.public_source),
            indent=2,
            allow_nan=False,
        )
    )


if __name__ == "__main__":
    main()
