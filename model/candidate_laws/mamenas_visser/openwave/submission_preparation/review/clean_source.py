"""Verify the scientific bundle, then recompute in an empty directory from its blobs."""

import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
RER = HERE.parents[5]
BOUND = HERE.parent / "SCIENCE.json"
BUNDLE = HERE.parent / "SCIENCE.bundle"


def sha(data):
    return hashlib.sha256(data).hexdigest()


def main():
    manifest = json.loads(BOUND.read_text())
    if sha(BUNDLE.read_bytes()) != manifest["bundle_sha256"]:
        raise ValueError("Scientific Git bundle differs from reviewed digest")
    with tempfile.TemporaryDirectory() as scratch:
        base = Path(scratch)
        git = base / "pristine.git"
        obj = subprocess.check_output(
            ["git", "rev-parse", "--path-format=absolute", "--git-path", "objects"],
            cwd=RER,
            text=True,
        ).strip()
        env = {
            **os.environ,
            "GIT_ALTERNATE_OBJECT_DIRECTORIES": obj,
            "GIT_TERMINAL_PROMPT": "0",
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
        }
        subprocess.run(["git", "init", "--bare", "--quiet", str(git)], check=True)
        cmd = ["git", "--git-dir", str(git)]

        def read(*args):
            return subprocess.check_output(
                [*cmd, *args], env=env, stderr=subprocess.PIPE
            )

        read("bundle", "verify", str(BUNDLE))
        read(
            "fetch",
            "--quiet",
            str(BUNDLE),
            manifest["local_ref"] + ":refs/heads/reviewed",
        )
        head = read("rev-parse", "refs/heads/reviewed").strip().decode()
        tree = read("rev-parse", "refs/heads/reviewed^{tree}").strip().decode()
        parents = read("show", "-s", "--format=%P", head).strip().decode()
        assert (head, tree, parents) == (
            manifest["local_commit"],
            manifest["tree"],
            manifest["public_prerequisite"],
        )
        science = manifest["science_files_sha256"]
        packet_sources = {}
        exact_sources = {}
        for row in (19, 26, 27, 28):
            packet = HERE.parents[1] / f"row_{row}/submission"
            declared = json.loads((packet / "SOURCES.json").read_text())
            entries = {
                name: digest
                for digest, name in (
                    line.split("  ", 1)
                    for line in (packet / "SOURCE_FILES.sha256")
                    .read_text()
                    .splitlines()
                )
            }
            assert len(declared) == len(entries) and set(declared) == set(entries)
            for name, digest in entries.items():
                assert name not in exact_sources or exact_sources[name] == digest
                exact_sources[name] = digest
            packet_sources[row] = len(entries)
        # Materialize only the sources needed in our alternate calculation. All
        # listed blob digests are verified, including those outside this subset.
        data = base / "review-tree"
        rel_review = HERE.relative_to(RER)
        isolated = data / rel_review
        isolated.mkdir(parents=True)
        shutil.copyfile(HERE / "recompute.py", isolated / "recompute.py")
        sources = [
            "native_signal/cap-meter.json",
            "native_signal/local_calibrations.json",
            "native_signal/local_calibrations.npz",
            "native_signal/independent-probe.npz",
            "row19_overlap/astronomical_identification/matched-lensing.json",
            "row26_stationarity/interior_balance/bulk-pulses.json",
            "row26_stationarity/interior_balance/word-counts.npz",
            "row26_stationarity/interior_balance/spectral-stress.json",
            "row27_metric/live_ruler/timing.json",
            "row27_metric/live_ruler/observations.json",
            "row28_level/bao-cmb-columns.txt.gz",
        ]
        geometry = rel_review.parents[1] / "gravity_geometry"
        wanted = {str(geometry / v) for v in sources} | {
            f"code/cosmology/rar_deep_regime/data/table{i}.dat" for i in (1, 2)
        }
        selected = {}
        for name in sorted(set(science) | wanted | set(exact_sources)):
            blob = read("cat-file", "blob", head + ":" + name)
            digest = sha(blob)
            if name in science and science[name] != digest:
                raise ValueError(f"Mismatch for {name}")
            if name in exact_sources and exact_sources[name] != digest:
                raise ValueError(f"Published row source manifest mismatch for {name}")
            if name in wanted:
                path = data / name
                path.parent.mkdir(exist_ok=True, parents=True)
                path.write_bytes(blob)
                selected[name] = digest
        raw = subprocess.check_output(
            [sys.executable, "-I", "-B", str(isolated / "recompute.py")],
            env=env,
            cwd=base,
        )
        expected = json.loads((HERE / "independent-results.json").read_text())
        if json.loads(raw) != expected:
            raise ValueError("Clean-source independent reconstruction changed")
        print(
            json.dumps(
                dict(
                    public_prerequisite=parents,
                    local_commit=head,
                    tree=tree,
                    science_bundle_sha256=manifest["bundle_sha256"],
                    verified_science_blobs=len(science),
                    verified_row_source_entries=packet_sources,
                    unique_row_sources=len(exact_sources),
                    selected_data=selected,
                    recompute_sha256=sha((isolated / "recompute.py").read_bytes()),
                    independent_result_sha256=sha(raw),
                    python=sys.version.split()[0],
                    clean_replay="passed",
                ),
                indent=2,
            )
        )


if __name__ == "__main__":
    main()
