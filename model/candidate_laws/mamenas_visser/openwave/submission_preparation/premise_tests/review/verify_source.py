"""Verify the frozen manifests and rerun the independent calculation from immutable Git blobs."""

from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

HERE = Path(__file__).resolve().parent
PREP = HERE.parents[1]
RER = HERE.parents[6]
G = HERE.parents[2] / "gravity_geometry"
EXPECTED = "d9b6033414727f96c63a72b7a10cbf000f7ad89f53893fd369eec4cc3ec63de8"


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def read(p):
    return json.loads(p.read_bytes())


def main():
    payload = HERE.parent / "PAYLOAD.json"
    assert digest(payload) == EXPECTED
    source = read(HERE.parent / "SOURCE.json")
    d = read(payload)
    assert digest(PREP / "PAYLOAD.json") == d["prior_payload_sha256"]
    for k, v in d["baseline_archives_sha256"].items():
        assert digest(PREP / k) == v
    for k, v in d["shared"].items():
        assert digest(RER / k) == v
    packet_files = 0
    for row in d["rows"].values():
        for k, v in row["files"].items():
            assert digest(RER / k) == v and source["files_sha256"][k] == v
            packet_files += 1
    selected = {
        "native_signal/cap-meter.json",
        "row19_overlap/full_credit/polarization-records.json",
        "row19_overlap/full_credit/one-copy-bound.json",
        "row19_overlap/full_credit/literal-and-calibrated.json",
        "row19_overlap/full_credit/dilation-readings.json",
        "row19_overlap/full_credit/native-clock-readings.json",
        "row26_stationarity/full_credit/two-tags.json",
        "row26_stationarity/full_credit/polarization-repeat.json",
        "row26_stationarity/full_credit/algebra.json",
        "row26_stationarity/full_credit/matched-material.json",
        "row26_stationarity/full_credit/full-clock.json",
        "row27_metric/full_credit/native-times.npz",
        "row27_metric/full_credit/radar.json",
        "row27_metric/full_credit/witnesses.json",
        "row27_metric/full_credit/helicity.json",
        "row28_level/full_credit/contacts.npz",
        "row28_level/bao-cmb-columns.txt.gz",
    }
    selected = {str((G / n).relative_to(RER)) for n in selected}
    with tempfile.TemporaryDirectory() as t:
        stage = Path(t)
        gitdir = stage / "repo.git"
        subprocess.run(["git", "init", "--bare", "--quiet", str(gitdir)], check=True)
        other = subprocess.check_output(
            ["git", "rev-parse", "--path-format=absolute", "--git-path", "objects"],
            cwd=RER,
            text=True,
        ).strip()
        env = {
            **os.environ,
            "GIT_ALTERNATE_OBJECT_DIRECTORIES": other,
            "GIT_TERMINAL_PROMPT": "0",
            "OPENBLAS_NUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
        }

        def git(*args):
            return subprocess.check_output(
                ["git", "--git-dir", str(gitdir), *args],
                env=env,
                stderr=subprocess.PIPE,
            )

        for bundle, ref, pin in [
            (
                PREP / "SCIENCE.bundle",
                "refs/heads/mv-gravity-science",
                source["base_science_bundle_sha256"],
            ),
            (HERE.parent / "SCIENCE.bundle", source["ref"], source["bundle_sha256"]),
        ]:
            assert digest(bundle) == pin
            git("bundle", "verify", str(bundle))
            git("fetch", "--quiet", str(bundle), ref + ":" + ref)
        commit = source["commit"]
        assert git("rev-parse", source["ref"]).decode().strip() == commit
        assert git("rev-parse", commit + "^{tree}").decode().strip() == source["tree"]
        assert (
            git("show", "-s", "--format=%P", commit).decode().strip()
            == source["prerequisite"]
        )
        home = stage / "source"
        for n in sorted(set(source["files_sha256"]) | selected):
            raw = git("show", commit + ":" + n)
            if n in source["files_sha256"]:
                assert sha256(raw).hexdigest() == source["files_sha256"][n], n
            if n in selected:
                path = home / n
                path.parent.mkdir(exist_ok=True, parents=True)
                path.write_bytes(raw)
        runner = home / HERE.relative_to(RER) / "independent.py"
        runner.parent.mkdir(parents=True)
        shutil.copy(HERE / "independent.py", runner)
        run = subprocess.check_output(
            [sys.executable, "-I", "-B", str(runner)], env=env, cwd=home, timeout=60
        )
        assert json.loads(run) == read(HERE / "independent-results.json")
        print(
            json.dumps(
                dict(
                    payload_sha256=EXPECTED,
                    verified_new_scientific_files=packet_files,
                    verified_common_files=len(d["shared"]),
                    baseline_archives=len(d["baseline_archives_sha256"]),
                    commit=commit,
                    tree=source["tree"],
                    verified_incremental_source_blobs=len(source["files_sha256"]),
                    selected_source_blobs=len(selected),
                    independent_output_sha256=sha256(run).hexdigest(),
                    clean_recomputation="pass",
                ),
                indent=2,
            )
        )


if __name__ == "__main__":
    main()
