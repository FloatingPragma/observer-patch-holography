"""Bind the freeze, restore the five Git source increments, and exercise changed observations."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZipFile, ZIP_DEFLATED

HERE = Path(__file__).resolve().parent
PREP = HERE.parents[1]
RER = HERE.parents[6]
G = (HERE.parents[2] / "gravity_geometry").relative_to(RER)
STUDIES = {
    "19": "row19_overlap/stress_balance",
    "26": "row26_stationarity/proper_ball",
    "27": "row27_metric/source_rays",
    "28": "row28_level/survey_clocks",
}


def read(p):
    return json.loads(p.read_bytes())


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run(*args, cwd, env=None, ok=True):
    r = subprocess.run(args, cwd=cwd, env=env, capture_output=True)
    if (r.returncode == 0) != ok:
        raise RuntimeError((args, r.stderr.decode()[-1600:], r.stdout.decode()[-400:]))
    return r.stdout if ok else r.stderr


def main():
    c = argparse.ArgumentParser()
    c.add_argument("sha256")
    a = c.parse_args()
    common = HERE.parent
    freeze = read(common / "FROZEN.json")
    s = read(common / "SOURCE.json")
    assert digest(common / "FROZEN.json") == a.sha256
    assert (
        read(PREP / "physical_observables/DELIVERY.json")["payload_sha256"]
        == freeze["prior_reviewed_payload"]
    )
    for fn, h in freeze["prior_archives"].items():
        assert digest(PREP / "physical_observables/packages" / fn) == h
    for fn, h in freeze["shared"].items():
        assert digest(common / fn) == h
    for key, files in freeze["studies"].items():
        for fn, h in files.items():
            assert (
                digest(RER / G / STUDIES[key] / fn)
                == h
                == s["files_sha256"][(G / STUDIES[key] / fn).as_posix()]
            )
    extra = G / "row28_level/level202_gateway"
    for fn, h in freeze["level202_angular_construction"].items():
        assert (
            digest(RER / extra / fn) == h == s["files_sha256"][(extra / fn).as_posix()]
        )
    for fn, v in read(HERE / "lean.json").items():
        assert s["files_sha256"][(G / fn).as_posix()] == v["sha256"]
    chart = [
        (PREP / "SCIENCE.bundle", "science"),
        (PREP / "premise_tests/SCIENCE.bundle", "premise-tests"),
        (PREP / "observer_records/SCIENCE.bundle", "observer-records"),
        (PREP / "physical_observables/SCIENCE.bundle", "physical-observables"),
        (common / "SCIENCE.bundle", "active-sources"),
    ]
    with tempfile.TemporaryDirectory(prefix="oph-gravity-review-") as temp:
        base = Path(temp)
        public = (
            run(
                "git",
                "rev-parse",
                "--path-format=absolute",
                "--git-path",
                "objects",
                cwd=RER,
            )
            .decode()
            .strip()
        )
        tracked = base / "clean.git"
        run("git", "init", "--bare", "-q", str(tracked), cwd=base)
        env = {
            **os.environ,
            "GIT_ALTERNATE_OBJECT_DIRECTORIES": public,
            "GIT_TERMINAL_PROMPT": "0",
            "PYTHONDONTWRITEBYTECODE": "1",
            "PYTHONPATH": "",
            "PYTHONNOUSERSITE": "1",
            "OPENBLAS_NUM_THREADS": "1",
            "VECLIB_MAXIMUM_THREADS": "1",
            "OMP_NUM_THREADS": "1",
        }

        def git(*args):
            return run("git", "--git-dir", str(tracked), *args, cwd=base, env=env)

        incoming = {}
        for bundle, name in chart:
            head, ref = git("bundle", "list-heads", str(bundle)).decode().split()
            assert ref == "refs/heads/mv-gravity-" + name
            present = subprocess.run(
                ["git", "--git-dir", str(tracked), "cat-file", "-e", head],
                env=env,
                cwd=base,
                capture_output=True,
            )
            assert present.returncode != 0, (
                "the incoming private head was already in the clean object store"
            )
            incoming[name] = head
            git("bundle", "verify", str(bundle))
            git("fetch", "--quiet", str(bundle), ref + ":" + ref)
        commit = s["commit"]
        assert git("rev-parse", ref).decode().strip() == commit
        assert git("rev-parse", commit + "^{tree}").decode().strip() == s["tree"]
        assert git("rev-parse", commit + "^").decode().strip() == s["prerequisite"]
        git("merge-base", "--is-ancestor", s["public_base"], commit)
        d = base / "source"
        all_names = dict(s["files_sha256"])
        if "Lean/lean-toolchain" not in all_names:
            all_names["Lean/lean-toolchain"] = None
        for f, sha in all_names.items():
            p = d / f
            p.parent.mkdir(parents=True, exist_ok=True)
            raw = git("show", f"{commit}:{f}")
            if sha:
                assert hashlib.sha256(raw).hexdigest() == sha
            p.write_bytes(raw)
        cmds = {}
        for key, folder in STUDIES.items():
            entry = "replay.py" if key == "26" else "check.py"
            options = ["-B"] if key == "26" else ["-I", "-B"]
            out = run(sys.executable, *options, entry, cwd=d / G / folder, env=env)
            cmds[key] = hashlib.sha256(out).hexdigest()
        output = run(sys.executable, "-I", "-B", "check.py", cwd=d / extra, env=env)
        cmds["28_angular"] = hashlib.sha256(output).hexdigest()
        run(
            sys.executable,
            "-I",
            "-B",
            "check.py",
            "--mutations",
            cwd=d / G / STUDIES["19"],
            env=env,
        )
        bad_forest = run(
            sys.executable,
            "-I",
            "-B",
            "check.py",
            "--swap-forest",
            cwd=d / G / STUDIES["28"],
            env=env,
            ok=False,
        )
        assert b"original coordinate likelihood" in bad_forest
        # Mutate actual raw receiver counts while leaving the observation labels and cohort sizes alone.
        import gzip

        path = d / G / STUDIES["26"] / "equilibrium.json.gz"
        eq = json.loads(gzip.decompress(path.read_bytes()))
        group = eq["panels"][0]["variants"][0]["joint_sector"]
        group[0], group[1] = group[1], group[0]
        path.write_bytes(gzip.compress(json.dumps(eq).encode()))
        failure = run(
            sys.executable, "-B", "ceiling.py", cwd=path.parent, env=env, ok=False
        )
        assert b"AssertionError" in failure and (
            b"observed_entropy" in failure or b"local_score.py" in failure
        )
        path.write_bytes(git("show", commit + ":" + path.relative_to(d).as_posix()))
        arrival = d / G / STUDIES["27"]
        package = arrival / "confirmation.zip"
        altered = {}
        with ZipFile(package) as z:
            for name in z.namelist():
                data = z.read(name)
                if name == "0-0-1":
                    changed = bytearray(data)
                    changed[5::7] = bytes(len(data) // 7)
                    data = bytes(changed)
                altered[name] = data
        with ZipFile(package, "w", compression=ZIP_DEFLATED) as z:
            for name, data in altered.items():
                z.writestr(name, data)
        probe = (
            "import json, zipfile; from pathlib import Path; import check,confirm_read; "
            "g=json.loads(zipfile.ZipFile('geometry.zip').read('geometry.json')); "
            "confirm_read.reduce(Path('.'),g['reference_gaps'],check.need,check.interval,check.add)"
        )
        failure = run(sys.executable, "-B", "-c", probe, cwd=arrival, env=env, ok=False)
        assert b"stopped hands disagree" in failure
        package.write_bytes(
            git("show", commit + ":" + package.relative_to(d).as_posix())
        )
        indep = run(
            sys.executable,
            "-B",
            str(HERE / "independent.py"),
            "--gravity",
            str(d / G),
            cwd=d,
            env=env,
        )
        assert json.loads(indep) == read(HERE / "numerical.json")
    print(
        json.dumps(
            dict(
                frozen_sha256=a.sha256,
                commit=commit,
                tree=s["tree"],
                sources=len(s["files_sha256"]),
                bundles={name: digest(p) for p, name in chart},
                previously_absent_heads_restored=incoming,
                bounded_replays=cmds,
                rejected_changes=[
                    "winding/cohort size/kinetic/source/turn controls",
                    "correlated forest distance label exchange",
                    "two measured entropy counts exchanged before the scientific ceiling comparison",
                    "native receiver hand marks replaced by zero before the scientific phase comparison",
                ],
                restored_independent_numbers=True,
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    main()
