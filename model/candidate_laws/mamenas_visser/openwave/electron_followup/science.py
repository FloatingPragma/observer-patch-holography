"""Bind the observed scientific inputs and recover the acquisition runs in a clean Git checkout."""

import argparse
from hashlib import sha256
import io
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo


HERE = Path(__file__).resolve().parent
RER = (HERE / "../../../../..").resolve()
LAW = "model/candidate_laws/mamenas_visser/openwave"
SCI_PREFIX = "model.candidate_laws.mamenas_visser.openwave."
BASE = HERE.parent / "electron_submission"
TRACE = """
import json, os, runpy, sys
from pathlib import Path
root, log = map(Path, sys.argv[1:3])
module = sys.argv[3]
paths = set()
def capture(file):
    if not isinstance(file, (str, bytes)): return
    path = Path(os.fsdecode(file)).resolve()
    if not path.is_relative_to(root): return
    local = path.relative_to(root)
    if not local.parts or any(p.startswith('.') or p == '__pycache__' for p in local.parts): return
    if path.is_file(): paths.add(local.as_posix())
def observer(event, args):
    if event == 'socket.connect': raise RuntimeError('Unexpected network access during acquisition')
    if event == 'open': capture(args[0])
sys.addaudithook(observer)
sys.argv = [module, *sys.argv[4:]]
runpy.run_module(module, run_name='__main__', alter_sys=True)
for value in list(sys.modules.values()):
    capture(getattr(value, '__file__', None))
log.write_text(json.dumps(sorted(paths)))
"""


def hash_bytes(data):
    return sha256(data).hexdigest()


def encoded(value):
    return (
        json.dumps(value, indent=2, ensure_ascii=False, sort_keys=True) + "\n"
    ).encode()


def archive_bytes(items):
    out = io.BytesIO()
    with ZipFile(out, "w") as archive:
        for name, data in sorted(items.items()):
            info = ZipInfo(name, (2026, 11, 29, 0, 0, 0))
            info.create_system = 3
            info.external_attr = 0o100644 << 16
            archive.writestr(info, data, compress_type=ZIP_DEFLATED, compresslevel=7)
    return out.getvalue()


def save(path, value):
    path.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as f:
        f.write(value)
        tmp = Path(f.name)
    tmp.chmod(0o644)
    tmp.replace(path)


def scientific_env():
    return os.environ | {
        "PYTHONPATH": "",
        "OPENBLAS_NUM_THREADS": "1",
        "OMP_NUM_THREADS": "1",
    }


def bind(settings, python):
    previous = json.loads((BASE / "SCIENCE.json").read_bytes())
    registered = previous["source_files_sha256"]
    files = set()
    report = {}
    with tempfile.TemporaryDirectory() as temp:
        for study, spec in settings["studies"].items():
            folder = HERE.parent / study
            files.update(
                p.relative_to(RER).as_posix()
                for p in folder.rglob("*")
                if p.is_file()
                and not any(
                    v.startswith(".") or v == "__pycache__"
                    for v in p.relative_to(folder).parts
                )
            )
            manifest = folder / "SOURCE_FILES.sha256"
            if manifest.is_file():
                for line in manifest.read_text().splitlines():
                    expected, name = line.split("  ", 1)
                    path = (RER / name).resolve()
                    if (
                        not path.is_relative_to(RER)
                        or hash_bytes(path.read_bytes()) != expected
                    ):
                        raise ValueError(
                            f"Study provenance mismatch in {study}: {name}"
                        )
                    files.add(name)
            scope_path = folder / "SCOPE.json"
            if scope_path.is_file():
                scope = json.loads(scope_path.read_bytes())
                for name, expected in scope.get("prior_input_sha256", {}).items():
                    if hash_bytes((RER / name).read_bytes()) != expected:
                        raise ValueError(
                            f"Earlier scientific input changed in {study}: {name}"
                        )
                    files.add(name)
            observed = set()
            for command in spec["commands"]:
                module, *arguments = command
                log = Path(temp) / "opened.json"
                subprocess.run(
                    [
                        python,
                        "-B",
                        "-W",
                        "error",
                        "-X",
                        f"pycache_prefix={temp}/pyc",
                        "-c",
                        TRACE,
                        str(RER),
                        str(log),
                        SCI_PREFIX + module,
                        *arguments,
                    ],
                    cwd=RER,
                    env=scientific_env(),
                    check=True,
                )
                observed.update(json.loads(log.read_bytes()))
            if not observed:
                raise ValueError(f"No scientific inputs observed for {study}")
            files.update(observed)
            report[study] = {
                "commands": spec["commands"],
                "read_files": sorted(observed),
            }
    files.update(
        (
            "docs/OPENWAVE_SUBMISSION_GUIDELINES.md",
            "model/evaluation/openwave_criteria.json",
        )
    )
    inputs = {name: (RER / name).read_bytes() for name in sorted(files)}
    inventory = {name: hash_bytes(b) for name, b in inputs.items()}
    overlay = [n for n, h in inventory.items() if registered.get(n) != h]
    index = {
        "baseline_commit": previous["source_commit"],
        "public_prerequisite": previous["public_prerequisite"],
        "baseline_bundle_sha256": previous["bundle_sha256"],
        "baseline_inventory_sha256": hash_bytes((BASE / "SCIENCE.json").read_bytes()),
        "law_git_blob": previous["law_git_blob"],
        "studies": report,
        "files_sha256": inventory,
        "overlay": overlay,
    }
    content = {
        "INDEX.json": encoded(index),
        "BASELINE.json": (BASE / "SCIENCE.json").read_bytes(),
        "SCIENCE.bundle": (BASE / "SCIENCE.bundle").read_bytes(),
        "science.py": Path(__file__).read_bytes(),
    }
    content.update({"overlay/" + n: inputs[n] for n in overlay})
    save(HERE / "SCIENCE.json", encoded(index))
    save(HERE / "SCIENCE.zip", archive_bytes(content))


def restore(kit, repository, python):
    with tempfile.TemporaryDirectory() as tmp, ZipFile(kit) as arc:
        work = Path(tmp).resolve()
        index = json.loads(arc.read("INDEX.json"))
        baseline_data = arc.read("BASELINE.json")
        assert hash_bytes(baseline_data) == index["baseline_inventory_sha256"]
        baseline = json.loads(baseline_data)
        body = arc.read("SCIENCE.bundle")
        assert hash_bytes(body) == index["baseline_bundle_sha256"]
        assert set(arc.namelist()) == {
            "INDEX.json",
            "BASELINE.json",
            "SCIENCE.bundle",
            "science.py",
        } | {"overlay/" + n for n in index["overlay"]}
        bundle = work / "SCIENCE.bundle"
        bundle.write_bytes(body)
        tree = work / "research"
        subprocess.run(
            [
                "git",
                "clone",
                "--local",
                "--shared",
                "--no-checkout",
                "--quiet",
                str(repository),
                str(tree),
            ],
            check=True,
        )
        git = ["git", "-C", str(tree)]
        subprocess.run(
            git + ["bundle", "verify", str(bundle)],
            check=True,
            stdout=subprocess.DEVNULL,
        )
        subprocess.run(
            git + ["fetch", "--quiet", str(bundle), baseline["evidence_ref"]],
            check=True,
        )
        source = subprocess.check_output(
            git + ["rev-parse", "FETCH_HEAD"], text=True
        ).strip()
        assert source == index["baseline_commit"] == baseline["source_commit"]
        subprocess.run(git + ["checkout", "--quiet", "--detach", source], check=True)
        for name in index["overlay"]:
            path = (tree / name).resolve()
            if not path.is_relative_to(tree) or ".git" in path.relative_to(tree).parts:
                raise ValueError(f"Unsafe scientific overlay path {name}")
            save(path, arc.read("overlay/" + name))
        for name, h in index["files_sha256"].items():
            assert hash_bytes((tree / name).read_bytes()) == h, name
        print(
            f"Verified {len(index['files_sha256'])} scientific inputs, including {len(index['overlay'])} overlay files",
            flush=True,
        )
        for study, details in index["studies"].items():
            for module, *args in details["commands"]:
                subprocess.run(
                    [python, "-B", "-W", "error", "-m", SCI_PREFIX + module, *args],
                    cwd=tree,
                    env=scientific_env(),
                    check=True,
                )
            print("Reproduced", study, flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--bind", action="store_true")
    mode.add_argument("--restore", type=Path, metavar="SCIENCE.zip")
    parser.add_argument("--base-repo", type=Path)
    parser.add_argument("--python", default=sys.executable)
    args = parser.parse_args()
    if args.bind:
        bind(
            json.loads((HERE / "ROWS.json").read_bytes()), os.path.abspath(args.python)
        )
    else:
        if not args.base_repo:
            parser.error(
                "--restore requires --base-repo with the specified public Git prerequisite"
            )
        restore(args.restore, args.base_repo.resolve(), os.path.abspath(args.python))


if __name__ == "__main__":
    main()
