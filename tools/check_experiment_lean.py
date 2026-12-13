"""Type-check the experiment-local Lean evidence against the pinned project toolchain.

An experiment proof may import another experiment-local module by its file
name, as the row 11 lepton evidence imports ColdGraph. The checker compiles
such a module from its experiment source into a temporary search path before
it checks the importing proof. A dotted import such as ``capacity.Sandwich``
resolves to that path below the importing file's folder when the file exists.
Copies of one module must be byte-identical, and a file name that the Lean
package uses never resolves to an experiment source.
"""
from __future__ import annotations

import json
import os
import subprocess
import sys
import tempfile
from concurrent.futures import ThreadPoolExecutor
from functools import partial
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
LEAN = ROOT / "Lean"


def sources() -> list[Path]:
    # The GIFT snapshot is external comparison material with its own package.
    external = ROOT / "code/angular_sprint/external"
    files = {p for area in ("model", "code", "openwave", "evidence")
             for p in (ROOT / area).rglob("*.lean")
             if ".lake" not in p.parts and not p.is_relative_to(external)}
    for row in json.loads((ROOT / "docs/registers/OBSERVABLES.json").read_text())["rows"]:
        files.update(ROOT / p for p in row["lean"] if not p.startswith(("Lean/", "http")))
    return sorted(files)


def imports(path: Path) -> list[str]:
    """Return the modules named in the header of a Lean file."""
    modules, comment = [], False
    for raw in path.read_text().splitlines():
        line = raw.strip()
        if comment:
            comment = "-/" not in line
            continue
        if line.startswith("/-"):
            comment = "-/" not in line[2:]
            continue
        line = line.split("--", 1)[0].strip()
        if line.startswith("import "):
            modules += line.split()[1:]
        elif line and line != "prelude":
            break
    return modules


def local_modules(files: list[Path]) -> dict[str, list[Path]]:
    """Index the experiment sources by file name, leaving out the Lean package's file names."""
    package = set()
    for _, dirs, names in os.walk(LEAN):
        dirs[:] = [d for d in dirs if d != ".lake"]
        package.update(name[:-5] for name in names if name.endswith(".lean"))
    index: dict[str, list[Path]] = {}
    for path in files:
        if path.stem not in package:
            index.setdefault(path.stem, []).append(path)
    return index


def on_search_path(module: str) -> bool:
    olean = Path(*module.split(".")).with_suffix(".olean")
    return any((Path(d) / olean).is_file()
               for d in os.environ.get("LEAN_PATH", "").split(os.pathsep) if d)


def compile_local(path: Path, local: dict[str, list[Path]], work: Path,
                  env: dict[str, str], done: set[str]) -> str:
    """Compile the experiment-local modules that path imports into work; return a failure log."""
    for module in imports(path):
        nested = path.parent.joinpath(*module.split(".")).with_suffix(".lean")
        if "." in module and nested.is_file():
            copies, root = [nested], path.parent
        elif module in local:
            copies, root = local[module], None
        else:
            continue
        if module in done or on_search_path(module):
            continue
        done.add(module)
        if len({p.read_bytes() for p in copies}) != 1:
            return f"{module} names differing experiment sources: " + ", ".join(
                str(p.relative_to(ROOT)) for p in copies)
        source = copies[0]
        log = compile_local(source, local, work, env, done)
        if log:
            return log
        olean = work.joinpath(*module.split(".")).with_suffix(".olean")
        olean.parent.mkdir(parents=True, exist_ok=True)
        result = subprocess.run(
            ["lean", f"--root={root or source.parent}", "-o", str(olean), str(source)],
            cwd=LEAN, env=env, capture_output=True, text=True)
        if result.returncode:
            return f"{source.relative_to(ROOT)}\n{result.stdout}{result.stderr}"
    return ""


def check(path: Path, local: dict[str, list[Path]]) -> bool:
    with tempfile.TemporaryDirectory() as work:
        env = dict(os.environ, LEAN_PATH=os.pathsep.join(
            filter(None, (work, os.environ.get("LEAN_PATH")))))
        log = compile_local(path, local, Path(work), env, set())
        if not log:
            result = subprocess.run(["lean", str(path)], cwd=LEAN, env=env,
                                    capture_output=True, text=True)
            log = result.stdout + result.stderr
            if not result.returncode and "declaration uses `sorry`" not in log:
                return True
    print(f"{path.relative_to(ROOT)}\n{log}", flush=True)
    return False


if __name__ == "__main__":
    if sys.argv[1:] != ["--in-lake-env"]:
        os.chdir(LEAN)
        os.execvp("lake", ["lake", "env", sys.executable, str(Path(__file__).resolve()), "--in-lake-env"])
    index = int(os.environ.get("EXPERIMENT_LEAN_SHARD", "0"))
    count = int(os.environ.get("EXPERIMENT_LEAN_SHARDS", "1"))
    if not 0 <= index < count:
        sys.exit("Invalid experiment proof shard")
    every = sources()
    files = every[index::count]
    with ThreadPoolExecutor(max_workers=2) as pool:
        passed = sum(pool.map(partial(check, local=local_modules(every)), files))
    print(f"Experiment Lean files checked: {passed}/{len(files)}")
    sys.exit(int(passed != len(files)))
