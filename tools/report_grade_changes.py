"""Show register and candidate grade changes from a Git revision to the current checkout."""

import argparse
import importlib.util
from pathlib import Path
import subprocess

if __package__:
    from .strict_json import loads
else:
    from strict_json import loads

ROOT = Path(__file__).resolve().parents[1]
LEDGER = Path("docs/registers/OBSERVABLES.json")
CANDIDATES = Path("model/candidate_laws")


def _law_registry():
    # Load only the registry file: the executable model package imports the carrier.
    spec = importlib.util.spec_from_file_location("_candidate_law_registry", ROOT / "model/executable_model/laws.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


package_name = _law_registry().package_name


def git(root, *args):
    return subprocess.check_output(["git", *args], cwd=root)


def is_grade_file(path):
    return path == LEDGER or (path.name == "EVALUATION.json" and path.parent.parent == CANDIDATES)


def grades(path, raw):
    data = loads(raw)
    result = {}

    def add(scope, key, status):
        if (scope, key) in result or not isinstance(status, str) or not status:
            raise ValueError(f"{path}: invalid or duplicate status for {scope} {key}")
        result[scope, key] = status

    if path == LEDGER:
        for row in data["rows"]:
            add("register", row["id"], row["status"])
    else:
        law = package_name(path.parent.name)
        if package_name(data["candidate"]) != law:
            raise ValueError(f"{path}: candidate identifier {data['candidate']!r} differs from directory")
        for key, row in data.get("checks", {}).items():
            add(f"{law}/check", key, row["status"])
        for section in data.get("requirements", ()):
            for row in section["criteria"]:
                add(f"{law}/criterion", row["id"], row["status"])
        for row in data.get("premises", ()):
            add(f"{law}/premise", row["id"], row["status"])
        for key, row in data.get("joint", {}).items():
            add(f"{law}/joint", key, row["status"])
    return result


def grade_changes(root, base):
    revision = git(root, "rev-parse", "--verify", "--end-of-options", f"{base}^{{commit}}").decode().strip()
    # List old deposits even for laws deleted from the working tree. Only read
    # their grade files, never the simulations or large physical acquisitions.
    tree = git(root, "ls-tree", "-r", "-z", "--name-only", revision, "--", str(LEDGER), str(CANDIDATES))
    old_files = {p for raw in tree.split(b"\0") if raw and is_grade_file(p := Path(raw.decode()))}
    current_files = {p.relative_to(root) for p in (root / CANDIDATES).glob("*/EVALUATION.json")}
    if (root / LEDGER).is_file():
        current_files.add(LEDGER)
    # A renamed law directory registered as an alias compares with its new name.
    laws = {}
    for path in sorted(old_files | current_files):
        old, new = laws.setdefault(path if path == LEDGER else package_name(path.parent.name), ({}, {}))
        if path in old_files:
            old.update(grades(path, git(root, "show", f"{revision}:{path.as_posix()}")))
        if path in current_files:
            new.update(grades(path, (root / path).read_bytes()))
    changes = []
    for old, new in laws.values():
        for scope, key in sorted(old.keys() | new.keys()):
            before, after = old.get((scope, key)), new.get((scope, key))
            if before != after:
                changes.append((scope, key, before, after))
    return changes


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--base", required=True, help="Git commit, tag or branch to compare against")
    args = parser.parse_args()
    changes = grade_changes(ROOT, args.base)
    print(f"{len(changes)} grade changes from {args.base} to the current checkout.")
    for scope, key, before, after in changes:
        print(f"{scope} {key}: {before or '[absent]'} → {after or '[absent]'}")


if __name__ == "__main__":
    main()
