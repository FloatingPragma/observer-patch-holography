"""Bind the native history source closure without changing scientific inputs."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform
import sys
from types import FunctionType, ModuleType

import numpy as np
import scipy

from . import measure


def sources():
    paths = set(measure.HERE.glob("*.py")) | set(measure.HERE.glob("*.md"))
    visited = set()
    stack = [measure.density, measure.retained]
    stack.extend(m for m in list(sys.modules.values()) if isinstance(m, ModuleType))
    while stack:
        module = stack.pop()
        if id(module) in visited:
            continue
        visited.add(id(module))
        filename = getattr(module, "__file__", None)
        if not filename:
            continue
        path = Path(filename).resolve()
        if not path.is_relative_to(measure.ROOT) or not path.is_file():
            continue
        relative = path.relative_to(measure.ROOT)
        if relative.parts[0] not in ["model", "code"]:
            continue
        paths.add(path)
        for value in list(vars(module).values()):
            if isinstance(value, ModuleType):
                stack.append(value)
            elif isinstance(value, FunctionType):
                p = Path(value.__code__.co_filename).resolve()
                if (
                    p.is_relative_to(measure.ROOT)
                    and p.is_file()
                    and p.relative_to(measure.ROOT).parts[0] in ["model", "code"]
                ):
                    paths.add(p)
    paths.add(measure.HERE.parent / "MANIFEST.sha256")
    paths.add(measure.HERE.parent.parent / "MANIFEST.sha256")
    return {
        str(path.relative_to(measure.ROOT)): sha256(path.read_bytes()).hexdigest()
        for path in sorted(paths)
    }


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    out = dict(
        scope="Native source and intervention code, declared protocol, mathematical arguments, independent acquisition and frozen owning manifests.",
        sha256=sources(),
        software=dict(
            python=platform.python_version(),
            numpy=np.__version__,
            scipy=scipy.__version__,
        ),
    )
    path = measure.HERE / "lineage.json"
    if args.write:
        path.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    else:
        assert json.loads(path.read_text()) == out
    print("Bound", len(out["sha256"]), "native source files and declarations.")


if __name__ == "__main__":
    main()
