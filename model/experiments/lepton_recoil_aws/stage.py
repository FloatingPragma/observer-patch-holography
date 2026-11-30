"""Pack a recoil run and prepare EC2 user data without contacting AWS."""

import argparse
import ast
import gzip
import hashlib
from importlib.util import resolve_name
import io
import json
from pathlib import Path
import re
import shlex
import subprocess
import tarfile


HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def source_closure(modules):
    pending = list(modules)
    visited = set()
    paths = set()
    while pending:
        module = pending.pop()
        if module in visited or module.split(".")[0] != "model":
            continue
        visited.add(module)
        relative = Path(*module.split("."))
        path = relative / "__init__.py"
        package = module
        if not (ROOT / path).is_file():
            path = relative.with_suffix(".py")
            package = module.rpartition(".")[0]
        if package != module:
            pending.append(package)
        elif "." in module:
            pending.append(module.rpartition(".")[0])
        if not (ROOT / path).is_file():
            continue
        paths.add(path)
        for node in ast.walk(ast.parse((ROOT / path).read_bytes())):
            if isinstance(node, ast.Import):
                pending.extend(alias.name for alias in node.names)
            elif isinstance(node, ast.ImportFrom):
                imported = node.module or ""
                if node.level:
                    imported = resolve_name("." * node.level + imported, package)
                pending.append(imported)
                pending.extend(f"{imported}.{alias.name}" for alias in node.names)
    return paths


def bundle(args):
    plan = args.plan.read_bytes()
    commands = json.loads(plan)["commands"]
    modules = [command["module"] for command in commands]
    for module in modules:
        if not re.fullmatch(r"model(?:\.[a-zA-Z_]\w*)+", module):
            raise ValueError(f"Invalid experiment module {module!r}")
        path = ROOT.joinpath(*module.split("."))
        if not (path.with_suffix(".py").is_file() or (path / "__main__.py").is_file()):
            raise FileNotFoundError(f"No entry point for {module}")
        if (path / "__main__.py").is_file():
            modules = [*modules, f"{module}.__main__"]
    paths = source_closure(modules)
    paths.add((HERE / "run.py").relative_to(ROOT))
    paths.add((HERE / "requirements.txt").relative_to(ROOT))
    for path in args.include:
        real = (ROOT / path).resolve(strict=True)
        paths.add(real.relative_to(ROOT))

    files = {path.as_posix(): (ROOT / path).read_bytes() for path in sorted(paths)}
    files["plan.json"] = plan
    files["source.json"] = json.dumps({
        "checkout_head": subprocess.check_output(
            ["git", "rev-parse", "HEAD"], cwd=ROOT, text=True
        ).strip(),
        "files_sha256": {
            path: hashlib.sha256(content).hexdigest() for path, content in files.items()
        },
    }, indent=2, sort_keys=True).encode() + b"\n"
    with args.output.open("xb") as raw:
        with gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0) as compressed:
            with tarfile.open(fileobj=compressed, mode="w|") as archive:
                for path, content in sorted(files.items()):
                    member = tarfile.TarInfo(path)
                    member.size = len(content)
                    archive.addfile(member, io.BytesIO(content))
    print(hashlib.sha256(args.output.read_bytes()).hexdigest())


def user_data(args):
    if not re.fullmatch(r"[0-9a-f]{64}", args.bundle_sha256):
        raise ValueError("Expected a lowercase hexadecimal SHA-256")
    for uri in (args.bundle_uri, args.publish_uri):
        if not re.fullmatch(r"s3://[a-z0-9.-]+/[a-zA-Z0-9._/-]+", uri):
            raise ValueError(f"Expected an S3 URI, got {uri!r}")
    if not re.fullmatch(r"[a-z]{2}(?:-[a-z]+)+-\d", args.region):
        raise ValueError(f"Invalid AWS region {args.region!r}")
    substitutions = {
        "BUNDLE": args.bundle_uri,
        "SHA256": args.bundle_sha256,
        "DEADLINE": str(args.deadline_unix),
        "PUBLISH_URI": args.publish_uri.rstrip("/"),
        "REGION": args.region,
    }
    script = (HERE / "user-data.sh").read_text()
    for name, value in substitutions.items():
        script = script.replace(f"@{name}@", shlex.quote(value))
    with args.output.open("x") as output:
        output.write(script)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest="command", required=True)
    pack = commands.add_parser("bundle")
    pack.add_argument("--plan", required=True, type=Path)
    pack.add_argument("--output", required=True, type=Path)
    pack.add_argument("--include", type=Path, action="append", default=[])
    pack.set_defaults(run=bundle)
    cloud = commands.add_parser("user-data")
    cloud.add_argument("--bundle-uri", required=True)
    cloud.add_argument("--bundle-sha256", required=True)
    cloud.add_argument("--publish-uri", required=True)
    cloud.add_argument("--deadline-unix", required=True, type=int)
    cloud.add_argument("--region", default="us-east-1")
    cloud.add_argument("--output", required=True, type=Path)
    cloud.set_defaults(run=user_data)
    args = parser.parse_args()
    args.run(args)


if __name__ == "__main__":
    main()
