"""Run an explicitly selected law and export its observer records without grading it."""

import argparse
from contextlib import redirect_stdout
from importlib import import_module
import json
from pathlib import Path
import runpy
import sys

from . import carrier, validation
from ..candidate_laws.common import run_unison

CANDIDATES = Path(__file__).resolve().parents[1] / "candidate_laws"


def candidates():
    """List entry points without executing contributors' code."""
    return sorted(
        {name for name in run_unison.NAMES if (CANDIDATES / name).is_dir()}
        | {
            p.parent.name
            for p in CANDIDATES.glob("*/runner.py")
            if p.parent.name.isidentifier()
        }
    )


def custom(name):
    if name.endswith(".py"):
        path = Path(name)
        if not path.is_file():
            raise ValueError(f"no Python file at {path}")
        entry = runpy.run_path(str(path)).get("run")
    elif name in candidates() or (
        name.isidentifier()
        and (CANDIDATES.parent / "archived_laws" / name / "runner.py").is_file()
    ):
        module = import_module(f"model.candidate_laws.{name}.runner")
        entry = getattr(module, "run", None)
    else:
        raise ValueError(
            f"unknown candidate {name!r}. Use --list or give a local .py file"
        )
    if not callable(entry):
        raise ValueError(
            f"{name} needs a run(board, *, level, seed, observer) function"
        )
    return entry


def run(argv):
    parser = argparse.ArgumentParser(
        prog="python -m model run",
        description="Run one law on a small sphere. Use only trusted Python code.",
    )
    parser.add_argument(
        "law", nargs="?", help="candidate name or path to a Python file"
    )
    parser.add_argument(
        "--list", action="store_true", help="list candidates with a runner"
    )
    parser.add_argument(
        "--level",
        type=int,
        choices=(0, 1, 2),
        default=0,
        help="sphere of 20, 80 or 320 homes (default 0)",
    )
    parser.add_argument(
        "--seed", type=int, default=1990003, help="random start (default 1990003)"
    )
    parser.add_argument(
        "--observer",
        type=int,
        default=0,
        help="home whose records to export (default 0)",
    )
    parser.add_argument("--output", type=Path, help="new JSON file (default stdout)")
    args = parser.parse_args(argv)
    if args.list:
        print("\n".join(candidates()))
        return 0
    if not args.law:
        parser.error("give a candidate name or Python file, or use --list")
    homes = 20 * 4**args.level
    if not 0 <= args.observer < homes:
        parser.error(f"observer must be between 0 and {homes - 1}")
    if args.seed < 0:
        parser.error("seed must be nonnegative")
    if args.output and args.output.exists():
        parser.error(f"{args.output} already exists")
    inputs = dict(level=args.level, seed=args.seed, observer=args.observer)
    try:
        with redirect_stdout(sys.stderr):
            if args.law in run_unison.NAMES:
                result = run_unison.run(args.law, **inputs)
            else:
                board = carrier.federation(args.level)
                validation.registered_seam_digest(board, args.level)
                result = custom(args.law)(board, **inputs)
        if not isinstance(result, dict) or not isinstance(result.get("records"), list):
            parser.error("return a dictionary with a 'records' list")
        payload = json.dumps(
            dict(law=args.law, **inputs, result=result), indent=2, allow_nan=False
        )
        if args.output:
            with args.output.open("x", encoding="utf-8") as out:
                print(payload, file=out)
        else:
            print(payload)
    except (OSError, ValueError, TypeError) as exc:
        parser.error(str(exc))
    return 0
