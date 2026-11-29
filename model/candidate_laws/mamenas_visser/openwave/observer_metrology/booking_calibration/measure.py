"""Rebuild a single row using the frozen measurement protocol."""

import argparse
import json
from importlib import import_module

from .banks import HERE, encode
from .headline import CHECKS

MODULES = {17: "nuclear", 22: "colour", 31: "orbital"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("row", type=int, choices=CHECKS)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    module = import_module("." + MODULES[args.row], __package__)
    name = HERE / f"OW{args.row}.json"
    payload = encode(module.acquire(mutate=args.mutate))
    try:
        result = CHECKS[args.row](json.loads(payload))
    except ValueError as exc:
        raise SystemExit(str(exc))
    if args.write:
        name.write_text(payload)
    elif args.mutate:
        raise RuntimeError("the altered service passed the observer comparison")
    elif payload != name.read_text():
        raise SystemExit("native records differ from the archived experiment")
    print(f"OW-{args.row}: native observer records and counting gates reproduced.")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
