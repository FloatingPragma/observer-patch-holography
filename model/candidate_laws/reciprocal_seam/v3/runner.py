"""Run the native coupled protocol and complete the versioned classical observer journals."""
from argparse import ArgumentParser, ArgumentTypeError
import json
from pathlib import Path

from ..coupled.native import PILOT_SEED, prepared_sphere
from . import RELEASE
from .engine import native_inputs, observer_journal, simulate


def schedule_name(value):
    if value in ("distance", "ascending", "descending"):
        return value
    try:
        return int(value)
    except ValueError as exc:
        raise ArgumentTypeError("use distance, ascending, descending or an integer dispatch seed") from exc


def main(argv=None):
    parser = ArgumentParser(description=__doc__, epilog="Reciprocal Seam defaults to --version v3. "
                            "Use --version v2 or --version v1 to replay those archived protocols.")
    parser.add_argument("--level", type=int, default=2,
                        help="complete native sphere, level 1 or higher; each refinement quadruples the owners")
    parser.add_argument("--seed", type=int, default=PILOT_SEED, help="unsigned 64-bit native preparation seed")
    parser.add_argument("--observer", type=int, help="native owner ID to read")
    parser.add_argument("--observer-only", action="store_true",
                        help="recover just the selected completed journal in distance mode, without a full journal census")
    parser.add_argument("--round", type=int, choices=(0, 1, 2, 3), default=3,
                        help="0 preparation, 1 primary, 2 terminal native comparison, 3 completed v3 journal")
    parser.add_argument("--schedule", type=schedule_name, default="distance",
                        help="distance for the exact closure or ascending, descending or an integer for direct asynchronous replay")
    parser.add_argument("--table", type=Path, help="reuse a hash-verified native detector table")
    args = parser.parse_args(argv)
    if not 1 <= args.level <= 13:
        parser.error("native terminal sibling gateways and 32-bit owner IDs support levels 1–13")
    if not 0 <= args.seed < 2**64:
        parser.error("seed must fit in an unsigned 64-bit integer")
    owners = 20 * 4**args.level
    if args.observer is not None and not 0 <= args.observer < owners:
        parser.error("observer is outside the selected sphere")
    if args.observer_only and (args.observer is None or args.schedule != "distance" or args.round != 3):
        parser.error("--observer-only requires --observer, --round 3 and --schedule distance")

    sphere = prepared_sphere(args.level, args.seed, table=args.table)
    result = {"release": RELEASE, "level": args.level, "owners": owners, "seed": args.seed,
              "round": args.round, "coupled": {"provenance": sphere.provenance, "summary": sphere.summary}}
    if args.observer is not None:
        result["observer"] = sphere.observer(args.observer, min(args.round, 2))
    if args.round == 3:
        ports, loads = native_inputs(sphere.graph, sphere.reverse, sphere.rows)
        if args.observer_only:
            result["observer"]["versioned_journal"] = observer_journal(ports, loads, args.observer)
            result["journal_scope"] = "one selected observer on the complete enrolled sphere"
        else:
            journals = simulate(ports, loads, observer=args.observer, schedule=args.schedule)
            if args.observer is not None:
                result["observer"]["versioned_journal"] = journals.pop("observer_journal")
            result["journal_scope"] = "all observers on the complete enrolled sphere"
            result["journals"] = journals
    print(json.dumps(result, indent=2))
    return 0
