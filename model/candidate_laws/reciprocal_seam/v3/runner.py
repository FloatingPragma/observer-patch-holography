"""Run the native coupled protocol and complete the versioned classical observer journals."""
from argparse import ArgumentParser, ArgumentTypeError
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ..coupled.native import PILOT_SEED, prepared_sphere
from . import RELEASE
from .engine import native_inputs, observer_journal, simulate

RUNS = Path(__file__).resolve().parent / "runs"
REGENERATED_LEVELS = (1, 2)


def stored_run(level, seed):
    """The registered complete-sphere run of this level and seed, if the run manifest lists one."""
    runs = json.loads((RUNS / "manifest.json").read_text())["runs"]
    return next((run for run in runs if run["level"] == level and run["seed"] == seed), None)


def compare_with_stored(run, rows, journal_sha256):
    return {"archive": run["archive"],
            "primary_rows_match": sha256(np.asarray(rows, dtype=np.uint8).tobytes()).hexdigest()
            == run["primary_rows_sha256"],
            "journal_match": journal_sha256 == run["journal_sha256"]}


def full_replay(table=None):
    """Recompute every registered complete sphere and compare it with the run manifest.

    Levels 1 and 2 are prepared again by the native kernel. Larger levels need the external
    sphere producer, so their archived material rows are checked against the manifest and
    every first arrival is recomputed from them.
    """
    from .runs.replay import verify_archive

    runs = json.loads((RUNS / "manifest.json").read_text())["runs"]
    checks = []
    for run in runs:
        level, seed = run["level"], run["seed"]
        if level in REGENERATED_LEVELS:
            sphere = prepared_sphere(level, seed, table=table)
            ports, loads = native_inputs(sphere.graph, sphere.reverse, sphere.rows)
            journals = simulate(ports, loads)
            check = {"level": level, "seed": seed, "method": "native preparation and journals recomputed",
                     **compare_with_stored(run, sphere.rows, journals["journal_sha256"]),
                     "productive_updates": journals["productive_updates"],
                     "terminal_seals": journals["terminal_seals"]}
        else:
            verified = verify_archive(RUNS / run["archive"])
            check = {"level": level, "seed": seed, "method": "archived material, every first arrival recomputed",
                     "archive": run["archive"],
                     "primary_rows_match": verified["primary_rows_sha256"] == run["primary_rows_sha256"],
                     "journal_match": verified["journal_sha256"] == run["journal_sha256"]
                     and verified["adjacent_manifest_matched"],
                     "productive_updates": verified["productive_updates"],
                     "terminal_seals": verified["terminal_seals"]}
        checks.append(check)
    return checks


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
    parser.add_argument("--full", action="store_true",
                        help="recompute every registered complete sphere (levels 1-4) and compare it with the run manifest")
    args = parser.parse_args(argv)
    if args.full:
        if (args.level, args.seed, args.observer, args.observer_only, args.round, args.schedule) != (
                2, PILOT_SEED, None, False, 3, "distance"):
            parser.error("--full takes no option other than --table")
        checks = full_replay(args.table)
        failed = [c["level"] for c in checks if not (c["primary_rows_match"] and c["journal_match"])]
        print(json.dumps({"release": RELEASE, "registered_complete_spheres": checks,
                          "all_match": not failed}, indent=2))
        return 1 if failed else 0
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
            run = stored_run(args.level, args.seed)
            if run is not None:
                result["stored_run"] = compare_with_stored(run, sphere.rows, journals["journal_sha256"])
    print(json.dumps(result, indent=2))
    stored = result.get("stored_run")
    return 1 if stored and not (stored["primary_rows_match"] and stored["journal_match"]) else 0
