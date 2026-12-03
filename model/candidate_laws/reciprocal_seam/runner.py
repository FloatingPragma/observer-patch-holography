"""Run the native coupled protocol and complete the versioned classical observer journals."""
from argparse import ArgumentParser, ArgumentTypeError
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from .coupled.native import PILOT_SEED, calibrated_table, prepared_sphere
from . import RELEASE
from .electric import primary_comparisons, sharp_readings
from .engine import native_inputs, observer_journal, simulate

RUNS = Path(__file__).resolve().parent / "runs"
REGENERATED_LEVELS = (1, 2)
TABLE_NOTE = ("The detector table built on this platform differs from the release table, so the native material was "
              "not regenerated. Pass --table with the release tables.bin of the public source bundle to regenerate it.")


def stored_run(level, seed):
    """The registered complete-sphere run of this level and seed, if the run manifest lists one."""
    runs = json.loads((RUNS / "manifest.json").read_text())["runs"]
    return next((run for run in runs if run["level"] == level and run["seed"] == seed), None)


def compare_with_stored(run, rows, journal_sha256):
    full_match = sha256(np.ascontiguousarray(rows, dtype=np.uint8)).hexdigest() == run["primary_rows_sha256"]
    result = {"archive": run["archive"], "primary_rows_match": full_match,
              "journal_match": journal_sha256 == run["journal_sha256"]}
    if not full_match and run.get("native_provenance", {}).get("release") != RELEASE:
        with np.load(RUNS / run["archive"], allow_pickle=False) as stored:
            old = stored["primary_rows"]
        if sha256(old).hexdigest() != run["primary_rows_sha256"]:
            raise ValueError("Stored source has a different material digest")
        result["primary_rows_match"] = np.array_equal(rows[:, :22], old[:, :22])
        result["comparison_scope"] = "preparation, primary receipts and journal; terminal detector now traces out electric flux"
        result["complete_48_byte_rows_match"] = False
    return result


def release_table(directory, table=None):
    """A supplied calibration or the hash-verified packaged release table.
    """
    if table is not None:
        return Path(table)
    return calibrated_table(directory)


def archived_check(run):
    """Check an archived complete sphere against the manifest and recompute every first arrival from its rows."""
    from .runs.replay import verify_archive

    verified = verify_archive(RUNS / run["archive"])
    journals = {k: v for k, v in verified.items()
                if k not in ("archive_sha256", "primary_rows_sha256", "adjacent_manifest_matched")}
    return journals, {"archive": run["archive"],
                      "primary_rows_match": verified["primary_rows_sha256"] == run["primary_rows_sha256"],
                      "journal_match": verified["journal_sha256"] == run["journal_sha256"]
                      and verified["adjacent_manifest_matched"]}


def full_replay(table=None):
    """Recompute every registered complete sphere and compare it with the run manifest.

    Levels 1 and 2 are prepared again by the native kernel when the platform reproduces the release detector
    table. Larger levels need the external sphere producer. Those levels, and levels 1 and 2 on a platform whose
    table differs, are checked from their archived material rows, with every first arrival recomputed.
    """
    runs = json.loads((RUNS / "manifest.json").read_text())["runs"]
    checks = []
    with TemporaryDirectory(prefix="reciprocal-seam-table-") as directory:
        usable = release_table(directory, table)
        for run in runs:
            level, seed = run["level"], run["seed"]
            if level in REGENERATED_LEVELS and usable is not None:
                sphere = prepared_sphere(level, seed, table=usable)
                ports, loads = native_inputs(sphere.graph, sphere.reverse, sphere.rows)
                journals = simulate(ports, loads)
                comparison = compare_with_stored(run, sphere.rows, journals["journal_sha256"])
                if "electric_summary" in run:
                    comparison["electric_rows_match"] = sphere.electric_summary["electric_sha256"] == run["electric_summary"]["electric_sha256"]
                method = "native preparation and journals recomputed"
            else:
                journals, comparison = archived_check(run)
                method = "archived material, every first arrival recomputed"
            checks.append({"level": level, "seed": seed, "method": method, **comparison,
                           "productive_updates": journals["productive_updates"],
                           "terminal_seals": journals["terminal_seals"]})
    return usable is not None, checks


def schedule_name(value):
    if value in ("distance", "ascending", "descending"):
        return value
    try:
        return int(value)
    except ValueError as exc:
        raise ArgumentTypeError("use distance, ascending, descending or an integer dispatch seed") from exc


def main(argv=None):
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--level", type=int, default=2,
                        help="complete native sphere, level 1 or higher; each refinement quadruples the owners")
    parser.add_argument("--seed", type=int, default=PILOT_SEED, help="unsigned 64-bit native preparation seed")
    parser.add_argument("--observer", type=int, help="native owner ID to read")
    parser.add_argument("--observer-only", action="store_true",
                        help="recover just the selected completed journal in distance mode, without a full journal census")
    parser.add_argument("--round", type=int, choices=(0, 1, 2, 3), default=3,
                        help="0 preparation, 1 primary, 2 terminal native comparison, 3 completed journal")
    parser.add_argument("--electric-shot", type=int,
                        help="read signed primary flux on a matched preparation with this unsigned shot number")
    parser.add_argument("--schedule", type=schedule_name, default="distance",
                        help="distance for the exact closure or ascending, descending or an integer for direct asynchronous replay")
    parser.add_argument("--table", type=Path, help="reuse a hash-verified native detector table")
    parser.add_argument("--full", action="store_true",
                        help="recompute every registered complete sphere (levels 1-4) and compare it with the run manifest")
    args = parser.parse_args(argv)
    if args.electric_shot is not None and (args.observer is None or args.round != 1
                                           or not 0 <= args.electric_shot < 2**64):
        parser.error("--electric-shot needs an unsigned 64-bit shot number, --round 1 and --observer")
    if args.full:
        if (args.level, args.seed, args.observer, args.observer_only, args.round, args.schedule) != (
                2, PILOT_SEED, None, False, 3, "distance"):
            parser.error("--full takes no option other than --table")
        native, checks = full_replay(args.table)
        failed = [c["level"] for c in checks if not (c["primary_rows_match"] and c["journal_match"] and c.get("electric_rows_match", True))]
        report = {"release": RELEASE, "registered_complete_spheres": checks, "all_match": not failed}
        if not native:
            report["note"] = TABLE_NOTE
        print(json.dumps(report, indent=2))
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

    with TemporaryDirectory(prefix="reciprocal-seam-table-") as directory:
        table = release_table(directory, args.table)
        run = stored_run(args.level, args.seed)
        if table is None:
            if run is None or args.round != 3 or args.observer is not None or args.schedule != "distance":
                parser.exit(2, TABLE_NOTE + "\n")
            journals, comparison = archived_check(run)
            with np.load(RUNS / run["archive"], allow_pickle=False) as archive:
                electric, _, _ = primary_comparisons(archive["neighbors"], archive["reverse"],
                                                      archive["primary_rows"])
            print(json.dumps({"release": RELEASE, "level": args.level, "owners": owners, "seed": args.seed,
                              "round": 3, "method": "archived material, every first arrival recomputed",
                              "note": TABLE_NOTE, "journal_scope": "all observers on the complete enrolled sphere",
                              "electric_primary": electric, "journals": journals, "stored_run": comparison}, indent=2))
            return 0 if comparison["primary_rows_match"] and comparison["journal_match"] else 1
        sphere = prepared_sphere(args.level, args.seed, table=table, electric_shot=args.electric_shot or 0)
    result = {"release": RELEASE, "level": args.level, "owners": owners, "seed": args.seed,
              "round": args.round, "coupled": {"provenance": sphere.provenance, "summary": sphere.summary}}
    if args.observer is not None:
        result["observer"] = sphere.observer(args.observer, min(args.round, 2))
    if args.round >= 1:
        result["electric_archive"] = sphere.electric_summary
        electric, ports, loads = primary_comparisons(sphere.graph, sphere.reverse, sphere.rows,
                                                    observer=args.observer)
        result["electric_primary"] = electric
        if args.electric_shot is not None:
            result["electric_reading"] = sharp_readings(electric, args.seed, args.electric_shot)
            for receipt in result["electric_reading"]["seams"]:
                if receipt["outward_flux_change"] != sphere.electric[args.observer, receipt["slot"]]:
                    raise ValueError("Independent sharp-flux reader differs from the native cohort")
    if args.round == 3:
        if args.observer_only:
            result["observer"]["versioned_journal"] = observer_journal(ports, loads, args.observer)
            result["journal_scope"] = "one selected observer on the complete enrolled sphere"
        else:
            journals = simulate(ports, loads, observer=args.observer, schedule=args.schedule)
            if args.observer is not None:
                result["observer"]["versioned_journal"] = journals.pop("observer_journal")
            result["journal_scope"] = "all observers on the complete enrolled sphere"
            result["journals"] = journals
            if run is not None:
                result["stored_run"] = compare_with_stored(run, sphere.rows, journals["journal_sha256"])
                if "electric_summary" in run:
                    result["stored_run"]["electric_rows_match"] = (sphere.electric_summary["electric_sha256"] == run["electric_summary"]["electric_sha256"])
    print(json.dumps(result, indent=2))
    stored = result.get("stored_run")
    return 1 if stored and not (stored["primary_rows_match"] and stored["journal_match"] and stored.get("electric_rows_match", True)) else 0
