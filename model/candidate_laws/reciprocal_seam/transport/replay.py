"""Reproduce the v3 first-arrival transport comparison."""

import argparse
import json
from pathlib import Path

from tools import strict_json

from . import archives
from .capacity import selected_capacity, sphere_capacity
from .packet_law import packet_comparison
from .schedule import CapacityExceeded, execute_schedule
from .seal_comparison import compare_seals


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "capacity.json"
RUNS = HERE.parent / "runs"


def sphere_result(level):
    arrays = archives.load_sphere(RUNS, level)
    result = sphere_capacity(*arrays)
    if level <= 2:
        for field in ("recorded_ingress", "any_predecessor"):
            peak = result[field]["peak"]
            fixed = field == "recorded_ingress"
            execute_schedule(*arrays, peak, preserve_ingress=fixed)
            if peak:
                try:
                    execute_schedule(*arrays, peak - 1, preserve_ingress=fixed)
                except CapacityExceeded:
                    pass
                else:
                    raise ValueError(f"{field} schedule succeeded below claimed optimum")
        result["packet_fifo"] = packet_comparison(*arrays)
        result["local_seal"] = compare_seals(*arrays)
    return result


def records(full=False):
    levels = archives.SPHERE_FILES if full else (1,)
    result = {f"level{k}": sphere_result(k) for k in levels}
    if full:
        for key in archives.SELECTED_STEMS:
            offsets, versions, slots, loads = archives.load_selected(RUNS, key)
            info = archives.selected_metadata(RUNS, key)
            section = selected_capacity(key, offsets, versions, slots)
            section.update(receiver=info["observer_native_address"], seed=info["base_seed"],
                           seal=info.get("seal_version"), first_halo=info["first_halo_version"])
            result[key] = section
            del offsets, versions, slots, loads
    return result


def check(result, expected, *, complete):
    required = ({f"level{k}" for k in archives.SPHERE_FILES} | set(archives.SELECTED_STEMS)
                if complete else {"level1"})
    if result.keys() != required or (complete and expected.keys() != required):
        raise ValueError("receipt coverage mismatch")
    for key, observed in result.items():
        if key not in expected or json.dumps(observed, sort_keys=True) != json.dumps(expected[key], sort_keys=True):
            raise ValueError(f"source replay differs from receipt at {key}")
        if key in ("level1", "level2"):
            fifo = observed["packet_fifo"]
            if any(fifo[field] for field in ("missing_from_packet", "spurious_in_packet", "changed_loads", "earlier")):
                raise ValueError(f"FIFO transport violates eventual agreement or causality at {key}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true", help="replay all eight journals from the deposited native runs")
    parser.add_argument("--check", action="store_true", help="compare regenerated results with the receipt")
    args = parser.parse_args()
    result = records(args.full)
    if args.check:
        check(result, strict_json.load(RECEIPT), complete=args.full)
        print("Verified " + ", ".join(result))
    else:
        print("{\n" + ",\n".join(f"  {json.dumps(key)}: {json.dumps(section)}"
                                  for key, section in result.items()) + "\n}")


if __name__ == "__main__":
    main()
