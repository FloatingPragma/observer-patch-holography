"""Reproduce the v3 first-arrival transport comparison."""

import argparse
import json
from pathlib import Path

from . import archives
from .capacity import selected_capacity, sphere_capacity
from .packet_law import packet_comparison
from .schedule import CapacityExceeded, execute_schedule
from .seal_comparison import compare_seals


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "capacity.json"


def sphere_result(level, cache=None):
    arrays = (archives.decode_sphere(HERE / Path(archives.SPHERE_FILES[1]).name, 1)
              if cache is None and level == 1 else archives.load_sphere(cache, level))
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


def records(cache=None):
    keys = (1,) if cache is None else archives.SPHERE_FILES
    result = {f"level{k}": sphere_result(k, cache) for k in keys}
    if cache is not None:
        for key in archives.SELECTED_STEMS:
            offsets, versions, slots, loads = archives.load_selected(cache, key)
            info = archives.selected_metadata(cache, key)
            section = selected_capacity(key, offsets, versions, slots)
            section.update(receiver=info["observer_native_address"], seed=info["base_seed"],
                           seal=info.get("seal_version"), first_halo=info["first_halo_version"])
            result[key] = section
            del offsets, versions, slots, loads
    return result


def check(result, expected, *, complete):
    if complete and result.keys() != expected.keys():
        raise ValueError("receipt coverage mismatch")
    for key, observed in result.items():
        if key not in expected or json.dumps(observed, sort_keys=True) != json.dumps(expected[key], sort_keys=True):
            raise ValueError(f"source replay differs from receipt at {key}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, help="replay all levels from the verified release cache")
    parser.add_argument("--check", action="store_true", help="compare regenerated results with the receipt")
    args = parser.parse_args()
    result = records(args.cache)
    if args.check:
        check(result, json.loads(RECEIPT.read_text(encoding="utf-8")), complete=args.cache is not None)
        print("Verified " + ", ".join(result))
    else:
        print("{\n" + ",\n".join(f"  {json.dumps(key)}: {json.dumps(section)}"
                                  for key, section in result.items()) + "\n}")


if __name__ == "__main__":
    main()
