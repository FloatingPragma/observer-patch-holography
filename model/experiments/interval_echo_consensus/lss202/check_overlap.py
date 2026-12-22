"""Compare every observer record on a previously reported Interval Echo cut."""

import argparse
import json
from pathlib import Path

import numpy as np

from . import SCHEMA


def integer_suffixes(array):
    if not 1 <= array.shape[-1] <= 8:
        raise ValueError("Overlap needs owner suffixes within unsigned 64-bit range")
    value = np.zeros(array.shape[:-1], dtype=np.uint64)
    for part in np.moveaxis(array, -1, 0):
        value <<= 8
        value |= part
    return value


def compare(prior, expanded):
    with np.load(prior, allow_pickle=False) as old, np.load(expanded, allow_pickle=False) as new:
        old_meta, new_meta = (json.loads(src["metadata"].tobytes()) for src in (old, new))
        for field in ("schema", "seed", "sweeps", "center"):
            if old_meta[field] != new_meta[field]:
                raise ValueError(f"Cannot compare differing {field}")
        if new_meta["schema"] != SCHEMA:
            raise ValueError("Expected Interval Echo records")

        current = integer_suffixes(new["owner_suffixes"])
        previous = integer_suffixes(old["owner_suffixes"])
        delta = int(old_meta["address_base"]) - int(new_meta["address_base"])
        if not 0 <= delta <= np.iinfo(np.uint64).max - int(previous[-1]):
            raise ValueError("Overlap address offsets exceed the declared range")
        previous += np.uint64(delta)
        rows = np.searchsorted(current, previous)
        if np.any(rows >= len(current)) or not np.array_equal(current[rows], previous):
            raise ValueError("The new cut does not contain the prior owner set")

        fields = ("initial_masks", "rounds", "partners", "gateway_ports", "gateway_initial")
        for name in fields:
            whole = new[name]
            if not np.array_equal(whole[rows], old[name]):
                raise ValueError(f"Overlap differs in {name}")
            del whole
        old_peer = integer_suffixes(old["gateway_suffixes"])
        # First-ring peers may be beyond the prior outermost reported address.
        if delta > np.iinfo(np.uint64).max - int(old_peer.max()):
            raise ValueError("Overlap gateway address offsets exceed the declared range")
        old_peer += np.uint64(delta)
        new_peer = integer_suffixes(new["gateway_suffixes"][rows])
        if not np.array_equal(new_peer, old_peer):
            raise ValueError("Overlap differs in full gateway addresses")
        return {"compared_owners": len(rows), "compare_through_round": old_meta["sweeps"],
                "shared_fields": [*fields, "gateway_addresses"]}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("prior", type=Path)
    parser.add_argument("expanded", type=Path)
    args = parser.parse_args()
    print(json.dumps(compare(args.prior, args.expanded), indent=2))


if __name__ == "__main__":
    main()
