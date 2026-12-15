"""Check the local stop comparison with or without the pinned Collider input."""

import argparse
import json

from . import alignment as a, contact


def compare(data):
    results = a.run(data)
    for group, row in zip(data["groups"], results, strict=True):
        records = a.packets(group)
        offsets = row["offsets"]
        regular = contact.audit(records, offsets, 1, use_ends=True)
        slow = contact.audit(records, offsets, 2, use_ends=True)
        original = contact.audit(records, offsets, 2)
        row.update(regular_control=regular, slow_control=slow,
                   intervening=contact.extra(records, offsets, slow),
                   original_budget=contact.extra(records, offsets, original))
    return results


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", help="Path to the pinned quantum_flight.json")
    path = parser.parse_args().source
    stored = json.loads(a.TRACE.read_bytes())
    if path and a.extract(path) != stored:
        raise ValueError("Released contrasts differ")
    print(json.dumps(compare(stored), indent=2, allow_nan=False))
