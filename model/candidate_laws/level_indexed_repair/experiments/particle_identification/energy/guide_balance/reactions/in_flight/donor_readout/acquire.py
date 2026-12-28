"""Acquire the two-credit receiver readings with fixed donor markings."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
GUIDE = HERE.parents[2]
sys.path.insert(0, str(HERE.parents[1]))
from in_flight.acquire import expose, opening, pages
from measure import whole
from relay_native import capture

MARKS = {
    "coded": (3, 12, 5, 10, 6, 9),
    "joined": (3, 3, 5, 5, 6, 6),
    "swapped": (12, 3, 5, 10, 6, 9),
    "blank": (0, 0, 0, 0, 0, 0),
}


def work_after_capture(bank, ids, batches):
    receiver = ids[1841]
    charges = [ids[u] for batch in batches for u in batch]
    flight = whole.reserve(bank, charges)
    goal = 0
    for batch in batches:
        goal += len(batch)
        whole.advance_reserved(flight, [ids[u] for u in batch], limit=0)
        while flight.credit[receiver] < goal:
            assert not flight.settled
            whole.advance_reserved(flight, limit=1)
    assert flight.credit[receiver] == goal and flight.debit[receiver] == 0
    capture_pages = pages(flight, ids)
    arms = []
    for dose in (0, 1):
        grants = [receiver] * dose
        detector = whole.reserve(flight, grants)
        whole.advance_reserved(detector, grants, limit=0)
        while not detector.debit[receiver] and not detector.settled:
            whole.advance_reserved(detector, limit=1)
        after = pages(detector, ids)
        assert all(after[u].startswith(raw) for u, raw in capture_pages.items())
        arms.append(
            {
                u: raw[len(capture_pages.get(u, "")) :]
                for u, raw in after.items()
                if raw != capture_pages.get(u, "")
            }
        )
    return capture_pages, arms


def run(collar):
    guides = json.loads(gzip.decompress((GUIDE / "books.json.gz").read_bytes()))
    result = {}
    for name, guide in guides.items():
        unmarked, ids = opening(guide, (), collar)
        donors = [
            donor
            for inlet in ("0", "2", "4")
            for donor in guide["ports"][inlet]["donors"]
        ]
        assert not unmarked.tape.size and all(
            unmarked.mask[ids[donor]] == 0 for donor in donors
        )
        group = {}
        for placement, codes in MARKS.items():
            mask = unmarked.a.mask.copy()
            for donor, code in zip(donors, codes, strict=True):
                mask[ids[donor]] = code
            bank = whole.Settlement(replace(unmarked.a, mask=mask)).advance()
            group[placement] = {
                k: capture(bank, ids, 1841, row["funding"])
                for k, row in guide["cases"].items()
            }
            if placement == "coded":
                group["work"] = {}
                for k, row in guide["cases"].items():
                    observed, arms = work_after_capture(bank, ids, row["funding"])
                    assert observed == group["coded"][k]
                    group["work"][k] = arms
                group["probe"] = {
                    k: expose(bank, ids, row["funding"], (2000, 1896))
                    for k, row in guide["cases"].items()
                    if k.startswith("0,2/")
                }
        result[name] = group
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--collar", type=int, default=3)
    args = parser.parse_args()
    raw = json.dumps(run(args.collar), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if args.record:
        target.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Donor-coded flights and disturbed controls reproduce the archive.")
