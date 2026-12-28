"""Interrogate two equally funded, zero-assay sources at the same paid receiver."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BASE = HERE.parent
lab = runpy.run_path(str(BASE / "acquire.py"))
meter = runpy.run_path(str(BASE / "range_reading/fixed_probe/acquire.py"))
sphere, detector, sources = (lab[k] for k in ("sphere", "DETECTOR", "SOURCES"))
issue = meter["issue"]


def fund(bank, ids, stations):
    sphere.advance_reserved(bank, Counter(ids[v] for v in stations), limit=0)


def observe(width):
    with gzip.open(BASE / "books.json.gz", "rt") as stream:
        original = json.load(stream)
    reporters, support = original["reporters"], original["support"]
    guides = lab["GUIDES"]
    contacts = {v for guide in guides for path in guide for v in path}
    avoid = contacts | {v for u in contacts for v in sphere.chart(u)} | set(support)
    park = min(set(reporters) - avoid - {detector})
    panels = []
    for priority in range(2):
        for g, guide in enumerate(guides):
            ready, ids, roster = lab["open_bank"](guide, reporters, width, priority)

            def inventory(bank):
                return dict(
                    reporters=lab["inventory"](bank, ids, reporters),
                    weightedStocks=meter["measure_stock"](bank, ids, support),
                )

            programs = {
                "A": (sources[0], sources[1], park),
                "B": (sources[2], sources[2], detector),
            }
            cases = {}
            for name in ("A", "B", "AB", "BA"):
                funding = [v for letter in name for v in programs[letter]]
                base = sphere.reserve(ready, [ids[v] for v in funding])
                source = []
                for letter in name:
                    left, right, balance = programs[letter]
                    fund(base, ids, [left, right, balance])
                    source.extend(issue(base, ids, v) for v in (left, right))
                branches = {}
                for probe in ("blank", "direct", "0", "1", "2"):
                    path = [] if probe in ("blank", "direct") else guide[int(probe)]
                    grants = (
                        [path[0]] if path else ([detector] if probe == "direct" else [])
                    )
                    bank = sphere.reserve(base, [ids[v] for v in grants])
                    if grants:
                        fund(bank, ids, grants)
                    steps = [issue(bank, ids, v) for v in path]
                    work = []
                    while True:
                        receipt = issue(bank, ids, detector)
                        work.append(receipt)
                        if receipt["status"]:
                            break
                        assert len(work) <= len(funding) + 1
                    branches[probe] = dict(steps=steps, work=work)
                cases[name] = dict(
                    funding=funding,
                    source=source,
                    inventory=inventory(base),
                    branches=branches,
                )
            panels.append(
                dict(guide=g, priority=priority, bare=inventory(ready), cases=cases)
            )
    return dict(park=park, panels=panels)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    first = observe(5)
    assert first == observe(9)
    raw = json.dumps(first, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if args.record:
        with out.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("80 interrogations reproduced on both physical collars.")
