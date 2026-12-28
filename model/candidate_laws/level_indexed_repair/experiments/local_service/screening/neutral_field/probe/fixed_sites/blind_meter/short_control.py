"""Compare every single-site source against a blank on one common checkout."""

import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from check import load, contacts  # noqa: E402
from meter import inventory, PROBE, signed  # noqa: E402


def acquire(main):
    acquisition = runpy.run_path(str(HERE / "acquire.py"))
    prepare, Settlement, funded = (
        acquisition[k] for k in ("prepare", "Settlement", "funded")
    )
    out = {}
    for reverse in (False, True):
        key = f"6200/{'reversed' if reverse else 'standard'}"
        root = Settlement(
            prepare(0, seed=6200, placement=1, stock=4, reverse_priority=reverse)
        ).advance()
        for tape in main[key]["trials"][0]["before"]:
            root, actual = funded(root, {PROBE: 1})
            assert actual == tape
        exposures = []
        for u in [None, *range(38)]:
            grants = {} if u is None else {u: 1}
            arm, hidden = funded(root, grants)
            _, probe = funded(arm, {PROBE: 1})
            exposures.append(dict(source=hidden, probe=probe))
        out[key] = exposures
    return out


def verify(main, sealed, witness):
    summary = {}
    for key, rows in witness.items():
        doors, priority = main[key]["doors"], main[key]["priority"]
        indices = sealed[key]["preparedHands"].copy()
        q = inventory(doors)[1]
        contacts(sealed[key]["opening"], doors, priority, indices)
        for flight in main[key]["trials"][0]["before"]:
            contacts(flight, doors, priority, indices)
        # Group only by the publicly visible post-source record. The full
        # pre-source train is identical on these independent copies.
        classes = defaultdict(list)
        for branch, row in enumerate(rows):
            classes[tuple(row["probe"])].append(branch)
        source_sites = [None, *range(len(doors))]
        signs = [0, *(signed(weight) for weight in q[:-1])]
        assert len(rows) == len(source_sites)
        for branch, (site, row) in enumerate(zip(source_sites, rows)):
            hands = indices.copy()
            for source, tape in ((site, row["source"]), (PROBE, row["probe"])):
                amounts = contacts(tape, doors, priority, hands)
                assert all(
                    sum(a[:3]) - sum(a[3:]) == int(u == source)
                    for u, a in enumerate(amounts)
                )
        mixed = [
            [source_sites[i] for i in c]
            for c in classes.values()
            if len({signs[i] for i in c}) > 1
        ]
        blank_class = next(c for c in classes.values() if 0 in c)
        summary[key] = dict(
            classes=len(classes),
            mixed=mixed,
            blankMatches=[source_sites[i] for i in blank_class],
            blankSigns=sorted({signs[i] for i in blank_class}),
        )
    return summary


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--acquire", action="store_true")
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    main = load("books.json.gz")
    path = HERE / "short-books.json.gz"
    if args.acquire:
        blob = json.dumps(acquire(main), sort_keys=True, separators=(",", ":")).encode()
        if args.record:
            with path.open("xb") as f:
                f.write(gzip.compress(blob, mtime=0))
        assert gzip.decompress(path.read_bytes()) == blob
    result = verify(main, load("sealed.json.gz"), load(path.name))
    raw = json.dumps(result, indent=2, sort_keys=True) + "\n"
    dest = HERE / "short-readings.json"
    if args.record:
        with dest.open("x") as f:
            f.write(raw)
    assert dest.read_text() == raw
    for key, v in result.items():
        print(
            key,
            v["classes"],
            "classes,",
            len(v["mixed"]),
            "mixed; signs matching blank",
            v["blankSigns"],
        )
