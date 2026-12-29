"""Read the calibrated remote listener at the first ordinary payout from D."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
MICRO = HERE.parents[4] / "openwave/charge/coverage/central/optical_product"
READ = run_path(str(MICRO / "read.py"))
D, W = READ["NAMES"]["D"], READ["NAMES"]["W"]
SITES, load = READ["SITES"], READ["load"]
priced = run_path(str(HERE / "joined_read.py"))["FLUX"]["priced"]


def acquire(width):
    native = run_path(str(MICRO / "acquire.py"))
    lab, drive, exp, phase = (native[k] for k in ("LAB", "DRIVE", "EXP", "PHASE"))
    one = run_path(str(HERE / "first_handoff.py"))["one"]
    previous = load(HERE / "first_handoff.json.gz")["rows"]
    surveys = load(HERE / "incident_faces.json.gz")
    records = {}
    for sense in (1, -1):
        for case in ("flight", "last"):
            mesh, ids, starts = drive["mount"](width, sense, case, "V-first")
            for door, v in enumerate(lab["peers"](D)):
                tag = f"{sense}/{case}/{D}/{v}"
                for setting in ("original", "low", "high"):
                    ref = previous[tag]
                    hand = mesh.hand.copy()
                    hand[ids[D]] = door
                    if setting != "original":
                        arms = surveys["rows"][f"{sense}/{case}/{setting}/{door}"][
                            "knobs"
                        ]
                        for u, side in zip(surveys["knobs"], arms, strict=True):
                            hand[ids[u]] = side
                    cold = lab["SP"]["Settlement"](replace(mesh, hand=hand)).advance()
                    assert cold.settled and not lab["book"](cold)
                    funds = [ids[u] for u in starts]
                    bank = lab["reserve"](cold, funds)
                    lab["admit"](
                        bank, funds, limit=len(ref["prefix"]) // 4 + starts[0] % 2
                    )
                    book = lab["book"](bank)
                    route = drive["READ"]["path_of"](book, starts[0])
                    assert exp["RIG"]["serialize"](book, route) == ref["prefix"]
                    for cut in ("available", "after"):
                        if cut == "after":
                            assert one(bank, ids, D, v) == ref["pay"]
                        panel = {u: exp["assay"](bank, ids, u) for u in SITES}
                        assert panel[D] == ref[cut][str(D)]
                        if v in SITES:
                            assert panel[v] == ref[cut][str(v)]
                        receipts = {}
                        for mode, u in (("W", W), ("D", D)):
                            receipts[mode] = phase["readout"](
                                bank, ids, path=SITES, pattern=(u,), warm=0, period=105
                            )
                        records[f"{setting}/{tag}/{cut}"] = {
                            "prices": panel,
                            "p": receipts,
                        }
    return records


def read(rows):
    training = load(MICRO / "books.json.gz")
    code = {m: READ["learn"](training, m) for m in "WD"}
    table = READ["transitions"]()
    handoffs = load(HERE / "first_handoff.json.gz")["rows"]
    faces = load(HERE / "incident_faces.json.gz")
    canonical = {}
    seen = set()
    for setting in ("original", "low", "high"):
        for sense in (1, -1):
            for case in ("last", "flight"):
                for door, v in enumerate(READ["peers"](D)):
                    tag = f"{sense}/{case}/{D}/{v}"
                    earlier = handoffs[tag]
                    for cut in ("available", "after"):
                        key = f"{setting}/{tag}/{cut}"
                        row = rows[key]
                        seen.add(key)
                        assert set(row["p"]) == {"W", "D"}
                        assert row["prices"][str(D)] == earlier[cut][str(D)]
                        if setting != "original":
                            target = faces["rows"][f"{sense}/{case}/{setting}/{door}"][
                                cut
                            ]
                            for u in set(row["prices"]) & set(target):
                                assert row["prices"][u] == target[u]
                        panel = priced(row["prices"], SITES)
                        initial, _ = READ["clear"](panel, SITES)
                        pair = []
                        for m in "WD":
                            word = READ["word"](row["p"][m])
                            assert word == READ["view"](table, initial, m)
                            pair.append((code[m][READ["circle"](word)], word))
                        # The B substitute before payment supplies the reference.
                        # Both physical senses, both cuts and 1940 must match it.
                        k = setting, door
                        assert canonical.setdefault(k, tuple(pair)) == tuple(pair)
    assert seen == set(rows) and len(seen) == 72
    labels = {k: tuple(symbol for symbol, _ in pair) for k, pair in canonical.items()}
    assert {
        s: [labels[s, d] for d in range(3)] for s in ("original", "low", "high")
    } == {
        "original": [(1, 1), (0, 1), (2, 1)],
        "low": [(1, 2), (1, 0), (2, 1)],
        "high": [(2, 0), (0, 2), (0, 0)],
    }
    crossed = [v for (s, _), v in canonical.items() if s != "original"]
    assert len({tuple(a for a, _ in pair) for pair in crossed}) == 6
    for m in range(2):
        words = [pair[m][1] for pair in crossed]
        assert len(set(words)) == 6
        assert len({READ["circle"](word) for word in words}) == 3
    print(
        "P's six dated patterns on either probe distinguish both face settings and all three future payees."
    )
    print(
        "Two independently trained ternary readings on matched copies retain all six distinctions with the starting slots forgotten."
    )
    print(
        "Before and after each of the 36 first payments, each complete diagnostic word agrees."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--native", action="store_true")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__ or (args.record and not args.native):
        raise SystemExit("Enable assertions. Recording requires a native acquisition.")
    path = HERE / "p_survey.json.gz"
    if args.native:
        data = acquire(3)
        assert data == acquire(4)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        if args.record and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert raw == gzip.decompress(path.read_bytes())
    read(load(path))
