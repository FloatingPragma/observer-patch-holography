"""Measure the pulse comparison after independently changing the source amounts at 0 and 3."""

import argparse
from collections import Counter
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from joint import CUT, acquire, after_source, book, incidence, load  # noqa: E402

SETTINGS = ((0, 0), (1, 0), (0, 1), (1, 1), (2, 0), (0, 2))
ORDINALS = ((0, 688), (0, 689), (0, 690), (1, 688), (1, 689))


def name(pair):
    return ",".join(map(str, pair))


def summarize(raw, src, donors):
    results = {}
    sites = {int(k): v for k, v in src["sites"].items()}
    pilot = load(HERE / "joint.json.gz")
    for pair in SETTINGS:
        key = name(pair)
        start = after_source(sites, book(raw[key + "/clearing"]))
        admitted = {
            h: row["debit"] - sites[h]["debit"] - (row["credit"] - sites[h]["credit"])
            for h, row in start.items()
        }
        assert {h: n for h, n in admitted.items() if n} == dict(Counter(donors[key]))
        words = book(raw[key + "/joint"])
        if pair in ((1, 0), (0, 1)):
            assert words == book(pilot[f"{10 if pair == (1, 0) else 11}/joint"])
        rec, _, _, issued, got, _, _ = incidence(start, words)
        emission = []
        launch_contacts = []
        received = []
        for i, (door, n) in enumerate(ORDINALS):
            ticket = (434, door, n)
            assert ticket not in issued or ticket in got
            emission.append(list(rec[issued[ticket]][:3]) if ticket in issued else None)
            launch_contacts.append(
                list(rec[got[ticket]][:3]) if ticket in got else None
            )
            r = next(
                (
                    row
                    for row in rec
                    if row[0] == 564 and row[3] >= 3 and row[5] & (1 << i)
                ),
                None,
            )
            received.append([r[1], r[2], list(r[4])] if r else None)
        interval = received[4][1] - received[3][1] if all(received[3:]) else None
        results[key] = dict(
            admittedAt0and3=[admitted[0], admitted[3]],
            emissions=emission,
            firstPayees=launch_contacts,
            at564=received,
            interval=interval,
        )
    base = results["0,0"]
    for row in results.values():
        row["matched"] = (
            None not in row["emissions"]
            and row["emissions"] == base["emissions"]
            and row["firstPayees"] == base["firstPayees"]
            and None not in row["at564"]
            and row["at564"][:4] == base["at564"][:4]
        )
    assert all(results[k]["matched"] for k in ("0,0", "1,0", "0,1"))
    z = base["interval"]
    for pair in SETTINGS[3:]:
        row = results[name(pair)]
        predicted = (
            z
            + pair[0] * (results["1,0"]["interval"] - z)
            + pair[1] * (results["0,1"]["interval"] - z)
        )
        row["additiveForecast"] = predicted
        row["forecastResidual"] = (
            row["interval"] - predicted if row["matched"] else None
        )
    for h in (434, 564):
        for phase in ("clearing", "joint"):
            assert raw["0,1/" + phase].get(str(h)) == raw["2,0/" + phase].get(str(h))
    for setting, flag in (("0,1", 11), ("2,0", 1)):
        st = after_source(sites, book(raw[setting + "/clearing"]))
        events, _, _, _, got, _, _ = incidence(st, book(raw[setting + "/joint"]))
        receipt = events[got[(43, 2, 657)]]
        assert receipt[:3] == (66, 3924, 1961) and receipt[5] == flag
    return results


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--native", action="store_true")
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("verification requires assertions")
    src = load(CUT / "nested_sources/books-202-1501.json.gz")
    donors = {name((a, b)): [0] * a + [3] * b + [9, 4, 1] for a, b in SETTINGS}
    datafile = HERE / "funding.json.gz"
    raw = (
        acquire(src, donors, ("joint",), True)
        if args.native or args.record
        else load(datafile)
    )
    data = summarize(raw, src, donors)
    for k, v in data.items():
        print(
            k,
            "matched",
            v["matched"],
            "interval",
            v["interval"],
            "prediction",
            v.get("additiveForecast"),
        )
    wire = json.dumps(raw, sort_keys=True, separators=(",", ":")).encode()
    receipt = HERE / "funding-readings.json"
    summary = json.dumps(data, sort_keys=True, indent=2) + "\n"
    if args.record:
        datafile.write_bytes(gzip.compress(wire, mtime=0))
        receipt.write_text(summary)
    assert (
        wire == gzip.decompress(datafile.read_bytes())
        and receipt.read_text() == summary
    )
