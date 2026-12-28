"""Acquire and independently trace the enrolled native single-unit flights."""

import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from ring import ARMS, CUT, FREE, prepare_books, signature  # noqa: E402

sys.path.insert(0, str(FREE))
from read import trace  # noqa: E402


def acquire(seed, refs):
    sys.path.insert(0, str(CUT))
    from acquire import Settlement, grants, paid_words, prepare, settle

    source, _, _, _, _, _, _ = prepare_books(seed)
    selected = defaultdict(set)
    for pair, compare in refs["contrasts"].items():
        for arm in pair.split("-"):
            selected[arm].update(compare["selected"].values())
    bank = Settlement(prepare(202, seed=seed, stock=4, reverse_priority=True)).advance()
    assert bank.settled and (bank.stock[bank.a.active] == 1).all()
    rows = {}
    for arm, launchers in sorted(selected.items()):
        mode, mask = ARMS[arm]
        clear = settle(bank, grants(mask, source["sourcePairs"], mode))
        assert (
            paid_words(bank, clear) == source["modes"][mode]["runs"][str(mask)]["words"]
        )
        rows[arm] = {
            str(h): paid_words(clear, settle(clear, [h])) for h in sorted(launchers)
        }
    print(seed, sum(map(len, rows.values())), "native releases", flush=True)
    return rows


def read(seed, refs, raw):
    data, graph, depth, _, edge, states, _ = prepare_books(seed)
    checked = {}
    traces = {}
    for arm, launchers in raw.items():
        for h, words in launchers.items():
            events, _ = trace(states[arm], words, int(h), data["sink"])
            traces[arm, h] = events
    for pair, outcomes in refs["contrasts"].items():
        a, b = pair.split("-")
        checked[pair] = rows = {}
        for role, start in outcomes["selected"].items():
            h = str(start)
            paths = [traces[key, h] for key in (a, b)]
            stops = signature(
                graph,
                data["sink"],
                depth,
                edge,
                *((row["ticket"][:2] for row in route) for route in paths),
            )
            i = stops["prior"]
            same_dates = True
            for j in range(i + 1):
                x, y = (route[j] for route in paths)
                same_dates &= x["issue"][1] == y["issue"][1]
                if j == i and stops["stop"] == "fork":
                    break
                same_dates &= x["ticket"] == y["ticket"]
                if x["to"] != data["sink"] and depth[x["to"]] > edge:
                    same_dates &= x["receipt"][1] == y["receipt"][1]
            assert dict(**stops, sameCommonDates=same_dates) == outcomes["expected"][h]
            # Verify the same contacting doors and all incremental local
            # receipt dates before the fork or common stopping event.
            earlier = list(zip(paths[0][:i], paths[1][:i], strict=True))
            for left, right in earlier:
                assert left["ticket"][:2] == right["ticket"][:2]
                u, v = left["ticket"][0], left["to"]
                assert (
                    left["issue"][1] - states[a][u]["credit"]
                    == right["issue"][1] - states[b][u]["credit"]
                )
                assert (
                    left["receipt"][1] - states[a][v]["credit"]
                    == right["receipt"][1] - states[b][v]["credit"]
                )
            last = [route[i] for route in paths]
            launch = [route[0] for route in paths]
            door_difference = last[1]["ticket"][1] - last[0]["ticket"][1]
            credit_difference = last[1]["issue"][1] - last[0]["issue"][1]
            assert door_difference % 3 == credit_difference % 3
            assert [r["issue"][1] for r in launch] == [
                states[key][start]["credit"] for key in (a, b)
            ]
            for mark, key, route in zip(last, (a, b), paths, strict=True):
                site = mark["ticket"][0]
                if i:
                    prior = route[i - 1]
                    assert (
                        prior["to"] == site and prior["receipt"][1] == mark["issue"][1]
                    )
                if mark["receipt"]:
                    assert mark["receipt"][1] > states[key][mark["to"]]["credit"]
            rows[role] = dict(
                launcher=start,
                status=stops["stop"],
                commonPrior=i,
                sameCommonDates=same_dates,
                launch=launch,
                previous=[r[i - 1] for r in paths] if i else [],
                stoppingTickets=last,
                fullFlightLengths=[len(r) for r in paths],
            )
    return checked


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--native", action="store_true")
    ap.add_argument("--record", action="store_true")
    opt = ap.parse_args()
    if not __debug__:
        ap.error("run with assertions enabled")
    refs = json.loads((HERE / "ring.json").read_text())
    archive = HERE / "flights.json.gz"
    if opt.native:
        native = {s: acquire(int(s), ref) for s, ref in refs.items()}
        raw = json.dumps(native, sort_keys=True, separators=(",", ":")).encode()
        if opt.record:
            archive.write_bytes(gzip.compress(raw, mtime=0))
        else:
            assert raw == gzip.decompress(archive.read_bytes())
    native = json.loads(gzip.decompress(archive.read_bytes()))
    readings = {s: read(int(s), ref, native[s]) for s, ref in refs.items()}
    dest = HERE / "receipts.json"
    if opt.record:
        dest.write_text(json.dumps(readings, sort_keys=True, indent=2) + "\n")
    else:
        assert json.loads(dest.read_text()) == readings
