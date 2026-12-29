"""Verify the two local clocks, all paid ticket chains and the held mirror."""

from argparse import ArgumentParser
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
STOCK = HERE.parents[2]
CUT = next(p for p in HERE.parents if p.name == "cut_variance")


def stamp(event):
    return [event["page"], event["credit"]]


def decode(unpack, sites, arm, route, way, mode, record):
    turn = 1 if way == 0 else -1
    path = route["path"][::turn]
    clocks = route["clockPayers"][::turn]
    caller, mirror = path[0], path[-1]
    book, receipts = unpack(record["words"], arm["starts"], sites)
    for h, payer in zip((caller, mirror), clocks):
        turns = sum(e["kind"] == "in" and e["payer"] == payer for e in book[h])
        assert sum(e["kind"] == "out" for e in book[payer]) == 3 * turns
    walk = path + path[-2::-1]
    n = len(path) - 1
    last_page = 0
    tagged = []
    ignored = []
    for u, v in zip(walk, walk[1:]):
        issues = [e for e in book[u] if e["kind"] == "out" and e["page"] > last_page]
        out = next((e for e in issues if e["payee"] == v), None)
        if out is None:
            assert mode == "blocked" and len(tagged) == n
            break
        got = receipts[out["ticket"]]
        ignored.append(sum(e["page"] < out["page"] for e in issues))
        tagged.append((out, got))
        last_page = got["page"]
    assert len(tagged) == (n if mode == "blocked" else 2 * n)
    assert [list(x["ticket"]) for x, _ in tagged] == record["tags"]
    launch = tagged[0][0]
    arrival = tagged[n - 1][1]
    assert sites[mirror]["near"].index(path[-2]) == route["chordDoors"][::turn][-1]
    assert launch["ticket"][1] == route["chordDoors"][::turn][0]
    row = dict(
        caller=caller,
        mirror=mirror,
        launch=stamp(launch),
        mirrorIn=stamp(arrival),
        orderedTickets=record["tags"],
        extraIssues=ignored,
        clockPayers=clocks,
        radialDoors=route["radialDoors"][::turn],
        chordDoors=route["chordDoors"][::turn],
    )
    after = [e for e in book[mirror] if e["page"] > arrival["page"]]
    if mode == "blocked":
        assert not any(e["kind"] == "out" for e in after)
        assert [e["payer"] for e in after] == [clocks[1], clocks[1]]
        row["closingMirrorMarker"] = stamp(after[-1])
        return row
    reply = tagged[n][0]
    end = tagged[-1][1]
    ct = [
        e
        for e in book[caller]
        if launch["page"] < e["page"] <= end["page"] and e["kind"] == "in"
    ]
    mt = [e for e in after if e["page"] <= reply["page"] and e["kind"] == "in"]
    assert end["credit"] - launch["credit"] == len(ct) and reply["credit"] - arrival[
        "credit"
    ] == len(mt)
    assert (
        all(e["payer"] == clocks[1] for e in mt) and ct[-1]["ticket"] == end["ticket"]
    )
    assert mode != "delayed" or len(mt) >= 2
    cc = Counter(e["payer"] for e in ct)
    row.update(
        mirrorOut=stamp(reply),
        receive=stamp(end),
        turnaround=len(mt),
        span=len(ct),
        callerTicker=cc[clocks[0]],
        callerReceipts=dict(cc),
        mirrorReturnDoor=reply["ticket"][1],
    )
    # Test the service account against both measured clock streams.
    hold = 2 if mode == "delayed" else 0
    assert row["callerTicker"] == n + hold + (sum(ignored[1:]) if mode != "fast" else 0)
    assert row["turnaround"] == hold + (ignored[n] if mode != "fast" else 0)
    row["extraCallerReceipts"] = len(ct) - row["callerTicker"] - 1
    return row


def run():
    radial = run_path(str(STOCK / "parity/ranging/read.py"))
    load = radial["load"]
    geo = load(CUT / "books-202-1500.json.gz")
    sites = {int(h): s for h, s in geo["sites"].items()}
    old = load(STOCK / "parity/fresh/books.json.gz")["1525"]["arms"]
    sector = load(HERE.parent / "books.json.gz")["trials"]["primary"][:63]
    archive = load(HERE / "books.json.gz")
    routes = run_path(str(HERE / "paths.py"))["register"](sites, radial["rays"](sites))
    assert routes == archive["routes"]
    results = {}
    original = {}
    for home, mask in ((9, 1), (4, 2), (6, 4)):
        h = str(home)
        arm = archive["sources"][h]
        original[h] = old[f"{mask}/3"]["source"]
        assert sum(w["source"] == original[h] for w in sector) == 21
        windows = {}
        for name, route in routes.items():
            if "reason" in route:
                continue
            assert all(
                a != b for a, b in zip(route["radialDoors"], route["chordDoors"])
            )
            for way in (0, 1):
                checks = {}
                signal_issues = []
                for mode in ("paced", "fast", "delayed", "blocked"):
                    key = f"{name}/{way}/{mode}"
                    record = arm["windows"][key]
                    w = decode(radial["unpack"], sites, arm, route, way, mode, record)
                    windows[key] = checks[mode] = w
                    if mode != "blocked":
                        signal_issues.append(
                            {
                                h: [
                                    w
                                    for w in bytes.fromhex(
                                        record["words"].get(str(h), "")
                                    )
                                    if w & 7 < 3
                                ]
                                for h in route["path"]
                            }
                        )
                first, fast, delayed, blocked = (
                    checks[m] for m in ("paced", "fast", "delayed", "blocked")
                )
                assert signal_issues[0] == signal_issues[1] == signal_issues[2]
                assert (
                    first["orderedTickets"]
                    == fast["orderedTickets"]
                    == delayed["orderedTickets"]
                )
                assert (
                    blocked["orderedTickets"]
                    == first["orderedTickets"][: len(route["path"]) - 1]
                )
                assert first["launch"] == delayed["launch"] == blocked["launch"]
                assert first["mirrorIn"] == delayed["mirrorIn"] == blocked["mirrorIn"]
                assert delayed["turnaround"] == first["turnaround"] + 2
        results[h] = windows
    comparative = {}
    for a, b in (("9", "4"), ("9", "6"), ("4", "6")):
        pair = {}
        for mode in ("paced", "fast", "delayed", "blocked"):
            counts = Counter()
            differing = []
            for key, x in results[a].items():
                if not key.endswith("/" + mode):
                    continue
                y = results[b][key]
                caller = str(x["caller"])
                z = []
                for arm in (a, b):
                    r = archive["sources"][arm]
                    words = r["windows"][key]["words"][caller]
                    z.append(
                        (original[arm].get(caller, ""), r["starts"][caller], words)
                    )
                if z[0] != z[1]:
                    counts["completeCallerWordDiff"] += 1
                if z[0][-1] != z[1][-1]:
                    counts["freshCallerWordDiff"] += 1
                if x["orderedTickets"] != y["orderedTickets"]:
                    counts["tagDiff"] += 1
                if mode != "blocked":
                    if x["span"] != y["span"]:
                        counts["spanDiff"] += 1
                        same = (x["orderedTickets"][0], x["orderedTickets"][-1]) == (
                            y["orderedTickets"][0],
                            y["orderedTickets"][-1],
                        )
                        counts["sameEndpointIdsDiff"] += int(same)
                        differing.append([key, x["span"], y["span"], same])
                    if x["turnaround"] != y["turnaround"]:
                        counts["waitDiff"] += 1
            pair[mode] = dict(counts=counts, spanDifferences=differing)
        comparative[f"{a}-{b}"] = pair
    return dict(routes=routes, sources=results, comparisons=comparative)


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    o = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    result = run()
    raw = json.dumps(result, separators=(",", ":"), sort_keys=True).encode()
    p = HERE / "readings.json.gz"
    if o.record:
        p.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print(
        {
            key: {m: r["counts"] for m, r in value.items()}
            for key, value in result["comparisons"].items()
        }
    )
