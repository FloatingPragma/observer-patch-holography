"""Read the deposited journals, certificates and alternative charts without running settlement."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
DATA = HERE / "data"
sys.path.insert(0, str(HERE))
import door
import field
import geometry
import tickets


def load(name):
    raw = (DATA / name).read_bytes()
    return json.loads(gzip.decompress(raw) if name.endswith(".gz") else raw)


def digest(value):
    data = json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    return sha256(data).hexdigest()


def compact_events(books, mode, trigger):
    """Reconstruct every event from the two originals without using fitted coordinates."""
    rows = {}
    for key, book in books.items():
        site = int(key)
        n = int(site == 0)
        c, d = book["credit"], book["debit"]
        sent = book["sent"][:]
        received = Counter()
        for word in bytes.fromhex(book["words"]):
            op = word & 7
            prior = n
            if op < 3:
                d += 1
                n -= 1
                sent[op] += 1
                event = (site, op, sent[op], 0)
            else:
                assert op < 6
                c += 1
                n += 1
                sender = book["priority"][op - 3]
                other = books[str(sender)]
                side = other["near"].index(site)
                received[sender, side] += 1
                event = (sender, side, other["sent"][side] + received[sender, side], 1)
            assert n >= 0 and event not in rows
            rows[event] = (event, site, c + d, c, word, prior, n)
            if (
                event == (*trigger, 0)
                and mode == "funded"
                or event == (*trigger, 1)
                and mode == "mixed"
            ):
                n += 1
        assert n == 0
    return rows


def field_readings():
    capture = load("reserve-trials.json.gz")
    flight = capture["cases"]["15"]
    expected = load("field.json")
    saved_chart = load("chart-events.json.gz")
    metric = load("metric.json")
    bounds = list(map(tuple, metric["bounds"]))
    trigger = tuple(load("recoil.json")["preparation"]["triggerTicket"])
    full = {
        m: geometry.concatenate(flight["prefix"], arm)
        for m, arm in flight["arms"].items()
    }
    core, _, _ = geometry.interval(full["withheld"], capture["sink"], *bounds)
    for mode, books in full.items():
        rec = expected["arms"][mode]
        assert digest(books) == rec["booksSHA256"]
        counts = tickets.audit_words(books, capture["sink"])
        assert counts.total() == rec["fullIssues"]
        events = compact_events(books, mode, trigger)
        assert len(events) == rec["fullLocalWords"]
        assert max(row[-2] for row in events.values()) == rec["maxLocalOccupation"]
        if mode == "mixed":
            assert list(events[(8, 1, 653, 0)][-2:]) == [2, 1]
            continue
        order, past, _ = geometry.interval(books, capture["sink"], *bounds)
        points, den = geometry.strict_coordinates(core, order, past)
        allowed = geometry.adjacent_axes(points)
        reserve = set(allowed) - {e[:3] for e in core}
        points, _ = geometry.tie_at_receipt(points, reserve, allowed)
        assert den == saved_chart[mode]["denominator"]
        for e, row in zip(order, saved_chart[mode]["events"], strict=True):
            assert [list(e), *events[e][1:], *points[e]] == row
        cuts = field.all_cuts(core, order, past, events, trigger, mode == "funded")
        assert all(v == rec["inMetricInterval"][k] for k, v in cuts.items())
    print(
        "Three grant-15 books and field charts match, including all 13,244 funded cuts."
    )


def recoil_readings():
    books, result = load("recoil-books.json.gz"), load("recoil.json")
    sink = load("reserve-trials.json.gz")["sink"]
    evidence = {}
    for name, arm in books.items():
        record = result["runs"][name]
        counts = Counter()
        receipts = []
        for exposure in arm["trials"]:
            counts.update(tickets.audit_words(exposure, sink))
            gate = exposure.get("19")
            if gate:
                c, v = gate["credit"], gate["credit"] + gate["debit"]
                for word in bytes.fromhex(gate["words"]):
                    v += 1
                    if (op := word & 7) >= 3:
                        c += 1
                        receipts.append([gate["priority"][op - 3], c, v, word >> 3])
        assert (
            receipts == record["gateReceipts"]
            and counts.total() == record["scienceIssues"]
        )
        route = tickets.one_path(arm["probe"], 19, sink)
        assert (
            len(route) == record["laterProbeIssues"]
            and digest(route) == record["laterRouteSHA256"]
        )
        assert digest(arm["probe"]) == record["laterAbsoluteBooksSHA256"]
        evidence[name] = counts
    for comparison in result["tests"]:
        x, y = comparison["arms"]
        px, py = books[x]["probe"], books[y]["probe"]
        assert px.keys() == py.keys()
        assert all(px[u]["words"] == py[u]["words"] for u in px)
        assert (
            sum(px[u] != py[u] for u in px)
            == comparison["laterStationsWithDifferentBookFields"]
        )
        assert (
            px["19"] == py["19"]
            and result["runs"][x]["laterRouteSHA256"]
            == result["runs"][y]["laterRouteSHA256"]
        )
        v, w = comparison["neighbours"]
        for edge in evidence[x].keys() | evidence[y].keys():
            assert evidence[x][edge] - evidence[y][edge] == int(edge[0] == v) - int(
                edge[0] == w
            )
    for station in books["boundary"]["trials"][0].values():
        words = bytes.fromhex(station["words"])
        assert [sum((w & 7) == side for w in words) for side in range(3)] == [1, 1, 1]
    print(
        "All recoil books match. The later probes took the same 200, 511, or 734 transfers within each pair."
    )


def shared_readings():
    cert = load("green-certificate.json.gz")
    forecast = load("door-forecast.json")
    calculated = door.predictions(cert["edges"], cert["vectors"])
    assert all(forecast[key] == value for key, value in calculated.items())
    books, result = load("door-books.json.gz"), load("door-readings.json")
    for s in door.PAIR:
        k = str(s)
        actual = result["sources"][k]
        measured = door.read(books[k], s, actual["grants"], forecast)
        assert all(actual[key] == value for key, value in measured.items())
        paid = tickets.audit_words(books[k], result["sink"])
        assert paid.total() == actual["allPayments"]
        assert (
            sum(n for (u, v), n in paid.items() if v == result["sink"])
            == actual["grants"]
        )
    fund, recipe = load("funding-books.json.gz"), load("funding-readings.json")
    for case, traces in fund.items():
        actual = door.audit(traces["books"], traces["injections"])
        assert all(recipe["cases"][case][key] == value for key, value in actual.items())
        if case in books:
            assert all(
                traces["books"][str(u)] == books[case][str(u)] for u in door.PAIR
            )
    print(
        "Certified ranges 70–82 and 44–58, held counts 76 and 51. All four local funding controls match."
    )


def compare_to_original(old, new):
    assert new.keys() == old.keys()
    hist = Counter()
    changed = 0
    for site, d in new.items():
        src = old[site]
        assert {k: v for k, v in d.items() if k != "words"} == {
            k: v for k, v in src.items() if k != "words"
        }
        for former, muted in zip(
            bytes.fromhex(src["words"]), bytes.fromhex(d["words"]), strict=True
        ):
            assert (former & 7) == (muted & 7)
            assert muted == former & ~(16 << 3)
            hist[(former >> 3, muted >> 3)] += 1
            changed += former != muted
    return dict(
        changedWords=changed,
        maskPairs={f"{a},{b}": n for (a, b), n in sorted(hist.items())},
        comparisonBookSHA256=digest(old),
    )


def muted_controls():
    original = load("reserve-trials.json.gz")["cases"]["15"]
    muted = load("muted-books.json.gz")
    expected = load("muted-readings.json")
    for mode, books in muted.items():
        old = geometry.concatenate(original["prefix"], original["arms"][mode])
        comparison = compare_to_original(old, books)
        assert all(expected["arms"][mode][k] == v for k, v in comparison.items())
        assert digest(books) == expected["arms"][mode]["nativeBookSHA256"]
    count = errors = 0
    for opening in expected["coldPredictionsThroughCredit256"].values():
        for forecast in opening.values():
            words = bytes.fromhex(forecast["fullPredictedBookHex"])
            histogram = Counter(w >> 3 for w in words if w & 7 >= 3)
            assert len(words) == forecast["words"] and histogram.total() == 256
            assert {str(k): v for k, v in histogram.items()} == forecast[
                "maskHistogram"
            ]
            assert 256 - max(histogram.values()) == forecast["bestConstantErrors"]
            count += len(words)
            errors += forecast["bestConstantErrors"]
    assert (count, errors) == (2050, 312)
    print(
        "Muted records checked across 23,083 late words. The best cold per-reader constants miss 312/1,024 arrivals."
    )


def main():
    if not __debug__:
        raise RuntimeError("Run with Python assertions enabled.")
    inventory = load("inventory.json")
    for name, digest_ in inventory["sha256"].items():
        assert sha256((DATA / name).read_bytes()).hexdigest() == digest_, name
    assert json.loads(json.dumps(geometry.report())) == load("metric.json")
    print(
        "Native lineages, both metric fits, 2,026 tracked transfers and the 51-transfer timelike bracket match."
    )
    field_readings()
    muted_controls()
    recoil_readings()
    shared_readings()


if __name__ == "__main__":
    main()
