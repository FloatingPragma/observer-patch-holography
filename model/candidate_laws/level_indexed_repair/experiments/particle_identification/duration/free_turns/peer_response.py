"""Calibrate changes when the first response of each release can differ."""

from pathlib import Path
from runpy import run_path
import json
import sys

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "peer_span_read.py"))
A, C, K, add, graph, gap = (S[k] for k in ("A", "C", "K", "add", "graph", "gap"))
ranks = run_path(str(S["FLIGHT"] / "windows.py"))["ranks"]
integrate = run_path(str(S["FLIGHT"] / "dual_memory.py"))["integrate"]
PINS = {
    "first": "d9ec0bf0b2990032bff2aa7a95c17761ce4b14753836215e478be574c83e2f7f",
    "loop": "87aaf1af49a6a2fd6a33715a5efb8b3c04fb8cd3625e46e584015aa165d262c8",
    "repeat": "77d41c5423920009cf763845444091f6e39254f8bf60326fe2331fbfcbf21e99",
}
SPLITS = {
    "seven": "6371bbb36ce3c39668b8e4b7e53c28da02fcf218cc4c3b38d759637ed0b4ed58",
    "match": "976a480e2ac1e0e95a05ccedb8a7e199505eaabd534f494571dcdc218cf0aec6",
}
# Add epsilon times the value below on a first single response only.
SHIFT = {(18, 9, 18): 1, (18, 35, 18): -1, (33, 52, 79): 1, (52, 35, 52): -1,
         (108, 79, 52): -1, (108, 79, 110): -1, (108, 145, 108): 1}


def first_receipts(chart, books, homes):
    """Receipts before the first issue. The bit resets at the release cut."""
    for u in homes:
        slots = chart[u][1]
        for op in bytes.fromhex(books.get(str(u), "")):
            if op < 3:
                break
            yield slots[op-3], u, 1


def initial_singles(chart, books, homes):
    """Add only immediate single responses at the start of a calibration."""
    for u in homes:
        word = bytes.fromhex(books.get(str(u), ""))
        if len(word) < 2 or word[0] < 3 or word[1] >= 3 or (len(word) > 2 and word[2] < 3):
            continue
        p, v = chart[u][1][word[0]-3], chart[u][0][word[1]]
        if p in homes and v in homes:
            yield (p, u, 1), (u, v, 1), (p, u, (p,), v, 1, 0), (p,)


def evidence(chart, books, homes, launch):
    initial = set(first_receipts(chart, books, homes))
    edges = list(A["local_passages"](chart, books, homes, launch))
    if not launch:
        edges.extend(initial_singles(chart, books, homes))
    groups = K["intakes"](chart, books)
    assert all(a in groups and d in groups for a, d, _, _ in edges)
    return [(a, d, (*t, groups[d], a in initial), p) for a, d, t, p in edges]


def counterexample(chart, data, previous):
    """The original pulses discarded first intakes. Check every flight edge."""
    live = [*previous.values(), *(case for name in ("span", "change", "race")
                                 for case in data[name]["cases"].values())]
    assert len(live) == 35
    for case in live:
        books = case["books"]
        sites = set(map(int, books))
        edges = evidence(chart, books, sites, True)
        ranks(chart, books, edges)
        shifts = {t: SHIFT.get((t[0], t[1], t[3]), 0) for _, _, t, _ in edges
                  if t[-1] and t[2] == (t[0],) and t[4:6] == (1, 0)}
        offsets = integrate(edges, shifts)
        if case is data["change"]["cases"]["0/1/early"]:
            assert offsets[33, 16, 2] - offsets[33, 16, 1] == -1
            assert offsets[27, 12, 2] == offsets[27, 12, 1]
        if case is data["change"]["cases"]["0/0/early"]:
            for p, h in ((33, 16), (27, 12)):
                assert offsets[p, h, 2] == offsets[p, h, 1]


def calibration_books(chart, training):
    records = {}
    for name, pin in PINS.items():
        archive = S["load"](f"peer_{name}.json.gz", pin)
        A["extend"](chart, archive)
        records[name] = archive["cases"]
        for row in archive["cases"].values():
            S["ORDER"]["ledger"](row["books"], chart, 6452)
    first, loop, repeat = (records[k] for k in PINS)
    assert len(first) == 8 and len(loop) == 4 and len(repeat) == 5
    for i in (0, 1):
        for u in (27, 44, 16, 33):
            row = first[f"{i}/{u}"]
            assert [g[::2] for g in row["grants"]] == [[u, 97]]
            training.append(row["books"])
        for m in (2, 3):
            result = loop[f"{i}/{m}"]
            assert [g[::2] for g in result["grants"]] == [[27, 1], [69, m]]
            end = [67, 69, -27] if i+m == 3 else [67, -27, 69] if i == 0 else [69, -27, 67]
            assert C["entries"](chart, result["books"], 44)[:7] == [27, 69, -67, -69] + end
    assert [g[::2] for g in repeat["44"]["grants"]] == [[27, 1], [69, 2], [67, 1], [94, 1]]
    changed = repeat["44"]["books"]
    assert C["entries"](chart, changed, 44)[:7] == [27, 69, -67, -69, 67, 69, -27]
    assert C["entries"](chart, changed, 67)[:5] == [-42, 44, -94, 94, -44]
    assert C["entries"](chart, changed, 94)[:3] == [-129, 67, -67]
    for arm in (29, 31):
        for buyer in (29, 31):
            row = repeat[f"{arm}/{buyer}"]
            assert [g[::2] for g in row["grants"]] == [[27, 3], [71, 2], [buyer, 1]]
            books = row["books"]
            assert C["entries"](chart, books, 46)[:8] == [27, 71, -71, -31, 31, -27, 27, 71]
            start = [-14]*(buyer == 31) + [14]*(arm == 31) + [46, -46]
            assert C["entries"](chart, books, 31)[:len(start)] == start
    return [v["books"] for v in (*loop.values(), *repeat.values())]


def first_path(edges, i):
    root = 12, 27, 1
    short, direct = A["trace"](edges, root, [27, 12])
    path = [27, 44, 67] + [94, 67]*i + [44, 69, 44, 27, 46, 71, 46, 31, 46, 27, 12]
    long, branch = A["trace"](edges, root, path)
    assert (short, long) == ((27, 12, 1), (27, 12, 2))
    return add(branch, direct, -1)


def routes(edges, i, j):
    """Trace both contacts on the flight without fitting its circuit equations."""
    other = [16, 7, 18, 7, 0, 7, 16, 33, 52] + [35, 52]*j + [33, 16]
    end, loop = A["trace"](edges, (33, 16, 1), other)
    assert end == (33, 16, 2)
    return first_path(edges, i), loop


def calibrate(chart, homes, pulses, controls):
    fits = []
    for books, launch in [(b, False) for b in pulses] + [(b, True) for b in controls]:
        edges = evidence(chart, books, homes, launch)
        ranks(chart, books, edges)
        fits.append(edges)
    assert len(pulses) == 25
    cal = A["Calibration"](*fits, select=K["W"]["thin"])
    unit = gap(graph(fits[0]), 5, 12, 2)
    assert sum(unit.values()) == 2
    return cal, unit


def compare(chart, homes, pulses, controls, changes):
    assert len(controls) == 9
    cal, unit = calibrate(chart, homes, pulses, controls)

    def read(label):
        i, j, _ = label.split("/")
        edges = evidence(chart, changes[label]["books"], homes, True)
        return routes(edges, int(i), int(j))

    base = read("0/0/late")
    assert len(changes) == 8
    for label in changes:
        bits = [int(x) for x in label.split("/")[:2]]
        for row, control, n in zip(read(label), base, bits, strict=True):
            diff = add(row, control, -1)
            assert cal.implies(add(diff, unit, -n))


def new_cases(chart, name, pin):
    archive = S["load"](f"peer_{name}.json.gz", pin)
    A["extend"](chart, archive)
    for row in archive["cases"].values():
        S["ORDER"]["ledger"](row["books"], chart, 6452)
    return archive["cases"]


def split_readings(chart, books):
    """Use disjoint local books on this flight. No trigger or mount labels."""
    left = {12, 27, 44, 67, 94, 69, 46, 71, 31}
    right = {0, 7, 16, 18, 33, 52, 79, 35}
    assert left.isdisjoint(right)

    def panel(sites):
        part = {str(h): books[str(h)] for h in sites if str(h) in books}
        return evidence(chart, part, sites, True)

    a = panel(left)
    to = next(v for v in C["entries"](chart, {"67": books["67"]}, 67) if v < 0)
    assert to in (-44, -94)
    at12 = first_path(a, int(to == -94))
    b = graph(panel(right))
    at7, at18 = gap(b, 16, 7, 2), gap(b, 7, 18)
    # These are rotations of one circuit, so count them only once.
    assert at7 == at18
    return at12, at7


def whole_intervals(chart, homes, pulses, controls, changes):
    seven = new_cases(chart, "seven", SPLITS["seven"])
    assert len(seven) == 6
    opening = [[12, 328, 1], [46, 179, 1]]
    for name in ("direct", "later"):
        row = seven[name]
        assert row["grants"] == opening + [[5, 421, 1], [25, 222, 1]] * (name == "later")
        assert C["entries"](chart, row["books"], 27)[:7] == [12, 46, -12, -44, 12, 44, -46]

    def verify(cal, unit, books, i, j):
        at12, at7 = split_readings(chart, books)
        assert cal.implies(add(at12, unit, -(6+i)))
        assert cal.implies(add(at7, unit, -(5+j)))

    # The first eight need only the later response at 27. No test flight
    # supplies a calibration equation, even for the final four comparisons.
    trained = [*controls, seven["later"]["books"]]
    cal, unit = calibrate(chart, homes, pulses, trained)
    for key, row in changes.items():
        i, j, _ = key.split("/")
        verify(cal, unit, row["books"], int(i), int(j))

    pair = new_cases(chart, "match", SPLITS["match"])
    assert set(pair) == {"short", "long"}
    assert pair["short"]["grants"] == [[54, 85, 1], [16, 173, 2]]
    assert pair["long"]["grants"] == [[54, 85, 1], [16, 173, 1], [7, 199, 1]]
    for row in pair.values():
        assert C["entries"](chart, row["books"], 33)[:7] == [16, 54, -52, -16, 16, 52, -54]
        trained.append(row["books"])
    cal, unit = calibrate(chart, homes | {79}, pulses, trained)
    route = json.loads((S["PEER"].parent / "forecast.json").read_text())["source"]
    for i in (0, 1):
        for when in ("early", "late"):
            row = seven[f"{i}/{when}"]
            books = S["check_launch"](chart, row, when, when == "early", 23+3*i, route)
            assert C["entries"](chart, books, 16)[11:14] == [33, -7, 29]
            verify(cal, unit, books, i, 2)
    print("Twelve releases on disjoint panels: 6 or 7 U at 12 and 5, 6 or 7 U at 7 and 18.")


def check():
    chart, homes, pulses, data, previous = S["inputs"]()
    counterexample(chart, data, previous)
    controls = calibration_books(chart, pulses)
    area = homes | {94, 96, 98, 100}
    compare(chart, area, pulses, controls, data["change"]["cases"])
    whole_intervals(chart, area, pulses, controls, data["change"]["cases"])
    print("Both independent changes equal the measured return even with a separate first response.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions. No arguments needed.")
    check()
