"""Cold replay, independent price scans and withheld readings on the pair meter."""

from collections import Counter
from hashlib import sha256
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
METER = run_path(str(HERE / "meter.py"))
M, W, K, RIGHT, contacts = (METER[k] for k in ("M", "W", "K", "RIGHT", "contacts"))
read, load = BASE["read"], BASE["load"]
SIDE = 32674332
ORDINARY = {k: BASE["INPUT"][k] for k in ("", "A", "B", "AB", "substitute")}
FRESH = {a+b: [v for v in (x, y) if v is not None]
         for a, x in zip("-df", (None, BASE["A"], BASE["DONORS"]["A"]))
         for b, y in zip("-df", (None, BASE["B"], BASE["DONORS"]["B"]))}


def check_brackets(chart, rest, probes, rows):
    assert set(rows) == {str(M), "32676884"}
    answers = {}
    for site, copies in rows.items():
        hits = []
        for order, stages in zip((probes, probes[::-1]), copies, strict=True):
            state = rest
            purchases = ([order[0]], [K], [int(site)], [K]*3, [order[1]])
            for funds, record in zip(purchases, stages, strict=True):
                state = read(chart, state, funds, record)
            hits.append(METER["bracket"](contacts(chart, W, *stages)))
        answers[int(site)] = tuple(hits)
    assert answers[32676884] == (0, 0)
    return answers[M]


def price(chart, rest, probes, row):
    state = read(chart, rest, probes, row["probe"])
    for n, (bid, close) in zip(range(3), row["tests"], strict=True):
        paid = read(chart, state, [M]*n, bid)
        read(chart, paid, [K], close)
    return state, BASE["payment"](chart, row)


def check_sweep(chart, rest, probes, sweep):
    assert set(sweep) == set(map(str, range(11)))
    results = []
    for n in range(11):
        shot = sweep[str(n)]
        read(chart, rest, probes + [K]*n, shot)
        results.append(METER["stop"](contacts(chart, W, shot)))
    assert results == [None]*7 + [1, 1, 2, 2]
    assert list(contacts(chart, K, sweep["9"]))[:11] == (
        [("out", W), ("out", SIDE), ("out", 33360898)] * 2
        + [("in", SIDE)]
        + [("out", W), ("out", SIDE), ("out", 33360898), ("out", W)])


def check_exposure(chart, stages, family, side, resident, cost, stats):
    buyer = list(contacts(chart, M, *stages))
    guide = list(contacts(chart, RIGHT, *stages))
    witness = list(contacts(chart, W, *stages))
    if family == "books":
        tick, issues = METER["dated"](chart, witness)
        assert tick == cost+3+(side == 2) and issues == tick-2
        if tick == 5:
            assert list(contacts(chart, SIDE, *stages))[:5] == [
                ("in", K), ("in", K), ("out", K), ("in", K), ("out", RIGHT)]
            assert guide[:2] == [("in", SIDE), ("out", 32674328)]
            assert list(contacts(chart, 32674328, *stages))[:2] == [
                ("in", RIGHT), ("out", M)]
            assert buyer[:3] == [("in", W), ("in", 32674328), ("out", W)]
        stats[f"mark {tick}"] += 1
    elif family == "cuts":
        cut = METER["stop"](witness)
        if cut == 1 and not resident:
            left, right = METER["reports"](buyer, guide)
            assert METER["corrected"](cut, resident, left, right) == cost
            stats[f"single {left}{right}"] += 1
        else:
            assert cut == cost
        assert (cut != cost) == (side == 1 and cost == 2)
        stats["raw miss"] += cut != cost
    else:
        return METER["predict"](buyer, guide)


def check_row(chart, family, rest, probes, row, side, resident, stats):
    loaded, cost = price(chart, rest, probes, row)
    modes = ["clocks"] if family == "books" else ["clocks", "later"]
    doses = (14, 17) if family == "transfer" else (13, 16, 19)
    predictions = []
    for mode in modes:
        assert set(row[mode]) == set(map(str, doses))
        for dose in doses:
            clock = row[mode][str(dose)]
            if mode == "later":
                read(chart, loaded, [K]*dose, clock)
                stages = [row["probe"], clock]
            else:
                read(chart, rest, probes + [K]*dose, clock)
                stages = [clock]
            predictions.append(check_exposure(chart, stages, family, side, resident, cost, stats))
            stats[family] += 1
    if family == "transfer":
        answers = check_brackets(chart, rest, probes, row["brackets"])
        assert all(t == (resident, cost, answers) for t in predictions)
        stats["pairs"] += 1


def check_panel(panel, family, reference, stats):
    chart = {int(h): row for h, row in panel["roster"].items()}
    for h, (doors, payers) in chart.items():
        assert len(set(doors)) == len(doors) == 3
        assert all((h-v) % 2 and (v not in chart or h in chart[v][0]) for v in doors)
        if str(h) in reference["roster"]:
            assert chart[h] == reference["roster"][str(h)]
    settings = {"normal", "resident", "side"} if family == "books" else {
        f"{mode}/{side}" for mode in ("normal", "resident") for side in range(3)}
    assert set(panel["panels"]) == settings
    for name, group in panel["panels"].items():
        mode = "resident" if name.startswith("resident") else "normal"
        side = int(name[-1]) if "/" in name else (2 if name == "side" else 0)
        original = reference["tests"][mode]
        initial = {int(h): tuple(pair) for h, pair in original["first"].items()}
        initial[SIDE] = (0, side)
        menu = FRESH if family == "transfer" else {"": []} if name == "side" else ORDINARY
        assert group.keys() == menu.keys()
        for key, funds in menu.items():
            trial = group[key]
            rest = read(chart, initial, funds, trial["capture"])
            if family != "transfer":
                assert trial["capture"] == original["rows"][key]["capture"]
            arms = {"AB"} if family == "transfer" else {"", "A", "B", "AB"}
            assert set(trial) == arms | {"capture"}
            for arm in arms:
                probes = [u for k, u in zip("AB", BASE["PROBES"]) if k in arm]
                row = trial[arm]
                if arm == "AB" and family != "transfer":
                    for field in ("probe", "tests"):
                        assert row[field] == original["rows"][key][field]
                if family == "cuts" and name == "normal/0" and not key and arm == "AB":
                    check_sweep(chart, rest, probes, row["sweep"])
                check_row(chart, family, rest, probes, row, side, int(mode == "resident"), stats)


def compare_widths(narrow, wide, reverse):
    # At width three one unused priority slot is absent at the outer edge.
    # Check every word as a contact sequence, including those at the edge.
    tables = []
    for panel in (narrow, wide):
        chart = {int(h): row for h, row in panel["roster"].items()}
        tables.append(chart)
        for h, (doors, priority) in chart.items():
            omitted = {33360906} if panel is narrow and h == 33360911 else set()
            assert sorted(set(doors) - omitted, reverse=not reverse) == priority
    assert tables[0].keys() == tables[1].keys()
    assert all(row[0] == tables[1][h][0] for h, row in tables[0].items())

    def same(a, b):
        if isinstance(a, list):
            for x, y in zip(a, b, strict=True):
                same(x, y)
        else:
            assert a.keys() == b.keys()
            for h in a:
                if isinstance(a[h], str):
                    assert list(contacts(tables[0], int(h), a)) == list(contacts(tables[1], int(h), b))
                else:
                    same(a[h], b[h])

    same(narrow["panels"], wide["panels"])


def check():
    stats = Counter()
    reference = load(HERE.parent / "paid.json.gz")
    for family in ("books", "cuts", "transfer"):
        archive = HERE / f"{family}.json.gz"
        print(archive.name, sha256(archive.read_bytes()).hexdigest())
        data = load(archive)
        assert set(data) == {"3", "5"}
        for rev, old in enumerate(reference):
            both = []
            for width in ("3", "5"):
                assert len(data[width]) == 2
                panel = data[width][rev]
                local = Counter()
                check_panel(panel, family, old, local)
                both.append(local)
                stats.update(local)
            assert both[0] == both[1]
            compare_widths(data["3"][rev], data["5"][rev], rev)
    assert (stats["books"], stats["cuts"], stats["transfer"]) == (528, 2880, 864)
    assert stats["raw miss"] == stats["single 00"] == 240
    assert stats["single 10"] == stats["single 01"] == 288
    assert stats["pairs"] == 216
    assert [stats[f"mark {n}"] for n in range(3, 7)] == [144, 216, 120, 48]
    print(dict(stats))
    return stats


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Enable assertions and run without arguments.")
    check()
