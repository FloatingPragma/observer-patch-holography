"""What the reports at 8 and C identify, with a second purchase on the same copy."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations, combinations_with_replacement
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
AUDIT = run_path(str(HERE / "verify.py"))
CLOCK = run_path(str(HERE / "clocks.py"))
LAB, PRED = AUDIT["LAB"], AUDIT["PRED"]
C, W = LAB["C"], LAB["W"]


def reading(n, reports):
    """C's receipt count and differences at 8, including the conditional bit."""
    if len(reports) != 16:
        raise ValueError("Expected 16 reports at 8.")
    span = reports[15] - reports[8]
    extra = None
    if (n, span) in ((9, 4), (10, 3)):
        extra = reports[15] - reports[12] == 3
    return n, span, extra


def prediction_table():
    # Keep one copy of the numerical forecast. Blanks need no third sample.
    rows = {}
    for line in (HERE / "SPAN.md").read_text(encoding="utf-8").splitlines():
        if not line.startswith("| ") or not line[2].isdigit():
            continue
        n, s, bit, bill, bound, trio, first, later = (
            cell.strip() for cell in line.strip("|").split("|"))
        key = int(n), int(s), {"": None, "Yes": True, "No": False}[bit]
        assert key not in rows
        rows[key] = (int(bill), None if bound == "—" else int(bound),
                     tuple(map(int, trio.split(","))), int(first), int(later))
    assert len(rows) == 15
    return rows


def opening(chart, row):
    filled = {u for u, bid in row["source"] if len(bid) == 1}
    advance = len(bytes.fromhex(row["formation"].get("2", "")))
    held, cursor, _, _ = PRED["READ"]["pulse"](chart, filled, advance)
    for _ in range(27):
        PRED["READ"]["admission"](chart, held, cursor, W)
    return held, cursor


def works_on(rows, columns):
    """All fixed report differences that separate the requested outcomes."""
    valid = []
    for i, j in combinations(range(16), 2):
        groups = {}
        for n, reports, result in rows:
            outcome = tuple(result[col] for col in columns)
            if groups.setdefault((n, reports[j]-reports[i]), outcome) != outcome:
                break
        else:
            valid.append((i+1, j+1))
    return valid


def compare(rows):
    assert len(works_on(rows, (0,))) == 22
    assert works_on(rows, (1,)) == [(9, 16), (10, 16), (11, 16)]
    assert works_on(rows, (0, 1)) == [(9, 16)]
    assert not works_on(rows, (2,))


def classes(chart, copies):
    # For single grants the path is fixed. For pairs compare directed counts
    # only, represented here as sorted lists with repetitions.
    paths = {u: [tuple(PRED["route"](chart, o, u)) for o in copies] for u in chart}
    assert max(len(set(v)) for v in paths.values()) == 12
    active = sorted(u for u, p in paths.items() if any(p))
    assert len(active) == 82
    distinct = []
    for i, j in combinations_with_replacement(active, 2):
        seen = set()
        for o in copies:
            flow = tuple(sorted(PRED["route"](chart, o, i, j)))
            if flow in seen:
                break
            seen.add(flow)
        else:
            distinct.append((i, j))
    assert distinct == [(2, C)]


def check():
    path = HERE / "span.json.gz"
    assert sha256(decompress(path.read_bytes())).hexdigest() == (
        "d6f72a8371713f14889d0529a51929683d2f2ee4ca7ea36111c8e1b0c1fb4432")
    data = LAB["load"](path)
    assert CLOCK["check"]() == 8
    panel = LAB["Panel"]()
    table = prediction_table()
    chart = PRED["READ"]["calibration"]()
    issues = AUDIT["reader"](data, panel)
    assert data["cases"].keys() == panel.runs.keys()
    cases, jobs = {}, {}
    readings = []
    for key, case in data["cases"].items():
        AUDIT["check_history"](panel, case, key)
        x, y = case["after"]
        report = reading(len(y), x)
        assert reading(len(y), [c+37 for c in x]) == report
        expected = table.pop(report)

        first, later = (Counter(issues(case[s])) for s in ("joint", "later"))
        counts = Counter()
        for (u, _), v in first.items():
            counts[u] += v
        bound = CLOCK["CASES"][key]
        measured = (panel.bills[key], bound[-1] if len(bound) == 3 else None,
                    (counts[2], counts[4], counts[C]), first.total(), later.total())
        assert measured == expected
        readings.append((len(y), x, measured))
        jobs[key] = counts

        origin = opening(chart, panel.source["cases"][key])
        assert first == Counter(PRED["route"](chart, origin, 2, C))
        assert first + later == Counter(PRED["route"](chart, origin, C, 2, *([25]*5)))
        held, cursor = origin
        signature = tuple((held[u], cursor[u] % 3) for u in sorted(chart))
        if signature in cases:
            assert {key, cases[signature][0]} == {"012", "paid"}
        cases[signature] = key, origin

    assert not table and len(cases) == 14
    compare(readings)
    a, b = "1", "donor 2 plus "
    assert CLOCK["histories"](panel, a, (8,)) == CLOCK["histories"](panel, b, (8,))
    assert data["cases"][a]["after"][0] == data["cases"][b]["after"][0]
    assert jobs[a] != jobs[b]
    assert jobs["012"] == jobs["paid"]
    assert len({(t[2], t[4], t[C]) for t in jobs.values()}) == 14
    meters = {u for counts in jobs.values() for u in counts}
    assert all(len({(t[i], t[j]) for t in jobs.values()}) < 14
               for i, j in combinations(meters, 2))
    classes(chart, [origin for _, origin in cases.values()])
    return len(readings), len(cases)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
