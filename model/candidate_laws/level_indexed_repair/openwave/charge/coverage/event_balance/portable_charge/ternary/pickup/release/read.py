"""Audit funded contacts, the location of the surviving contrast and its order."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
T = R["T"]
P = run_path(str(HERE.parents[2] / "phase/read.py"))
load, unpack, join = (R[k] for k in ("load", "unpack", "read_books"))
SOURCES = {0, 8}
LOCAL = SOURCES | {3, 11, 5, 25, 7}

# Multipliers of the forty measured full turns and a separating reading.
# No matrix solver is needed for the certificate.
COEFF = (
    -17, 3, 7, -8, 2, -39, -4, 16, 37, -2,
    0, -4, -3, 2, -1, 1, -17, 5, 6, -4,
    4, -2, 0, -2, -4, 14, 7, -8, 6, -1,
    5, 17, -2, -2, -7, 0, -3, 2, -6, -18,
)  # fmt: skip
WEIGHTS = (
    0, 0, 11, 1, 109, 119, 0, 0, 0, 0,
    0, 0, 3, 33, 91, 41, 117, 87, 29, 79,
    109, 119, 117, 87, 11, 1, 3, 33, 0, 0,
    0, 0, 0, 0, 29, 79, 91, 41, 0, 0,
)  # fmt: skip


def certificate():
    contacts = P["working_contacts"]()
    assert {i: a for i, a in P["balance"](COEFF, contacts).items() if a} == {
        5: -120,
        8: 120,
        30: 18,
        31: 42,
        38: -18,
        39: -42,
    }
    assert all(v % 120 == 0 for v in P["balance"](WEIGHTS, contacts).values())
    assert all(WEIGHTS[u] == 0 for u in (30, 31, 32, 33, 38, 39))
    assert (WEIGHTS[8] - WEIGHTS[5]) % 120 == 1
    assert all(2 * x % 120 != 1 for x in range(120))
    assert len({n * (WEIGHTS[8] - WEIGHTS[5]) % 120 for n in range(120)}) == 120
    return contacts


def contrast(roster, base, now, unit, period, ignore=()):
    value = 0
    for u, (peers, _) in roster.items():
        if u in ignore:
            continue
        step = [unit[u] - (0 if v == 40 else unit[v]) for v in peers]
        assert sum(step) % period == 0
        value += sum(step[: now[u]]) - sum(step[: base[u]])
    return value % period


def catchers(prepared, roster, unit):
    # Withhold the two payers' entries. A single receipt identifies its sender.
    sides = {}
    for u in SOURCES:
        books = unpack(prepared[str(u)]["price"])
        ((v, word),) = [(v, w) for v, w in books.items() if v not in SOURCES]
        assert len(word) == 1 and word[0] % 8 == 3 + roster[v][1].index(u)
        sides[u] = roster[u][0].index(v)
        assert unit[v] == 2
    return (sides[8] - sides[0]) % 3


def audit():
    contacts = certificate()
    R["audit"]()
    survey = load(HERE.parents[2] / "receipts.json.gz")
    scans = load(HERE.parent / "receipts.json.gz")
    cuts = load(HERE / "receipts.json.gz")
    assert set(cuts) == {"19", "16", "15"}
    unit, _ = T["calibrations"]()
    assert {unit[u] for u in LOCAL - SOURCES} == {2}
    totals = Counter()
    report = {}
    for m, rows in cuts.items():
        roster = {int(k): v for k, v in survey[m]["roster"].items()}
        assert all(
            roster[u][0] == [40 if v // 2 == int(m) else v for v in contacts[u]]
            for u in roster
        )
        cold = unpack(survey[m]["cold"])
        initial, ones, _, _, _ = join(
            cold, roster, dict.fromkeys(roster, None), dict.fromkeys(roster, 4), {}
        )
        assert initial[0] == initial[8] == 0 and set(ones.values()) == {1}
        for key, row in scans[m].items():
            a, b, mode = key.split("/")
            for when in ("prepared", "readout"):
                got = catchers(row[when], roster, unit)
                assert got == (int(b) - int(a)) % 3
                totals[when] += 1
        assert set(rows) == {f"{a}/{b}" for a, b in product(range(4), repeat=2)}
        end = {
            key: T["reading_of_paid_probes"](row["prices"], roster)
            for key, row in rows.items()
        }
        start = {}
        history = {}
        for key, row in rows.items():
            a, b = map(int, key.split("/"))
            setup = scans[m][key + "/forward"]["setup"]
            hands, stock = initial, ones
            dates = {u: T["credits"](cold[u]) for u in roster}
            for funds, raw in setup:
                labels = unpack(raw)
                hands, stock, _, _, _ = join(
                    labels, roster, hands, stock, Counter(funds)
                )
                for u, words in labels.items():
                    dates[u] += T["credits"](words)
            start[key] = hands
            tapes = unpack(row["words"])
            after, amounts, exits, edges, n = join(tapes, roster, hands, stock, {})
            history[key] = (stock, exits, edges)
            assert after == end[key] and amounts == ones and sum(exits.values()) == 6
            assert all(
                row["prices"][str(u)][0] == dates[u] + T["credits"](tapes.get(u, b""))
                for u in roster
            )
            assert end[key] == end[f"{a % 3}/{b % 3}"]
            totals["payments"] += n
            d = (b - a) % 3
            for snap in (start, end):
                assert contrast(roster, snap["0/0"], snap[key], unit, 3) == d
            for title, ignore in [("outside", SOURCES), ("far", LOCAL)]:
                value = contrast(roster, end["0/0"], after, unit, 3, ignore)
                if d != 0:
                    totals[m, title] += int(value == d)
            if d != 0:
                totals[m, "both restored"] += int(
                    all(after[u] == end["0/0"][u] for u in SOURCES)
                )
        for a in (1, 2):
            x, y = f"{a}/0", f"{a}/1"

            def changes(h):
                return {u: (h[x][u], h[y][u]) for u in roster if h[x][u] != h[y][u]}

            assert changes(start) == {8: (0, 1)}
            expected = {8: (0, 1)} if m == "15" else {5: (0, 2)}
            assert changes(end) == expected
            assert history[x][:2] == history[y][:2]
            diff = {
                edge: history[y][2][edge] - count
                for edge, count in history[x][2].items()
                if history[y][2][edge] != count
            }
            assert [(history[k][2][8, 5], history[k][2][5, 8]) for k in (x, y)] == (
                [(3, 3), (3, 3)] if m == "15" else [(3, 4), (2, 3)]
            )
            assert diff == ({} if m == "15" else {(5, 8): -1, (8, 5): -1})
            for snap in (start, end):
                for meter, mod in ((unit, 3), (WEIGHTS, 120)):
                    assert contrast(roster, snap[x], snap[y], meter, mod) == 1
            report[m, a] = tuple(rows[k]["prices"]["5"][0] for k in (x, y))
    assert totals["payments"] == 9506 and totals["prepared"] == totals["readout"] == 108
    for m, near, far, credits in [
        ("19", 5, 6, (106, 106)),
        ("16", 5, 1, (100, 100)),
        ("15", 1, 2, (99, 100)),
    ]:
        assert (totals[m, "outside"], totals[m, "far"], totals[m, "both restored"]) == (
            near,
            far,
            0,
        )
        assert report[m, 1] == report[m, 2] == credits
    return totals, report


def replay_frame():
    counts, dates = audit()
    return {
        "label": "A conserved difference moves from worker 8 to worker 5",
        "evidence": "event_balance/portable_charge/ternary/pickup/release/README.md",
        "substrate": "Only 8’s first affordable door differs at release. Ordinary repair clears the same holdings without a pilot. Each worker then buys one task on a separate copy.",
        "observer": "On two placements only 5’s next payee differs. One fewer payment in each direction between 5 and 8 leaves the net transfer unchanged. On the third placement the difference stays at 8.",
        "clock": "5 tests both arms at the same local receipt count on each positive placement. Previous histories remain distinguishable.",
        "reading": "A calibrated modulo-120 reading changes by one at 8 before clearance and at 5 afterwards. Two equal readings cannot sum to one in this meter. Its electrical meaning is open.",
        "values": [
            {
                "label": "5’s credit on placements 19 and 16",
                "value": f"{dates['19', 1][0]} and {dates['16', 1][0]}",
            },
            {"label": "First payee at 5, paired preparations", "value": "0 or 8"},
            {
                "label": "Free payments checked across 48 cuts",
                "value": f"{counts['payments']:,}",
            },
        ],
    }


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(audit())
