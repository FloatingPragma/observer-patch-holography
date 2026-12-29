"""Reconstruct the signed response using only the prices and the six outlets, then audit all tickets."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
from runpy import run_path
import re

HERE = Path(__file__).resolve().parent
PRIOR = HERE.parent / "event_balance/portable_charge"
R = run_path(str(PRIOR / "ternary/read.py"))
load, unpack, join, credits = (
    R[k] for k in ("load_books", "unpack", "read_books", "credits")
)
inverse = run_path(str(PRIOR / "ternary/pickup/release/periods.py"))["inverse"]
WORK = set(range(38))
HOLDOUT = [
    [0, 1],
    [0, 0],
    [1, 1],
    [12, 15],
    [20, 0],
    [0, 3, 8, 17, 28],
    [32, 35, 37],
    [7] * 7,
]


def sign(u):
    return 1 if u % 2 == 0 else -1


def signed(counts):
    return sum(sign(u) * n for u, n in counts.items())


def calibrate():
    old = load(HERE.parent / "books.json.gz")
    result = []
    for hub in (0, 1):
        prepared = old[f"cycle{hub}/0"]["prepTickets"]
        x = [sum(w % 8 == 1 for w in bytes.fromhex(t)) for t in prepared[32:38]]
        result.append(x)
    assert result == [[28, 26] * 3, [26, 28] * 3]
    gain = F(162, sum(result[0][::2]) - sum(result[0][1::2]))
    assert gain == 27
    return int(gain)


def measured_chart(study):
    roster = {int(k): v for k, v in study["roster"].items()}
    raw = unpack(study["cold"])
    assert set(roster) == set(raw)
    before, holds, *_ = join(
        raw, roster, dict.fromkeys(roster, None), dict.fromkeys(roster, 4), {}
    )
    assert set(holds.values()) == {1}
    for u, (doors, _) in roster.items():
        assert doors.count(40) <= 1
        for k, v in enumerate(doors):
            assert any(x % 8 == k for x in raw[u])
            assert (40 if v == 40 else v ^ 1) == roster[u ^ 1][0][k]
    return roster, before, {u: credits(t) for u, t in raw.items()}


def prediction(roster, gain):
    # The earlier roster fixes the response before using the new cycles.
    near = {u: r[0] for u, r in roster.items()}
    exits = {u: gain * sign(u) for u, v in near.items() if 40 in v}
    assert len(exits) == 6
    inv = inverse(near, sorted(near))
    h = {u: sum(row[i] * x for i, x in exits.items()) for u, row in inv.items()}
    assert all(q.denominator == 1 for q in h.values())
    h = {k: int(v) for k, v in h.items()}
    offsets = {}
    for u, peers in near.items():
        steps = [h[u] - (exits[u] if v == 40 else h[v]) for v in peers]
        assert sum(steps) == 0 and all(x % 2 == 0 for x in steps)
        offsets[u] = (0, steps[0], -steps[2])
        assert h[u] == -h[u ^ 1]
    return h, offsets


def price(panel, roster):
    # On each separate copy one grant follows the first refusal.
    # Before that grant a second unaided task is never affordable.
    assert len(panel) == len(roster) == 38
    door, stock, ticks = {}, {}, {}
    for u, (t, raw) in enumerate(panel):
        book = unpack(raw)
        words = book[u]
        assert len(words) in (1, 2)
        door[u] = words[0] % 8
        stock[u] = len(words)
        ticks[u] = t
        peers = roster[u][0]
        for i, word in enumerate(words):
            assert word % 8 == (door[u] + i) % 3
            v = peers[word % 8]
            if v != 40:
                assert book[v] == bytes([word - word % 8 + 3 + roster[v][1].index(u)])
        assert set(book) == {u} | {peers[x % 8] for x in words} - {40}
    return door, stock, ticks


def inventory(start, now, stock, h, offset):
    return {
        u: (stock[u] - 1) * h[u] + offset[u][now[u]] - offset[u][start[u]] for u in now
    }


def audit_flight(row, hub, chart, h, offset, gain):
    roster, start, ticks = chart
    tapes = unpack(row["words"])
    end, ones, exits, _, n = join(
        tapes, roster, start, dict.fromkeys(WORK, 1), {hub: 1}
    )
    assert sum(exits.values()) == 1 and set(ones.values()) == {1}
    cursor = dict.fromkeys(WORK, 0)
    hands = start.copy()
    clock = ticks.copy()
    carrier = hub
    paid = 0
    path = []
    assert len(row["cuts"]) == n + 1
    for j, cut in enumerate(row["cuts"]):
        measured, stock, local = price(cut, roster)
        body = [u for u in WORK if stock[u] == 2]
        assert local == clock and measured == hands
        assert body == ([carrier] if j < n else [])
        charge = inventory(start, measured, stock, h, offset)
        assert sum(charge.values()) + paid == h[hub]
        if j == n:
            assert carrier == 40 and hands == end and paid == gain * signed(exits)
            continue
        u = carrier
        path.append((u, h[u], clock[u], {i: v for i, v in charge.items() if v}))
        word = tapes[u][cursor[u]]
        cursor[u] += 1
        side = word % 8
        assert side == hands[u]
        hands[u] = (side + 1) % 3
        v = roster[u][0][side]
        if v == 40:
            paid += gain * sign(u)
        else:
            assert tapes[v][cursor[v]] == word - side + 3 + roster[v][1].index(u)
            cursor[v] += 1
            clock[v] += 1
        carrier = v
    assert all(v == len(tapes[u]) for u, v in cursor.items())
    stop = next(j for j, x in enumerate(path) if x[1] != h[hub])
    assert all(x[3] == {x[0]: h[hub]} for x in path[:stop])
    return path[: stop + 1], paid


def lean_check(roster, h, gain):
    text = (HERE / "SignedExits.lean").read_text()

    def numbers(a, b):
        return list(
            map(
                int,
                re.findall(r"-?\d+", text.split(a)[1].split(":=", 1)[1].split(b)[0]),
            )
        )

    assert numbers("def weight :", "/--") == [h[i] for i in range(38)] + [gain, -gain]
    assert numbers("def payee :", "def home") == [
        v if v != 40 else 38 + u % 2 for u in range(38) for v in roster[u][0]
    ]


def audit():
    survey = load(PRIOR / "receipts.json.gz")
    chart = measured_chart(survey["19"])
    roster, start, clock = chart
    assert set(roster) == WORK and all(roster[u][0][1] == 40 for u in range(32, 38))
    gain = calibrate()
    h, offset = prediction(roster, gain)
    assert Counter(map(abs, h.values())) == {1: 20, 3: 12, 11: 6}
    lean_check(roster, h, gain)
    records = load(HERE / "receipts.json.gz")
    total = 0
    counts = []
    assert len(records["cycles"]) == 38
    for u, tapes in enumerate(records["cycles"]):
        after, amounts, exits, _, n = join(
            unpack(tapes), roster, start, dict.fromkeys(WORK, 1), {u: 6480}
        )
        assert (
            after == start
            and set(amounts.values()) == {1}
            and sum(exits.values()) == 6480
        )
        assert gain * signed(exits) == 6480 * h[u]
        total += n
        counts.append(exits)
    assert total == 7102080
    transport = run_path(str(HERE / "transport.py"))
    transport["chart_check"](chart, counts, h, inverse)
    work = run_path(str(HERE / "work.py"))
    probe = work["check"](load(HERE / "work.json.gz"), chart, unpack, join, h)
    completion = run_path(str(HERE / "completion.py"))["check"](
        globals(), chart, records, load(HERE / "work.json.gz"), h, offset, gain
    )
    assert completion == (115, 11, 43026)
    assert [row[0] for row in records["mixtures"]] == HOLDOUT
    combinations = []
    for seq, raw, panel in records["mixtures"]:
        door, stock, dates = price(panel, roster)
        words = unpack(raw)
        exits = {u: sum(x % 8 == 1 for x in words[u]) for u in range(32, 38)}
        outer = gain * signed(exits)
        remainder = sum(inventory(start, door, stock, h, offset).values())
        predicted = sum(h[u] for u in seq)
        assert outer + remainder == predicted
        after, ones, expected, _, _ = join(
            words, roster, start, dict.fromkeys(WORK, 1), Counter(seq)
        )
        assert (
            ones == stock
            and door == after
            and exits == expected
            and set(ones.values()) == {1}
        )
        assert all(dates[u] == clock[u] + credits(words[u]) for u in WORK)
        combinations.append((predicted, outer, remainder))
    flights = [
        audit_flight(row, u, chart, h, offset, gain)
        for u, row in enumerate(records["flights"])
    ]
    assert len(flights) == 2 and [len(row["cuts"]) for row in records["flights"]] == [
        42,
        61,
    ]
    assert [len(path) - 2 for path, _ in flights] == [2, 10]
    assert all(paid == 27 for _, paid in flights)
    assert [path[-1] for path, _ in flights] == [
        (15, -1, 91, {12: 2, 15: -1}),
        (26, -3, 76, {17: 2, 26: -3}),
    ]
    links = [(x[0], y[0]) for path, _ in flights for x, y in zip(path, path[1:])]
    assert all(pair in links for pair in transport["ZERO"] + transport["HELD"])
    assert all(outer != predicted for predicted, outer, _ in combinations)
    portable = {}
    for m in ("19", "16", "15"):
        peers, doors, _ = measured_chart(survey[m])
        field, _ = prediction(peers, gain)
        assert {"12", "14"} <= survey[m]["sources"].keys()
        for src, row in survey[m]["sources"].items():
            u = int(src)
            after, ones, xs, _, _ = join(
                unpack(row["words"]),
                peers,
                doors,
                dict.fromkeys(peers, 1),
                {u: row["dose"]},
            )
            assert after == doors and set(ones.values()) == {1}
            assert signed(xs) * gain == field[u] * row["dose"]
        portable[m] = [field[u] for u in (0, 6, 8, 12, 14)]
    assert [p[3:] for p in portable.values()] == [[1, 1], [1, -1], [1, -3]]
    return total, combinations, flights, portable, probe, completion


def replay_frames():
    total, _, flights, _, probe, completion = audit()
    field, _, whole, results = run_path(str(HERE / "refinement/read.py"))["audit"]()
    _, q, p, _ = run_path(str(HERE / "refinement/level3_read.py"))["audit"]()
    assert len(str(q // 2)) == len(str((p - 1) // 2)) == 348

    def values(items):
        return [{"label": k, "value": str(v)} for k, v in items]

    first, second = (path for path, _ in flights)
    return [
        {
            "label": "Which part of a signed reading travels?",
            "evidence": "signed_exits/README.md",
            "substrate": "On Level 0, admit one grant at 0 or 1. After each free transfer, test each worker’s next affordable task on a separate copy.",
            "observer": "Workers 32 to 37 count the two lanes separately. Workers 12 and 17 each retain +2 on this calibrated meter when the excess moves on.",
            "clock": f"15 receives at credit {first[-1][2]}. In the other flight 26 receives at credit {second[-1][2]}. Each counts its own receipts.",
            "reading": "A fresh work probe also responds when the meter says zero stayed behind. Its sensitivity to other changes prevents electrical identification.",
            "values": values(
                [
                    ("Payments in 38 restored cycles", f"{total:,}"),
                    (
                        "Transfers carrying +1 / −1 unchanged",
                        f"{len(first) - 2} / {len(second) - 2}",
                    ),
                    ("Next readings at 15 / 26", f"{first[-1][1]} / {second[-1][1]}"),
                    ("Restored cuts including controls", completion[0]),
                    ("Work changes for the zero at 3→12", f"{probe[1][1]} of 38"),
                ]
            ),
        },
        {
            "label": "Does the unit survive a larger sphere?",
            "evidence": "signed_exits/refinement/README.md",
            "substrate": "Repeat the signed outlet test on a complete Level 1 sphere. Admit 25,703 grants at 0 or 11 on matched copies.",
            "observer": "The six payers count their own issues to the collector. Changed door contributions sum to zero on both trials.",
            "clock": "Each payer counts between admission and clearance in its own book. Each source marks its local credit at both cuts.",
            "reading": "The ratio is fractional. Exact halves remain excluded on this opening. A Level 3 control admits a formal half with enormous multiplicities. Neither test establishes a physical charge split.",
            "values": values(
                [
                    (
                        "Even less odd at 0 / 11",
                        f"{results['source0'][1]} / {results['source11'][1]}",
                    ),
                    ("Source 11 in source-0 units", field[11] / field[0]),
                    ("Whole point responses", f"{whole} of {len(field)}"),
                    ("Digits per Level 3 multiplicity", len(str(q // 2))),
                ]
            ),
        },
    ]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(audit())
