"""Reconstruct both full source frames, received pages and remote phase reports."""

from collections import Counter, defaultdict
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
P, J, R, X, L, U, Z, V = (
    32676871,
    32670725,
    32676866,
    32676889,
    32676876,
    32670739,
    32670748,
    32670751,
)
PAIR = (3, 5, 9, 17, 6, 10, 18, 12, 20, 24)


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def inspect(panel, key, row, original):
    a, b, gate, replace, marked = key.split("/")
    a, b, live = int(a), int(b), bool(int(marked))
    chart = panel["chart"]
    pages = defaultdict(lambda: [None] * 10)
    mask = defaultdict(int, {R: 1, P: 2 * int(live), L: 4})
    tally = defaultdict(lambda: [0, 0])
    books = defaultdict(bytearray)
    for u, raw in panel["past"].items():
        u = int(u)
        books[u] = bytearray.fromhex(raw)
        tally[u] = [sum(w % 8 >= 3 for w in books[u]), sum(w % 8 < 3 for w in books[u])]
    assert not any(books[u] for u in (R, P, J, L))
    assert panel["past"][str(X)] == original["start"][str(X)]
    readers = panel["readers"]
    assert readers == [P, J, R, X, L, U, Z]
    i0, i1, i2, i3, i4, i5, i6 = row["science"]
    cuts = {}
    for name, k in (
        ("source", row["setup"]),
        ("first", i0 + 1),
        ("inputs", i3 + 1),
        ("return", i4 + 1),
        ("side", i5 + 1),
        ("witness", i6 + 1),
        ("report", len(row["events"])),
    ):
        cuts.setdefault(k, []).append(name)
    return_book = None
    side_readings = None
    assert row["setup"] == 20
    at_r = 0
    for n, (u, v, s, r, c_out, c_in) in enumerate(row["events"], 1):
        m, door = divmod(s, 8)
        tag, op = divmod(r, 8)
        assert tag == m == mask[u] and 0 <= door < 3 <= op < 6
        assert chart[str(u)][0][door] == v and chart[str(v)][1][op - 3] == u
        books[u].append(s)
        books[v].append(r)
        tally[u][1] += 1
        tally[v][0] += 1
        assert (tally[u][1], tally[v][0]) == (c_out, c_in)
        new = mask[v] | m
        if new != mask[v] and new in PAIR:
            idx = PAIR.index(new)
            assert pages[v][idx] is None
            pages[v][idx] = [v, c_in]
        mask[v] = new
        pages[v] = [
            own or received for own, received in zip(pages[v], pages[u], strict=True)
        ]
        for label in cuts.get(n, []):
            assert row["pages"][label] == [pages[t][0] for t in readers]
            if label == "return":
                return_book = (books[R].hex(), pages[R].copy(), mask[R])
            if label == "witness":
                side_readings = (books[U].hex(), pages[U].copy(), mask[U])
        if n <= row["setup"] and v == R:
            at_r += 1
            frame, slot = divmod(at_r - 1, 4)
            assert u == (P if (a, b)[frame] == slot + 1 else J)
    assert at_r == 8 and row["local_report"] == [books[Z].hex(), pages[Z][0]]
    expected = [R, a or (4 + b)] if live else None
    target = expected if gate == "early" else [X, 2] if live else None
    assert row["pages"]["source"][2] == expected
    assert row["pages"]["return"][2:4] == [expected, target]
    assert row["pages"]["witness"][4:6] == [target, target]
    science = [row["events"][i] for i in row["science"]]
    pairs = [tuple(e[:2]) for e in science]
    assert pairs == [(R, X), (R, P), (R, J), (R, X), (X, R), (X, L), (L, U)]
    assert [e[2] % 8 for e in science[:6]] == [e[2] for e in original["steps"][:6]]
    if live:
        assert [e[2] // 8 for e in science] == [3, 3, 3, 3, 7, 7, 7]
    else:
        assert [e[2] // 8 for e in science] == [1, 1, 1, 1, 5, 5, 5]
    withdrawn = row["custody"]
    assert all(
        v == 0 + j and stock >= 2 for j, (_, _, stock, v) in enumerate(withdrawn)
    )
    assert [u for i, u, stock, j in withdrawn].count(R) == 8
    assert [u for i, u, stock, j in withdrawn].count(X) == 1 + 2 * int(replace)
    if int(replace):
        assert {i0 + 1, i3 + 1} <= {i for i, _, _, _ in withdrawn}
    gate_index = next(j for j, e in enumerate(row["events"]) if e[:2] == [L, X])
    assert (gate_index < i0) if gate == "early" else (i0 < gate_index < i3)
    ans = []
    report = row["events"][row["report_start"] :]
    assert len(report) == 18 and row["report_start"] == i6 + 1
    for offset in (0, 6, 12):
        block = report[offset : offset + 6]
        assert Counter(e[0] for e in block) == {U: 3, V: 3}
        arrivals = [e for e in block if e[1] == Z]
        assert [e[0] for e in arrivals] in ([U, V], [V, U])
        assert arrivals[1][-1] == arrivals[0][-1] + 1
        ans.append(arrivals[0][0] == U)
    if target and target[0] == R:
        local = (target[1] - 1) % 4
        assert ans == [True, local in (0, 1), local in (0, 3)]
    else:
        assert ans == [False, False, False]
    return return_book, side_readings, ans, science


def main():
    trials = load(HERE / "books.json.gz")
    burst = load(HERE.parent / "books.json.gz")["rows"]
    assert set(trials) == {"3", "4"}
    differing = set()
    for sense, small in trials["3"].items():
        wide = trials["4"][sense]
        assert small["past"] == wide["past"]
        for key, row in small["rows"].items():
            other = wide["rows"][key]
            assert all(
                value == other[field]
                for field, value in row.items()
                if field != "events"
            )
            for a, b in zip(row["events"], other["events"], strict=True):
                if a != b:
                    assert a[:3] == b[:3] and a[4:] == b[4:]
                    differing.add((a[0], a[1], a[3], b[3]))
    assert differing == {(V, 32670746, 3, 5)}

    # Moving the antipode within one gap between quarter-phase samples
    # minimizes its greatest angular error at the midpoint of that gap.
    def error(j, slot):
        delta = (Fraction(j, 8) - Fraction(slot, 4)) % 1
        return min(delta, 1 - delta)

    assert min(max(error(j, k) for k in range(4)) for j in range(8)) == Fraction(3, 8)
    for width, pair in trials.items():
        for sense, panel in pair.items():
            old = burst[f"{sense}/optical/two"]
            rows = panel["rows"]
            assert len(rows) == 45
            observations = {k: inspect(panel, k, v, old) for k, v in rows.items()}
            for f in range(5):
                for s in range(1, 5):
                    early, late = [
                        observations[f"{f}/{s}/{g}/0/1"] for g in ("early", "late")
                    ]
                    assert early[0] == late[0]
                    assert early[1] != late[1]
                    # Identical physical science words, tags and amounts; the extra
                    # paid intake at X precedes or follows the first incidence.
                    assert [v[:4] for v in early[3]] == [v[:4] for v in late[3]]
            for f in range(1, 5):
                shots = [f"{f}/{s}/early/0/1" for s in range(1, 5)]
                assert all(
                    observations[k][1] == observations[shots[0]][1] for k in shots
                )
                assert all(
                    rows[k]["local_report"] == rows[shots[0]]["local_report"]
                    for k in shots
                )
            assert (
                len({tuple(observations[f"0/{s}/early/0/1"][2]) for s in range(1, 5)})
                == 4
            )
            for f in (0, 1, 4):
                k = f"{f}/4/early"
                normal, local = rows[k + "/0/1"], rows[k + "/1/1"]
                for field in (
                    "events",
                    "pages",
                    "local_report",
                    "report_start",
                    "science",
                ):
                    assert normal[field] == local[field]
            print(
                sense,
                "all four fresh source phases read at the remote observer; the second frame is invisible once an original exists.",
            )
    for pair in trials.values():
        assert set(pair) == {"1", "-1"}


if __name__ == "__main__":
    assert __debug__
    main()
