"""An ordinal prediction for a new receipt at 81."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "meeting.py"))
ANS = LAB["ANS"]

CHAIN = run_path(str(HERE.parents[4] / "openRSI/switch/transit/intake/dial/returns/chain/check.py"))
ROUTE = ((1, 186, 233, 145), (1, 280, 233, 337), (2, 145, 186, 186),
         (2, 337, 280, None), (3, 186, 145, 149), (4, 149, 186, 112), (5, 112, 149, 81))


def insert(data, length=6):
    w, _, rc, _ = data
    back = LAB["lookup"](data)
    source = back(233, 5, 81)
    marks = [back(81, j, 81+length) for j in (49, 50, 51)]
    if None in marks or source is None or not marks[0] < marks[1] < marks[2]:
        return None
    if marks[0] >= source:
        return None
    prior = 48 + sum(mark <= source for mark in marks)
    peers = ()
    if source in marks:
        x = rc[81, prior]
        peers = tuple(t for _, t in w[81][x[1]-LAB["WIDTH"](w, x)+1:x[1]+1])
    return prior+1, peers+(112,)


def labels(data, sink):
    w, _, rc, _ = data
    assert {u for u in w if not w[u][0][0]} == CHAIN["LEAD"]
    tape = CHAIN["count"](w, sink)[0]
    launch = tape[233][rc[233, 5][1]][0]
    return {u: [n-launch for n, _, _ in entries] for u, entries in tape.items()}


def control_proof(data, source, original):
    """Check the local conditions in the ordinary comparison alone."""
    w, _, rc, _ = data
    _, start, roster = ANS["FORK"]["decode"](source, original, 0)
    d = labels(data, source["sink"])
    assert [z for z, k in zip(w[233], d[233], strict=True) if k == 0] == [(1, 186), (0, 284)]
    assert roster[233][0] == [284, 280, 186]
    assert roster[81][1] == [54, 108, 112]
    assert start[337][0] == start[337][2] == 0
    assert "337" not in source["collar"]["grants"] and 337 not in ANS["LAB"]["TEST"]["BUYERS"]
    assert not any(k <= 5 for k in d[337])
    for step, u, _, dest in ROUTE:
        assert not any(0 <= k <= 5 for k in d[u])
        if dest is not None:
            paid = [v for (inc, v), k in zip(w[u], d[u], strict=True) if not inc and k < 0]
            doors = roster[u][0]
            turn = 2 if step == 3 else 1  # 186 answers twice
            assert doors[(doors.index(paid[-1])+turn) % 3] == dest
    # Locate the insertion independently of the three source reports.
    a, b, c = [d[81][rc[81, j][1]] for j in (49, 50, 51)]
    assert a < b < c and a < 6
    receipts = [(k, v) for (inc, v), k in zip(w[81], d[81], strict=True) if inc]
    peers = tuple(v for k, v in receipts if k == 6)
    assert 112 not in peers
    last = start[81][0] + sum(k <= 6 for k, v in receipts)
    assert 49 <= last <= 51
    return last+1, peers+(112,)


def changed(control, answer, sink):
    # Independently compare every affected home through the first five handoffs.
    def extract(data):
        d = labels(data, sink)
        window = {}
        for u, entries in data[0].items():
            for pair, k in zip(entries, d[u], strict=True):
                if k < 6:
                    window.setdefault((k, u), []).append(pair)
        return window

    expected = extract(control)
    expected[0, 233].extend([(0, 280), (0, 186)])
    for step, u, sender, dest in ROUTE:
        expected[step, u] = [(1, sender)]
        if dest is not None:
            expected[step, u].append((0, dest))
    assert extract(answer) == expected


def archive():
    raw = decompress((HERE / "insert.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "349ff09931d2f88da6523eae70bd13bc1c7f87f03e8589320ffc7f970685a282"
    records = json.loads(raw)
    buyers = sorted(ANS["LAB"]["TEST"]["BUYERS"])
    assert records.keys() == {f"{i}-{j}" for i, j in combinations_with_replacement(buyers, 2)
                              if (i, j) != (0, 0)}
    return records


def early_forecast(control):
    _, _, rc, _ = control
    back = LAB["lookup"](control)
    credits = [back(233, i, 81) for i in (4, 5)]
    if None in credits:
        return None
    groups = sorted(i for u, i in rc if u == 14)
    return groups.index(credits[1])-groups.index(credits[0])


def arrivals(data, sink):
    w, _, rc, _ = data
    tape = CHAIN["count"](w, sink)[0]
    start = tape[233][rc[233, 4][1]][0]
    return Counter((u, v, t-start) for u, book in w.items()
                   for (inc, v), (t, _, _) in zip(book, tape[u], strict=True)
                   if inc and 0 <= t-start <= 6)


def early_records():
    raw = decompress((HERE / "earlier_trigger.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == "a70902c765ae8bbab17e57a77eb57b32fba96d4e82354eb12393a77e04e4da13"
    return json.loads(raw)


def check_loss(data, early, sink):
    gap = early_forecast(data)
    assert gap in (2, 3, 4)
    expected = Counter({(284, 233, 5): 1, (237, 284, 6): 1}) if gap <= 2 else Counter()
    _, _, rc, _ = data
    d = labels(data, sink)
    assert d[233][rc[233, 4][1]] == -2*gap
    ordinary = arrivals(data, sink)
    changed_book = arrivals(early, sink)
    assert ordinary - changed_book == expected
    # A missing occurrence at the old label need not mean a missing payment.
    ref = LAB["lookup"](data)
    for book, step in ((data, 5), (early, 4)):
        _, _, rc, edges = book
        assert (rc[233, step], rc[284, 2]) in edges
        assert (rc[284, 2], rc[237, 4]) in edges
        counts = labels(book, sink)
        trigger = counts[233][rc[233, 4][1]]
        offset = 2*gap if step == 5 else 0
        assert counts[233][rc[233, step][1]] == trigger + offset
        assert counts[284][rc[284, 2][1]] == trigger + offset + 1
        assert counts[237][rc[237, 4][1]] == trigger + offset + 2
        back = LAB["lookup"](book)
        mark = ref(233, step, 81)
        assert mark is not None
        assert back(284, 2, 82) == back(237, 4, 83) == mark
    return gap


def run():
    rows, records, _, _, new = ANS["archive"]()
    src = rows[ANS["LAB"]["LAB"]["SOURCE"]["A"]]
    outcomes = Counter()
    same = 0
    ordinary, early = archive(), early_records()
    assert ordinary.keys() == early.keys()
    gaps = Counter()
    for tag, (before, after) in ordinary.items():
        data = ANS["panel"](rows, "A/0/00/"+tag, before)
        predicted = insert(data)
        assert predicted == control_proof(data, src, before)
        active = ANS["panel"](rows, "A/0/02/"+tag, after)
        actual = LAB["outcome"](active)
        assert actual == predicted
        changed(data, active, src["sink"])
        outcomes[actual] += 1
        same += insert(data, 0) == actual
        moved = ANS["panel"](rows, "A/0/20/"+tag, early[tag])
        gaps[check_loss(data, moved, src["sink"])] += 1
    assert gaps == {2: 12, 3: 55, 4: 10}
    print("Earlier trigger. Both losses on 12 of 77, neither on 65.")
    assert outcomes == {(52, (108, 112)): 34, (51, (54, 112)): 20,
                        (52, (112,)): 18, (50, (112,)): 5}
    assert same == 5
    print("77/77 new A pairs. Best constant 34, same depth 5.")

    src, cases, _ = ANS["LAB"]["archive"]()
    other = json.loads(decompress((HERE / "meeting.json.gz").read_bytes()))
    assert set(other) == set(LAB["menu"]())
    for tag, record in list(other.items()) + [(key.split("/")[-1], records[key]) for key in new]:
        data = LAB["control"](src, cases, tag)
        expected = control_proof(data, src, cases[tag])
        active = ANS["panel"](rows, "B/0/02/"+tag, record)
        changed(data, active, src["sink"])
        assert LAB["outcome"](active) == expected
        if tag in other:
            assert insert(data) == expected
    print("Local conditions checked on 77 A pairs and 81 B pairs.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
