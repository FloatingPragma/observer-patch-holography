"""Check both ends of every ticket. Compare the six receiver books, then the guide."""

from collections import Counter
import gzip
import json
from math import sqrt
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
ORIGINAL = run_path(str(HERE.parents[1] / "read.py"))
ALL = range(6)


def decode(ids, archive):
    """Use the receivers' own slots and count preceding marks at that receiver."""
    names, chart = archive["names"], archive["chart"]
    assert len(ids) == len(chart) == len(names) == len(set(names))
    words = [bytes.fromhex(archive["pages"][i]) for i in ids]
    sent, received = Counter(), Counter()
    history = [[] for _ in range(12)]
    detections = []
    for u, entries in enumerate(words):
        marks = 0
        turns = []
        for letter in entries:
            assert 0 <= letter < 6
            issue = letter < 3
            v = chart[u][0 if issue else 1][letter % 3]
            assert v is not None
            if issue:
                sent[u, v] += 1
            else:
                received[v, u] += 1
            if u < 12 and v < 12:
                history[u].append((int(issue), v))
            if u < 6:
                assert v in ((u - 1) % 6, (u + 1) % 6, u + 6)
            elif u < 12:
                assert not issue
                if v == u + 6:
                    marks += 1
                else:
                    assert v == u - 6 and 1 <= marks < 28
                    detections.append((v, marks))
            elif u < 18:
                assert issue and (v == u - 6 or v >= 18)
                turns.append(v)
            else:
                assert not issue and 12 <= v < 18
        if 6 <= u < 12:
            assert marks == 28
        if 12 <= u < 18:
            assert turns[0] == u - 6 and len(set(turns[:3])) == 3
            assert turns == turns[:3] * 28
    assert sent == received and len(detections) <= 1
    return tuple(map(tuple, history)), detections, tuple(words[6:12])


def compare(level):
    def load(p):
        return json.loads(gzip.decompress((p / f"level{level}.json.gz").read_bytes()))

    d, prior = load(HERE), load(HERE.parents[1])
    assert d["names"][:12] == prior["names"][:12]
    openings = ORIGINAL["roots"]()
    assert len(openings) == 320
    old = [
        ORIGINAL["book"](row, prior["chart"], prior["ticks"])[0]
        for row in prior["books"]
    ]
    records = [decode(ids, d) for ids in d["books"]]
    empty, hits, _ = records[d["blank"]]
    assert not any(empty) and not hits
    hist = {(s, k): Counter() for s in ALL for k in ("early", "late")}
    hist[0, "control"] = Counter()
    shared = {}
    for j, (h, row) in enumerate(zip(openings, d["cases"], strict=True)):
        assert len(row["early"]) == len(row["late"]) == 6
        for s in ALL:
            original = old[prior["runs"]["clock-first"][6 * j + s]]
            _, path = ORIGINAL["strand"](original, h, s)
            panels = [("early", row["early"][s], 1), ("late", row["late"][s], 13)]
            if s == 0:
                panels.append(("control", row["control"], 14))
            cells = set()
            for label, idx, after in panels:
                observed, hits, receivers = records[idx]
                assert observed == tuple(original)
                (cell,) = hits
                outlet, marks = cell
                assert outlet == path[-1] - 6 and marks - after == len(path) - 1
                hist[s, label][cell] += 1
                cells.add(cell)
                if cell == (s, 14):
                    # Check the whole receiving side on shared hits, before reading the guide.
                    assert shared.setdefault(s, receivers) == receivers
                    issues = [v for outgoing, v in observed[s] if outgoing]
                    if label == "early":
                        assert h == (0,) * 6
                        assert issues == [(s - 1) % 6, (s + 1) % 6, s + 6]
                        assert path == tuple((s - i) % 6 for i in range(6)) + tuple(
                            (s + i) % 6 for i in range(7)
                        ) + (s + 6,)
                    else:
                        assert label == "late" and issues == [s + 6]
            assert len(cells) == len(panels)
    assert len(shared) == 6
    for s in ALL:
        early, late = hist[s, "early"], hist[s, "late"]
        assert early.total() == late.total() == 320
        assert {(u, t + 12): k for (u, t), k in early.items()} == late
        assert early.keys() & late.keys() == {(s, 14)}
        assert (early[s, 14], late[s, 14]) == (1, 88)
        assert all(2 <= t <= 14 and (t != 14 or u == s) for u, t in early)
        assert {((u - s) % 6, t): n for (u, t), n in early.items()} == hist[0, "early"]
    control = hist[0, "control"]
    assert control == {(u, t + 13): n for (u, t), n in hist[0, "early"].items()}
    assert not (control.keys() & hist[0, "early"].keys())
    print(
        f"Level {level}. Six launch sites, each with one overlap (1, 88). No control overlap."
    )
    print("Source, receiver and pilot", *(d["names"][j] for j in (0, 6, 12)))
    return hist


if __name__ == "__main__":
    assert __debug__
    small = compare(1)
    measured = compare(202)
    assert small == measured
    x, y = (measured[0, k][0, 14] for k in ("early", "late"))
    overlap = sqrt(x * y) / 320
    print(
        "Scalar overlap magnitude",
        overlap,
        "uniform efficiency upper bound",
        1 / (1 + overlap),
    )
    print(
        "Predicted scalar visibility for equal coherent weights",
        2 * sqrt(x * y) / (x + y),
    )
