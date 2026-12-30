"""Compute exact before/after gaps for every C mark and every addressed C reply."""

from graphlib import TopologicalSorter
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
COUNTS = run_path(str(HERE.parent / "read.py"))
OLD = COUNTS["SOURCE"]


def measure(row, chart):
    _, c, e, de, dc, _ = row["homes"]
    events, tickets, order = OLD["OPT"]["books"](row["prior"], row["words"], chart)
    keyed = {(p, i): (q, j) for _, p, q, i, j in row["retired"] + row["science"]}
    assert len(keyed) == len(row["retired"]) + len(row["science"]) and keyed == tickets
    clocks = {e: [], c: []}
    for phase, p, q, i, j in row["retired"]:
        if phase == "clock" and (p, q) in ((de, e), (dc, c)):
            assert tickets[p, i] == (q, j)
            clocks[q].append((q, j))
    assert all(len(v) == 313 and v == sorted(v) for v in clocks.values())
    marks = clocks[e]
    indices = {n: i for i, n in enumerate(marks, 1)}
    before = {}
    after = {}
    end = len(marks) + 1
    seq = tuple(TopologicalSorter(order).static_order())
    for n in seq:
        before[n] = max([indices.get(n, 0), *(before[p] for p in order[n])])
    for n in reversed(seq):
        after[n] = min(after.get(n, end), indices.get(n, end))
        for p in order[n]:
            after[p] = min(after[n], after.get(p, end))

    def span(n):
        return before[n], after[n] - 1

    def certify(n, gap):
        graph = {k: set(v) for k, v in order.items()}
        if gap:
            graph[n].add(marks[gap - 1])
        if gap < len(marks):
            graph[marks[gap]].add(n)
        schedule = list(TopologicalSorter(graph).static_order())
        rank = {v: i for i, v in enumerate(schedule)}
        assert all(rank[p] < rank[k] for k, ps in order.items() for p in ps)
        assert sum(rank[m] < rank[n] for m in marks) == gap

    cm = clocks[c]
    spans = [span(n) for n in cm]
    # A per-mark bound does not license arbitrary combinations. Check two entire,
    # source-independent one-to-one interleavings against every signed dependency.
    for delta in (-1, 0):
        graph = {k: set(v) for k, v in order.items()}
        for j, n in enumerate(cm, 1):
            gap = j + delta
            if gap:
                graph[n].add(marks[gap - 1])
            if gap < len(marks):
                graph[marks[gap]].add(n)
        schedule = tuple(TopologicalSorter(graph).static_order())
        rank = {v: i for i, v in enumerate(schedule)}
        assert len(rank) == len(order) and all(
            rank[p] < rank[n] for n, ps in order.items() for p in ps
        )
    replies = []
    for phase, p, q, i, j in row["science"]:
        if phase.startswith("reply"):
            assert (p, q) == (c, e) and tickets[p, i] == (q, j)
            replies.append(span((p, i)))
    for gap in spans[149]:
        certify(cm[149], gap)
    return spans, replies


def show(label, spans, replies):
    worst = max(hi - lo for lo, hi in spans[3:303])
    print(
        label,
        "C mark 150",
        spans[149],
        "maximum mark-width over C[4..303]",
        worst,
        "full 313 maximum",
        max(b - a for a, b in spans),
        "C reply gaps",
        replies,
    )


def original():
    p = OLD["M"]["load"](HERE.parents[1] / "paired.json.gz")
    assert p["14"]["trials"] == p["18"]["trials"]
    readings = {}
    for arm in ("blank", "direct"):
        for name, row in p["14"]["trials"][arm]["continuation"].items():
            s, r = measure(row, p["14"]["roster"])
            show("old " + name, s, r)
            readings[name] = s
    return readings


def periodic():
    data = OLD["M"]["load"](HERE / "books.json.gz")
    assert data["14"]["trials"] == data["18"]["trials"]
    table = data["14"]
    old = OLD["M"]["load"](HERE.parents[1] / "paired.json.gz")["14"]
    chart = table["roster"]
    records = {}
    for base in ("blank", "direct"):
        for name, row in table["trials"][base]["continuation"].items():
            reading, replies = measure(row, chart)
            records[name] = reading
            show(name, reading, replies)
            b, c, e, de, dc, sham = row["homes"]
            assert str(b) not in row["words"] and str(sham) not in row["words"]
            assert len(row["episodes"]) == (21 if name.endswith("/active") else 0)
            occupied = name.split("/")[0] in ("late", "early")
            if row["episodes"]:
                expected = [(3 + 15 * k if occupied else 9 + 15 * k) for k in range(21)]
                assert replies == [(v, v + 1) for v in expected]
                assert reading[149][1] - reading[149][0] < 20
                assert (
                    min(lo - j for j, (lo, hi) in enumerate(reading[3:303], 4)),
                    max(hi - j for j, (lo, hi) in enumerate(reading[3:303], 4)),
                ) == (-9, 14)
                baseline = old["trials"][base]["continuation"][
                    name.split("/")[0] + "/paired"
                ]
                window = baseline["windows"]["reset"]
                first = row["episodes"][0]["reset"]
                for home, key in ((e, "E"), (c, "C")):
                    words = bytes.fromhex(row["words"][str(home)])
                    assert words[: first[key + "_version"]].hex() == window[key]
                    original = bytes.fromhex(baseline["words"][str(home)])
                    own = sum(x % 8 < 3 for x in words) - sum(
                        x % 8 < 3 for x in original
                    )
                    incoming = len(words) - len(original) - own
                    assert (own, incoming) == ((114, 19) if home == e else (57, 38))
            for j, ep in enumerate(row["episodes"]):
                assert (
                    ep["start"] == 3 + 15 * j
                    and ep["index"] == j
                    and ep["stock"] == int(occupied)
                )
                for key in ("before", "reset"):
                    bids = ep[key]["bids"]
                    assert [len(batch) - 1 for batch in bids] == [2, 2 - int(occupied)]
                    assert OLD["M"]["flight"](c, bids[1][-1], chart) == [c, e]
                    assert ep[key]["sham_bid"] == (1 if name.startswith("sham") else 2)
                for sig in ("request", "second", "reply"):
                    p, q, i, k = ep[sig]
                    assert (p, q) == ((c, e) if sig == "reply" else (e, c))
                    assert [f"{sig}/{j}", p, q, i, k] in row["science"]
                    cutoff = ep["withdraw_version"]
                    assert ep["before"]["C_version"] < (i if p == c else k) <= cutoff
                assert ep["reset"]["C_version"] == ep["withdraw_version"] + 2
            for mode in ("vacant", "early"):
                ref = table["trials"][("blank" if mode == "vacant" else "direct")][
                    "continuation"
                ]
                other = {"sham": "vacant", "late": "early"}.get(name.split("/")[0])
                if other == mode:
                    match = ref[mode + "/" + name.split("/")[1]]
                    assert all(
                        row[k] == match[k]
                        for k in ("science", "retired", "words", "prior")
                    )
    return records


def save_table(old, new):
    curves = [
        old["late/paired"],
        old["vacant/paired"],
        new["late/active"],
        new["vacant/active"],
        new["late/idle"],
    ]
    header = ["C_mark"]
    for tag in (
        "two_occupied",
        "two_vacant",
        "periodic_occupied",
        "periodic_vacant",
        "silent",
    ):
        header.extend((tag + "_min", tag + "_max"))
    lines = ["\t".join(header)]
    for j in range(313):
        lines.append(
            "\t".join(map(str, [j + 1, *(x for curve in curves for x in curve[j])]))
        )
    text = "\n".join(lines) + "\n"
    dest = HERE / "gaps.tsv"
    if sys.argv[1:] == ["--record-table"]:
        with dest.open("x") as handle:
            handle.write(text)
    assert dest.read_text() == text


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    if sys.argv[1:] not in ([], ["--record-table"]):
        raise SystemExit("Unknown argument.")
    save_table(original(), periodic())
