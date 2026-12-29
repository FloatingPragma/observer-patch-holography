"""Check the competing source exposures using dated payer and payee books."""

from collections import deque
import gzip
import json
from pathlib import Path
from runpy import run_path
from zipfile import ZipFile

HERE = Path(__file__).resolve().parent
PI = HERE.parents[2]
INFO = run_path(str(PI / "joint/pair_line/return_scan/natural/information/read.py"))


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def book(row, u, t):
    sizes = bytes.fromhex(row["increments"][u])
    words = bytes.fromhex(row["raw"][u])
    assert len(words) == sum(sizes)
    return words[: sum(sizes[:t])]


def mechanical(row, u):
    return row["increments"][u], bytes(w & 7 for w in bytes.fromhex(row["raw"][u]))


def verify():
    data = load(HERE / "books.json.gz")
    history = load(INFO["HERE"] / "books.json.gz")["202"]
    assert data["sources"] == history["sources"]
    s, u, j, a, b, k = (data["sites"][x] for x in ("S", "U", "J", "A", "B", "K"))
    assert s == history["sources"][1] and [j, a, b] == [
        r["name"] for r in history["examples"]["local/new/8"]
    ]
    graph = INFO["working_chart"](history["sources"])
    profile = run_path(str(PI / "families/face_returns/bounded_charge/profile.py"))
    with ZipFile(profile["PATCH"]) as z:
        raw = profile["array_bytes"](z, "homes", "<U123", (3226,)).decode("utf-32le")
    order = {
        str(2 * int(raw[i : i + 123].rstrip(chr(0))) + lane): 2 * (i // 123) + lane
        for i in range(0, len(raw), 123)
        for lane in (0, 1)
    }
    distances = {a: 0}
    q = deque([a])
    while q:
        v = q.popleft()
        for h in graph[v]:
            if h not in distances:
                distances[h] = distances[v] + 1
                q.append(h)
    assert distances[k] == 103 and distances[s] == 95 and distances[u] == 94
    chart = data["charts"]
    for v, p in chart.items():
        assert [x for x in p["out"] if x is not None] == graph[v]
        assert [x for x in p["incoming"] if x is not None] == sorted(
            graph[v], key=order.get
        )
    assert [distances[v] for v in chart[s]["out"]] == [94, 96, 96]

    def price(row, v, t, start_stock):
        w = book(row, v, t)
        credit = sum(3 <= z & 7 < 6 for z in w)
        debit = len(w) - credit
        receipts = row["prices"][str(t)][v]
        assert len(receipts) == max(0, start_stock + credit - debit - 1)
        last = {}
        for i, (sender, payee, x, y, di, ci) in enumerate(receipts):
            assert (
                sender == v
                and x & 7 < 3
                and payee == chart[v]["out"][x & 7]
                and di == debit + i + 1
            )
            if payee is None:
                assert y is None and ci is None
                continue
            assert y >> 3 == x >> 3 and 3 <= y & 7 < 6
            assert sorted(graph[payee], key=order.get)[(y & 7) - 3] == sender
            assert ci == last.get(payee, ci - 1) + 1
            last[payee] = ci
        return len(receipts)

    rows = data["settings"]
    default = data["defaultDoor"]
    base = rows[f"4/{default}/1"]
    for v, arch in zip((j, a, b), history["examples"]["local/new/8"]):
        assert book(base, v, 98) == bytes.fromhex(arch["raw"])
    mechanical_quartet = []
    for t in (95, 96, 97, 98):
        who, v = ((j, a), (a, j), (j, b), (b, j))[t - 95]
        x = book(base, who, t)[len(book(base, who, t - 1)) :]
        y = book(base, v, t)[len(book(base, v, t - 1)) :]
        assert len(x) == len(y) == 1 and chart[who]["out"][x[0] & 7] == v
        assert chart[v]["incoming"][(y[0] & 7) - 3] == who and x[0] >> 3 == y[0] >> 3
        mechanical_quartet.append((x[0] & 7, y[0] & 7))
    cohorts = set()
    for key, row in rows.items():
        n, h, m = map(int, key.split("/"))
        slots = tuple((h + i) % 3 for i in range(min(3, n - 1)))
        cohorts.add(frozenset(slots))
        first = book(row, s, 1)
        assert [w & 7 for w in first] == list(slots) and all(
            z >> 3 == 2 * m for z in first
        )
        assert price(row, u, 0, 4) == 3 and price(row, u, 1, 4) == 5 + int(0 in slots)
        assert price(row, s, 0, n) == max(n - 1, 0)
        for v in (a, b, j):
            assert mechanical(row, v) == mechanical(base, v)
        assert [price(row, a, t, 4) for t in range(94, 99)] == [0, 1, 0, 0, 0]
        assert [price(row, j, t, 4) for t in range(94, 99)] == [1, 0, 1, 0, 1]
        assert [price(row, b, t, 4) for t in range(94, 99)] == [0, 0, 0, 1, 0]
        assert not any(w & (2 << 3) for w in book(row, a, 94))
        for t in (95, 96):
            bit = bool(book(row, a, t)[-1] & (2 << 3))
            assert bit == bool(m and 0 in slots)
        for v in (s, u, j, a, b):
            twin = rows[f"{n}/{h}/{1 - m}"]
            assert mechanical(row, v) == mechanical(twin, v)
    assert len(rows) == 18 and len(cohorts) == 8
    gate = base["gate"]
    assert gate["before"] == base["prices"]["94"][a] == []
    assert gate["after"] == base["prices"]["95"][a]
    assert gate["local"] == base["prices"]["94"][j][0]
    assert gate["local"][0:2] == [j, a] and gate["local"][4:] == [65, 45]
    assert gate["after"][0][0:2] == [a, j] and gate["after"][0][4:] == [48, 63]
    extrema = data["extremes"]
    T = data["limit"]
    assert T == 256
    top = extrema[f"{1 + 3 * (T // 2)}/{default}"]
    sizes = bytes.fromhex(top["increments"][s])
    assert all(sizes[t] == 3 for t in range(0, T, 2))
    for h in range(3):
        lower = extrema[f"0/{h}"]
        for v in (a, b, j):
            assert mechanical(lower, v) == mechanical(top, v)
            assert book(lower, v, 98) and [w & 7 for w in book(lower, v, 98)] == [
                w & 7 for w in book(base, v, 98)
            ]
    assert set(data["held"]) == {"37/2", "389/0"}
    for held in data["held"].values():
        for v in (a, j, b):
            assert mechanical(held, v) == mechanical(top, v)
    assert sum(w & 7 >= 3 for w in book(top, a, T)) == 71
    print(
        "All eight first-door subsets tested. A gained one payable task on receipt 45 in every arm; its bit identifies the geodesic first door. Locally omitting J’s transfer removes the task."
    )
    print(
        "Three lower work envelopes and the saturated upper envelope agree through 256 services (A receipt 71) on every mechanical slot and date at A, J and B."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    verify()
