"""Replay the payments once, propagating three independent date columns."""

from gzip import decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
BEAT = HERE.parents[1]
PRIMARY = run_path(str(HERE.parent / "check.py"))
TERMINAL = run_path(str(BEAT / "terminal/check.py"))
HASH = "756bbba4f67ae1a3d5ba9837fffa3d46d8209e9b26f6d9a186e85fddc8491742"
P, H, M = 0, 1, 7


def replay(lab, cut, dose):
    ids = lab["ids"] + [lab["sink"]]
    send = [[ids.index(v) for v in r] for r in lab["near"]]
    take = [[ids.index(v) for v in r if v >= 0] for r in lab["priority"]]
    hands = lab["hand"][:]
    stock = lab["stock"] + [0]
    lanes = [[i for i in range(11) if ids[i] % 2 == lane] for lane in (0, 1)]
    words = [bytearray() for _ in send]
    known = [[0, 0, 0] for _ in send]
    clocks = (P, H, M)
    history = {i: [] for i in clocks}
    slots = []
    step = 0
    while stock[-1] < 2048 + sum(dose):
        paid = set()
        for i in lanes[step % 2]:
            for _ in range(min(stock[i] - 1, 3)):
                d = hands[i]
                words[i].append(d)
                v = send[i][d]
                hands[i] = (d + 1) % 3
                stock[i] -= 1
                stock[v] += 1
                paid.add((i, v))
        for v in lanes[1 - step % 2]:
            for k, u in enumerate(take[v]):
                if (u, v) not in paid:
                    continue
                words[v].append(k + 3)
                known[v] = list(map(max, known[v], known[u]))
                if v in clocks:
                    known[v][clocks.index(v)] = len(history[v]) + 1
                    history[v].append(known[v])
                if (u, v) == (H, P):
                    slots.append(len(history[P]))
        if (H, P) in paid and len(slots) == cut:
            for u, d in zip((6, 7, 10), dose, strict=True):
                stock[u] += d
        step += 1
        assert step < 5000
    assert stock[:11] == [1] * 11
    reports = [
        [[r[i] for r in history[P]], [r[0] for r in history[u]]]
        for i, u in enumerate((H, M), 1)
    ]
    return [w.hex() for w in words], reports, slots


def audit(lab, bills, terminal, archive, pooled):
    late = 65 + lab["side"]
    cases = [(64, n) for n in product(range(4), repeat=3) if sum(n) <= 3]
    cases.extend((late, n) for n in ((1, 0, 1), (0, 3, 0)))
    published = {
        "000": "blank",
        "100": "C1",
        "010": "C2",
        "001": "C3",
        "300": "threeNear",
        "003": "threeFar",
    }
    views = {}
    signals = {}
    assert len(archive) == len(cases) == 22
    for cut, dose in cases:
        key = "".join(map(str, dose))
        words, reports, slots = replay(lab, cut, dose)
        raw = json.dumps([words, *reports], separators=(",", ":")).encode()
        strips = [[mark[0][i - 1] for i in slots] for mark in reports]
        assert [x[64:85] for x in strips] + [sha256(raw).hexdigest()] == archive[
            f"{cut}/{key}"
        ]
        if key in published:
            baseline = bills["rows"][published[key]]
            assert baseline["words"] == words and baseline["front"] == reports[0]
        if key == "000":
            assert terminal["7"] == reports[1]
        views[cut, key] = (words[P], tuple(reports[0][0]), tuple(reports[1][0]))
        if cut == 64:
            h, m = map(tuple, strips)
            signals[key] = h, m
            dates = [j for j in range(1, 64) if m[j] != m[j - 1]]
            signature = (dates[0] + 1, dates[1] - dates[0])
            index = signature, m[64:85]
            assert pooled.setdefault(index, key) == key
            if key == "010":
                at = slots[66]
    assert views[64, "010"][:2] == views[64, "003"][:2]
    a, b = views[64, "010"][2], views[64, "003"][2]
    assert a[: at - 1] == b[: at - 1] and all(
        y == x + 1 for x, y in zip(a[at - 1 :], b[at - 1 :], strict=True)
    )
    assert signals["010"][1][65:67] == (25, 27)
    assert signals["003"][1][65:67] == (25, 28)
    assert at == (
        117
        if lab["side"] == 2
        else 118
        if lab["level"] == 2
        else 119
        if lab["reverse_priority"]
        else 117
    )
    assert len({v[:2] for (k, _), v in views.items() if k == 64}) == 19
    deadline = {(1, 1): 85, (1, 2): 78, (2, 1): 80, (2, 2): 80}[
        lab["side"], lab["extension"]
    ]
    for j, n in ((deadline - 1, 19), (deadline, 20)):
        assert len({m[64:j] for _, m in signals.values()}) == n
    assert signals["101"][1][65] != signals["030"][1][65]
    assert len({(h[111:139], m[111:139]) for h, m in signals.values()}) == 19
    assert all(
        x[111:139] == y[111:139]
        for x, y in zip(signals["101"], signals["030"], strict=True)
    )
    assert views[late, "101"] == views[late, "030"]


def read(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    source = read(BEAT / "free.json.gz", PRIMARY["BEAT"]["HASH"])
    bills = read(HERE.parent / "bills.json.gz", PRIMARY["DIGEST"])
    previous = read(BEAT / "terminal/terminal.json.gz", TERMINAL["DIGEST"])
    current = read(HERE / "dates.json.gz", HASH)
    pooled = {}
    for panel in zip(source, bills, previous, current, strict=True):
        audit(*panel, pooled)
    assert len(source) == 16 and len(pooled) == 80
    print("320 allocation trials and 32 delayed controls, both registrations verified")
