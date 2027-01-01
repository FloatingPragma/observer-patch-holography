"""Read F's memory, P's payment and H's Y registration on fixed contacts."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
VERIFY = run_path(str(HERE / "verify.py"))
W = run_path(str(HERE.parents[2] / "wheel.py"))
DIGEST = "6ade73d07f517297803946b659b358287c25a5aa268e6a582d73542512ffbb32"
MODES = ("idle", "together", "flip", "odd")
INPUTS = tuple(product(range(8), range(1, 4)))


def archive():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    return json.loads(raw)


def read(lab, run):
    p, h, d, s, x, f, y = lab["sites"]
    chart = lab["chart"]
    words = {int(u): bytes.fromhex(w) for u, w in run["words"].items()}
    data = words[p].split(bytes(range(3)))
    assert data[0] == b"" and all(
        3 + chart[str(p)][1].index(h) in row for row in data[1:81]
    )
    b = {t: int(3 + chart[str(p)][1].index(f) in data[t]) for t in range(1, 81)}
    c = {}
    pc = 3 + chart[str(h)][1].index(p)
    q = last = 0
    marks = {}
    for op, mark in zip(
        (op for op in words[h] if op >= 3), run["marks"][1], strict=True
    ):
        if op == pc:
            q += 1
            c[q] = int(mark == last)
            marks[q] = mark
        assert op == pc or mark == last
        last = mark
        if q == 80:
            break
    assert q == 80
    rows = [bytes(g) for _, g in groupby(words[f], lambda op: op < 3)][:160]
    assert all(
        all((op < 3) == (i % 2 == 1) for op in row) for i, row in enumerate(rows)
    )
    reg = {
        t: 3
        - sum(
            len(r) * (1 if i % 2 else -1)
            for i, r in enumerate(rows[2 * t - 16 : 2 * t])
        )
        for t in (32, 40, 48, 56, 64)
    }
    return b, c, reg, marks


def phase(wheel, b, c, t):
    matches = [
        i
        for i in range(8)
        if all(
            (b[t + k], c[t + k])
            == (wheel[(i + 2 * k) % 8][0], not wheel[(i + 2 * k - 2) % 8][1])
            for k in range(-3, 1)
        )
    ]
    return matches[0] if len(matches) == 1 else None


def prices(run, t):
    return tuple(w.count("1") for w in run["bills"][str(t)]["requests"])


def frequencies(rows):
    return tuple(rows.count((i, j)) for i, j in product(range(2), repeat=2))


def continuation(run, cut):
    lengths, starts = cut
    return (
        {
            u: w[2 * lengths.get(int(u), 0) :]
            for u, w in run["words"].items()
            if len(w) > 2 * lengths.get(int(u), 0)
        },
        tuple(a[n:] for a, n in zip(run["marks"], starts, strict=True)),
    )


def check():
    paid = 0
    mismatches = Counter()
    for lab in archive():
        chart = {int(u): row for u, row in lab["chart"].items()}
        for g, k in INPUTS:
            cuts = {}
            for mode in MODES:
                key = f"{g}{k}{mode}"
                count, labels, lengths, decisions = VERIFY["replay"](lab, chart, key)
                paid += count
                if mode == "flip":
                    assert labels[48] == labels[64]
                    assert decisions[48] + decisions[56] == 4
                if mode != "idle":
                    for t in (64, 80):
                        end = continuation(lab["runs"][key], lengths[t])
                        common = cuts.setdefault(t, end)
                        mismatches[t, "words"] += common[0] != end[0]
                        mismatches[t, "marks"] += common[1] != end[1]
        print(lab["sites"][0], paid, mismatches)
    assert paid == 3734728 and not any(mismatches.values())
    return paid


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
