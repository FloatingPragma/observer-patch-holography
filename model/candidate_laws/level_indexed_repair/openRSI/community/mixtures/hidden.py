"""Certify two hidden splits, a first-receipt reader and its sharp cost."""

from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "check.py"))
R = C["R"]
U, B, W, D, E = range(5)
CHARTS = {
    5: ([3, 0, 5, 12], {U: 10, D: 27}, 20),
    76: ([138, 107, 76, 51], {U: 103, D: 30}, 10),
}


def load(p, digest):
    raw = decompress(p.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def unit(ext):
    return [13, 0, 0, 15, 0] if ext == U else [15, 0, 0, 13, 0]


def service(row, chart, hands, m, dose, *, allocation=None):
    """Use excess units only. Record each half for the finite induction."""
    doors, peers, ext = chart
    hand = hands[:]
    store = [x * m for x in unit(ext)] if allocation is None else list(allocation)
    funds = sum(store)
    store.append(0)
    books = [bytearray() for _ in hand]
    admitted = False
    quiet = 0
    steps = []
    while quiet < 2:
        if books[W] and not admitted:
            assert len(books[W]) == 1 and books[W][0] >= 3
            store[W] += dose
            admitted = True
        lane = len(steps) % 2
        steps.append(
            (hand[:], store[:5], lane, quiet, admitted, [len(b) for b in books])
        )
        sent = set()
        for i, site in enumerate(row["sites"]):
            if site % 2 != lane:
                continue
            for _ in range(min(3, store[i])):
                d = hand[i]
                v = doors[i][d]
                store[i] -= 1
                store[v] += 1
                books[i].append(d)
                hand[i] = (d + 1) % 3
                sent.add((i, v))
        for v, ports in enumerate(peers):
            for j, u in enumerate(ports):
                if (u, v) in sent:
                    books[v].append(3 + j)
        quiet = 0 if sent else quiet + 1
    assert admitted and store == [0] * 5 + [funds + dose]
    if dose == 0 and allocation is None:
        assert hand == hands
        assert [sum(x < 3 for x in b) for b in books] == [
            3 * m * t for t in (6, 3, 3, 6, 2)
        ]
    return list(map(bytes, books)), steps


def loop(row, trials, dose):
    """At m=3 and 4 cut before half 33 and before half 45 respectively."""
    x, a = trials[3, dose]
    y, b = trials[4, dose]
    assert a[32][:5] == b[44][:5] and a[32][4]
    for seq, end in ((a, 32), (b, 44)):
        for _, stock, lane, *_ in seq[:end]:
            for j in (U, D):
                if row["sites"][j] % 2 == lane:
                    assert stock[j] >= 3
    assert a[32][-1][U] >= 12
    words = []
    for i in (B, W):
        p = a[32][-1][i]
        q = b[44][-1][i]
        assert p == b[32][-1][i] and q - p == 18
        initial, block, tail = x[i][:p], y[i][p:q], x[i][p:]
        if not dose:
            assert sum(z >= 3 for z in block) == 9
        for m in (3, 4, 7):
            assert trials[m, dose][0][i] == initial + block * (m - 3) + tail
        words.append((initial, block, tail))
    return words


def audit(row, obs):
    sites = row["sites"]
    chart = R["contacts"](row)
    ext = chart[2]
    core, leaves, price = CHARTS[sites[W]]
    assert row["level"] == 202 and sites == core + [leaves[ext]]
    assert obs["sites"] == sites and obs["priority"] == row["priority"]
    assert obs["unit"] == [unit(ext)[U], unit(ext)[D]]
    prime, hands, lane = C["replay"](sites, chart, row["first"], [1] * 5, 0)
    assert prime == row["prime"] and lane == 0
    trials = {}
    for m, dose, logs in obs["trials"]:
        assert (m, dose) not in trials
        books, steps = service(row, chart, hands, m, dose)
        assert [b.hex() for b in books] == logs
        trials[m, dose] = books, steps
        if dose in (0, price):
            tape = books[U]
            assert sum(z >= 3 for z in tape[:12]) == (3 if ext == U else 2)
            assert (tape[11] >= 3) == (ext == U and (not dose or sites[W] == 76))
    assert set(trials) == {
        (m, d)
        for m in (1, 2, 3, 4, 7)
        for d in (range(price + 1) if m < 4 else (0, price))
    }
    for m in (1, 2, 3):
        log = trials[m, 0][0]
        assert sum(x >= 3 for x in log[B]) == sum(x >= 3 for x in log[W]) == 9 * m
    passive = loop(row, trials, 0)
    active = loop(row, trials, price)[1]
    return trials, passive, active


def separate(x, y):
    return not (x.startswith(y) or y.startswith(x))


def possible(seen, early, form):
    """Can this prefix still occur? Never use an end marker."""
    if any(x.startswith(seen) for x in early):
        return True
    p, q, t = form
    if len(seen) <= len(p):
        return p.startswith(seen)
    if not seen.startswith(p):
        return False
    suffix = seen[len(p) :]
    while suffix.startswith(q):
        suffix = suffix[len(q) :]
    return t.startswith(suffix) or q.startswith(suffix)


def decode(book, forms):
    # Every step uses only the next ordinary mark at W.
    for i in range(1, len(book) + 1):
        left = [
            e for e, (early, form) in forms.items() if possible(book[:i], early, form)
        ]
        assert left
        if len(left) == 1:
            return left[0], i
    raise AssertionError("No decision on an actual entry")


def binary(w):
    return [z >= 3 for z in w[:11]]


def compare(rows, records):
    for e in (U, D):
        assert rows[e]["sites"][W] == rows[U]["sites"][W]
    site = rows[U]["sites"][W]
    price = CHARTS[site][2]
    base, other = records[U][0], records[D][0]
    assert rows[U]["prime"][B:D] == rows[D]["prime"][B:D]
    for field in ("doors", "incoming"):
        assert rows[U][field][B:D] == rows[D][field][B:D]
    assert records[U][1] == records[D][1]
    for m in (1, 2, 3, 4, 7):
        assert base[m, 0][0][B:D] == other[m, 0][0][B:D]
        if site == 76:
            for n in (0, price):
                assert binary(base[m, n][0][U]) == binary(other[m, n][0][U])
    # Exact failure witnesses for every cheaper purchase, unknown multiplier.
    for d in range(price):
        i, j = (1, 1) if d < 13 else ((2, 3) if d == 13 else (2, 2))
        assert not separate(other[i, d][0][W], base[j, d][0][W])
    forms = {
        e: ([records[e][0][m, price][0][W] for m in (1, 2)], records[e][2])
        for e in (U, D)
    }
    pu, qu, tu = forms[U][1]
    pd, qd, td = forms[D][1]
    assert pu == pd and qu == qd and len(qu) == 18
    assert max(len(tu), len(td)) < 18
    assert separate(tu, td) and separate(tu, qu) and separate(td, qu)
    for early in forms[U][0]:
        for opposite in forms[D][0]:
            assert separate(early, opposite)
    assert all(separate(x, pu) for e in forms for x in forms[e][0])
    for e in (U, D):
        data = records[e][0]
        # A separate survey of work, withheld from the running decoder.
        full = rows[e]["full"]
        matrix = [
            [F(sum(z < 3 for z in bytes.fromhex(full[j][i])), 432) for j in range(4)]
            for i in range(4)
        ]
        decisions = []
        for m in (1, 2, 3, 4, 7):
            observed = data[m, price][0]
            prediction, i = decode(observed[W], forms)
            assert prediction == e
            receipt = prediction == U
            assert sum(z >= 3 for z in observed[U][:12]) == (3 if receipt else 2)
            assert receipt == (data[m, 0][0][U][11] >= 3)
            decisions.append(i)
            _, volume, _, area, _ = R["survey"](matrix, prediction)
            assert volume == F(17, 144) and area == (F(1, 6) if receipt else F(7, 48))
        print(
            "W",
            site,
            "E at",
            "UBWD"[e],
            "priority",
            rows[e]["priority"],
            "decision entries",
            decisions,
            "64 A_W^2",
            area,
        )


def main():
    source = load(
        R["HERE"] / "books.json.gz",
        "e6e0724d2d59501e392aeccaa7b3147fb6f6b6b7539b1f7007ffdd76fa326b75",
    )
    obs = load(
        HERE / "observations.json.gz",
        "2938f6c4ea88819d96d37bcd3ad6c31744cf54db362fcc964910f0ad64fbaadc",
    )
    rows = [r for r in source if len(r["sites"]) == 5 and r["sites"][W] in CHARTS]
    groups = {}
    for row, o in zip(rows, obs, strict=True):
        group = groups.setdefault((row["sites"][W], row["priority"]), {})
        e = R["contacts"](row)[2]
        assert e not in group
        group[e] = (row, audit(row, o))
    assert len(groups) == 4 and len(rows) == 8
    for batch in groups.values():
        compare(
            {e: r for e, (r, _) in batch.items()}, {e: t for e, (_, t) in batch.items()}
        )
    print(
        "416 trials. All passive identities, repeating blocks, positive decisions and cheaper controls verified."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
