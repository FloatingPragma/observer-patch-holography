"""Recover a single command from H's own issues and replay both registrations."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BOTH = run_path(str(HERE.parent / "both.py"))
R = BOTH["R"]
DIGEST = "fb836fd1b5686a58870dda92e04727f0df271f8644446ba448301dd10944410b"
CASES = {"FS": (38, ((76, 85), (77, 85))), "VS": (35, ((74, 82), (74, 83)))}


def command(word, door, first):
    """Use only H's issues between two specified P receipts, then audit the rest."""
    gaps = word.split(bytes([door]))[1:129]
    assert len(gaps) == 128
    # gaps[k-1] is between P receipts k and k+1. Read k=first+1.
    answer = first + int(any(op < 3 for op in gaps[first]))
    for i, gap in enumerate(gaps):
        assert [op for op in gap if op < 3] == ([] if i == answer else [0, 1, 2])
    return answer


def settle(sites, chart, opening, when, run):
    """Independent integer settlement with the command read from H."""
    p, h, d, s, x, f, y = sites
    stock = Counter({u: (321 if u in (p, h, d) else 1) for u in sites})
    words = defaultdict(bytearray)
    hand, receipts = Counter(), Counter()
    known = {r: Counter() for r in (x, y, h)}
    marks = defaultdict(list)
    ordinary = 0

    def issue(u):
        assert stock[u] > 1
        stock[u] -= 1
        k = hand[u]
        words[u].append(k)
        hand[u] = (k + 1) % 3
        return chart[u][0][k]

    def receive(v, slot):
        nonlocal ordinary
        u = chart[v][1][slot]
        words[v].append(3 + slot)
        stock[v] += 1
        receipts[v] += 1
        ordinary += u == h and v == p
        for r, row in known.items():
            row[v] = receipts[v] if r == v else max(row[u], row[v])
            if (v == h and r in (x, y)) or (r == h and v in (x, y)):
                marks[r, v].append(row[v])

    lane = idle = 0
    checked = set()
    while idle < 2:
        start = ordinary
        idle += 1
        pending = defaultdict(list)
        for u in list(stock):
            if u < 0 or u % 2 != lane:
                continue
            for _ in range(min(3, stock[u] - 1)):
                idle = 0
                v = issue(u)
                if v < 0:
                    stock[v] += 1
                else:
                    assert v % 2 != lane
                    pending[v].append(chart[v][1].index(u))
        for v, slots in pending.items():
            assert len(slots) == len(set(slots))
            for slot in sorted(slots):
                receive(v, slot)
        lane = 1 - lane
        if start == ordinary or ordinary > 128:
            continue
        assert ordinary == start + 1
        if ordinary == 8:
            gf, gy = {"FS": (2, 0), "VS": (1, 2)}[opening]
            stock[f] += gf
            stock[y] += gy
        if ordinary == 16:
            stock[s] += 1
        if str(ordinary) in run["bills"]:
            bill = run["bills"][str(ordinary)]
            R["EARLY"]["purchase"](chart, stock, hand, (p, d), bill)
            checked.add(str(ordinary))
        if ordinary == when:
            assert hand[p] == 0 and set(chart[p][0]) == {s, f, h}
            for _ in range(3):
                v = issue(p)
                receive(v, chart[v][1].index(p))

    assert ordinary >= 128 and checked == set(run["bills"])
    assert stock[-1] == run["record"]["loss"]
    assert all(n == 1 for u, n in stock.items() if u >= 0)
    assert {str(u): w.hex() for u, w in words.items()} == run["record"]["words"]
    assert run["marks"] == {
        tag: [marks[h, leaf], marks[leaf, h]] for tag, leaf in (("X", x), ("Y", y))
    }
    return sum(receipts.values())


def predict(sites, chart, run, when, external):
    """Reuse the earlier transfer model without a command from P's book."""
    p, h, d, s, x, f, y = sites
    past = {tag: BOTH["trace"](run, chart, p, h, tag, 32) for tag in ("X", "Y")}
    words = run["record"]["words"]
    early = R["intakes"](words, p)[:32]
    tx, ty = (max(past[tag]) for tag in ("X", "Y"))
    mx, my = past["X"][tx][0], past["Y"][ty][0]
    bit = int(3 + chart[p][1].index(f) in early[ty - 3])
    extra = (when,)
    nx, rx = BOTH["advance"](chart[s][0], p, x, tx, mx, None, extra)
    ny, ry = BOTH["advance"](chart[f][0], p, y, ty, my, bit, extra)
    dep, _, _ = R["forecast"](p, ty, my, bit, extra)
    reports = {tag: BOTH["trace"](run, chart, p, h, tag, 129) for tag in ("X", "Y")}
    for tag, forecast in (("X", rx), ("Y", ry)):
        assert forecast == {t: v for t, v in reports[tag].items() if t > 32}
    fd = 3 + chart[d][1].index(f)
    recorded = R["intakes"](words, d)
    assert [w.replace(bytes([fd]), b"") for w in recorded[:128]] == external[:128]
    deposits = R["intakes"](words, p)[:129]
    assert [i for i, w in enumerate(deposits) if not w] == [when]
    sf = [3 + chart[p][1].index(u) for u in (s, f)]
    income = sum(map(len, early))
    prices, from_f = {}, {}
    for q in range(33, 129):
        income += 1 + nx[q] + ny[q]
        k = q + int(when < q)
        assert tuple(deposits[k - 1].count(op) for op in sf) == (nx[q], ny[q])
        assert sum(w.count(fd) for w in recorded[:q]) == dep[q]
        if str(q) in run["bills"]:
            available = sum(map(len, external[:q])) + dep[q]
            bp = 40 + 3 * k - income
            from_f[q] = sum(w.count(sf[1]) for w in deposits[:k]), dep[q]
            bd = 40 + 3 * q - available
            prices[q] = tuple(w.count("1") for w in run["bills"][str(q)]["requests"])
            assert prices[q] == (bp, bd)
    return reports, (tx, mx, ty, my, bit, sum(map(len, early))), prices, from_f


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    lab = json.loads(raw)
    sites = lab["sites"]
    p, h, d, _, _, f, _ = sites
    assert (p, h, d) == (662994, 662999, 663006)
    chart = {int(k): v for k, v in lab["chart"].items()}
    references = R["ARCHIVE"](
        R["TURN"].parents[2] / "books.json.gz", R["EARLY"]["DIGEST"]
    )
    (reference,) = (lab for lab in references if lab["sites"] == sites)
    assert reference["chart"][str(d)] == chart[d]
    fd = bytes([3 + chart[d][1].index(f)])
    external = [
        w.replace(fd, b"") for w in R["intakes"](reference["runs"]["free"]["words"], d)
    ]
    door = 3 + chart[h][1].index(p)
    results = {}
    paid = 0
    for name, run in lab["runs"].items():
        opening = name[:2]
        first = CASES[opening][0]
        word = bytes.fromhex(run["record"]["words"][str(h)])
        when = command(word, door, first)
        assert name == f"{opening}{when}"
        assert set(map(int, run["bills"])) == {first, first + 1, first + 2, 128}
        paid += settle(sites, chart, opening, when, run)
        results[opening, when] = predict(sites, chart, run, when, external)
    assert len(results) == 4
    for opening, (first, expected) in CASES.items():
        a, b = (results[opening, j] for j in (first, first + 1))
        assert a[:2] == b[:2]
        counts = tuple(sum(t > 32 for t in r) for r in a[0].values())
        assert counts == (12, 25 if opening == "FS" else 24)
        assert (a[2][first + 2], b[2][first + 2]) == expected
        fast = ((31, 31), (30, 31)) if opening == "FS" else ((28, 29), (28, 28))
        assert (a[3][first + 2], b[3][first + 2]) == fast
        assert a[2][first] == b[2][first] and a[2][128] == b[2][128]
        print(opening, "later reports X,Y", counts, "prices P,D", expected)
    assert paid == 79706
    return paid


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print("Payments replayed", check())
