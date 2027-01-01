"""A queue of single payments independently reconstructs every native journal."""

from collections import Counter, deque
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
HASH = {
    "extra202": "24ceb33fe4f4725d9063e5ff83a45b623e7b604cf5750cce483ce47ba38cfdd5",
    "extra4": "1a8b0fe584c5d8ff1836a1dbf6c83e72cc11c80f29cf52dd4143626214ad5a08",
    "extra5": "47623eba6397c9281df9b1b872d9a56e812225e2d7c219cfc79bb6c350d28077",
    4: "979fa5a50edfd2422cecfbe02b4856b54d4b6caa9e3164ec6b5666fd500dfb49",
    5: "6410c97643982616a504218203580bd5767db961652494e81be8d2f711a396fb",
    202: "6689a8720c34697cf014fe94f53d9ee294cf4d308f0a4df69ea3f22a65aa755f",
    "early": "c81ab3c32756ce7eefd95c3b83c04ad6065cbe4c1a09020d9e2afd9cc2000c6a",
}
PANEL = ("1100", "0011", "1111")


def load(name, key):
    raw = decompress((HERE / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == HASH[key]
    return json.loads(raw)


def rotate(bits, n):
    i = n % 4
    return bits[i:] + bits[:i]


def replay(lab, chart, source, turns, q, record, control=False):
    stops, tape, *page = record
    assert len(page) == (q == 3)
    assert stops[:13:3] == [4, 54, 128, 226, 340]
    stages = lab["stages"]
    first = lab["sources"]
    last = lab["outputs"]
    j = last[0]
    end = lab["last"]
    commands = [([], 0)]
    for step, (fork, cw, ccw) in zip(turns, stages, strict=True):
        before, after = (ccw, cw) if step == "0" else (cw, ccw)
        commands.extend([(before, 2), (fork, 2), (after, 2)])
    if control:
        commands[2], commands[3] = commands[3], commands[2]
    commands.append(([last[1 if q == 3 else q]], 1))
    if q == 3:
        commands.append(([last[3]], 1))
    stock = {h: c[4] for h, c in chart.items()}
    hand = {h: c[3] for h, c in chart.items()}
    label = dict.fromkeys(chart, 0)
    for h, b in zip(first, source, strict=True):
        label[h] = 3 + 4 * int(b)
    credit = Counter()
    pages = dict.fromkeys(chart)
    books = {h: bytearray() for h in chart}
    sent = Counter()
    assert (
        sum(stock.values())
        == {4: 301, 5: 300, 202: 298}[lab["level"]] + len(lab.get("path", [0, 1])) - 2
    )
    assert sum(len(h) * n for h, n in commands) == 97 + (q == 3)
    for i, ((group, g), stop) in enumerate(zip(commands, stops, strict=True)):
        for h in group:
            stock[h] += g
        work = deque(h for h in stock if stock[h] > 1)
        while work:
            h = work.popleft()
            if stock[h] <= 1:
                continue
            d = hand[h]
            v = chart[h][1][d]
            assert v in chart
            slot = chart[v][2].index(h)
            hand[h] = (d + 1) % 3
            stock[h] -= 1
            stock[v] += 1
            sent[h, v] += 1
            credit[v] += 1
            payload = label[h]
            books[h].append(d + 8 * payload)
            books[v].append(3 + slot + 8 * payload)
            if not label[v] and payload == 3:
                pages[v] = (v, credit[v])
            label[v] |= payload
            if pages[v] is None:
                pages[v] = pages[h]
            for arm in (h, v):
                if stock[arm] > 1:
                    work.append(arm)
        assert max(stock.values()) == 1 and credit.total() == stop
        if i % 3 == 0:
            idx = i // 3
            sites = stages[idx][0] if idx < 4 else last
            assert all(len(books[h]) == credit[h] == 1 for h in sites)
            if idx == 4:
                assert not books[end]
            expected = rotate(source, turns[:idx].count("1"))
            for h, b in zip(sites, expected, strict=True):
                mask = 0 if control and i else 3 + 4 * int(b)
                assert books[h][0] // 8 == mask
                assert pages[h] == ((h, 1) if mask == 3 else None)
    sites, offsets = lab["columns"][str(q)]
    assert sites == sorted(h for h, w in books.items() if w)
    payload = bytes.fromhex(tape)
    assert len(payload) == 2 * credit.total()
    for h, lo, hi in zip(sites, offsets, offsets[1:] + [len(payload)], strict=True):
        assert payload[lo:hi] == books[h]
    assert len(books[j]) == 3 and credit[j] == 2 and len(books[end]) == credit[end] == 1
    # The comparator and click reader are the only phase detectors used.
    x, y = books[j][0] // 8, books[j][1] // 8
    click = books[end][0] // 8
    if control:
        assert x == y == click == 0
    else:
        assert x in (3, 7) and y in (3, 7) and click == (x | y)

    if q == 3:
        v = last[2]
        assert len(books[v]) == 3 and credit[v] == 2
        if pages[end] is None:
            assert page == [0]
        else:
            owner, stamp = pages[end]
            assert page == [stamp * 2**32 + owner + 1]

    def public(h):
        return bytes(books[h]), pages[h]

    return (x, y, click), tuple(public(h) for h in (*last, end)), sent


def code(v):
    a, b, c = (v >> i & 1 for i in range(3))
    d = 1 if v == 7 else 1 - c
    return f"{a}{d}{b}{c}"


def verify_menu(labels, results):
    for v in (1, 5, 6, 2, 7):
        a, b, c = (v >> i & 1 for i in range(3))
        nxt = (a ^ b ^ c) + 2 * c + 4 * a
        assert rotate(code(v), 1) == code(nxt)
    assert tuple(map(code, (1, 6, 7))) == PANEL
    # Read back both signs at the final station alone, on either question.
    decoded = {}
    signatures = {t: [] for t in labels}
    for w, q in product(labels, (1, 2)):
        parity = [Counter(), Counter()]
        for t in labels:
            (x, y, _), records = results[t, w, q]
            assert decoded.setdefault(records[4], (x, y)) == (x, y)
            signatures[t].append(records[4])
            parity[t.count("1") % 2][(records[0], records[q], records[4])] += 1
        assert parity[0] == parity[1]
    assert len(decoded) == 4
    assert len(set(map(tuple, signatures.values()))) == 16


def audit(level, early):
    lab = load("cycle" + str(level), level)
    chart = {int(k): v for k, v in lab["cells"].items()}
    assert len(lab["rows"]) == 512 and lab["level"] == level
    results, prices, observed = {}, {}, {}
    labels = ["".join(k) for k in product("01", repeat=4)]
    for tag, w, q in product(labels, labels, (1, 2)):
        raw = lab["rows"][tag + w + str(q)]
        answer, histories, counts = replay(lab, chart, tag, w, q, raw)
        active = rotate(tag, w.count("1"))
        assert answer[:2] == tuple(3 + 4 * int(active[h]) for h in (0, q))
        assert prices.setdefault(q, counts) == counts
        assert observed.setdefault((active, q), histories) == histories
        results[tag, w, q] = answer, histories
    verify_menu(labels, results)
    for tag, q in product(PANEL, (1, 2)):
        raw = early[tag + str(q)]
        _, _, counts = replay(lab, chart, tag, "0000", q, raw, True)
        assert prices[q] == counts
    base = None
    for w in labels:
        # Keep each observer's entire local payment word and retained page.
        ref = Counter(tuple(results[t, w, 2][1][i] for i in (0, 2, 4)) for t in PANEL)
        for i in range(4):
            assert Counter(results[t, w, 2][1][i] for t in PANEL) == Counter(
                results[t, "0000", 2][1][i] for t in PANEL
            )
        assert sum(results[t, w, 2][0][0] == results[t, w, 2][0][1] for t in PANEL) == 1
        if base is None:
            base = ref
        assert ref == base
        pairs = [results[t, w, 1][0] for t in PANEL]
        assert sum(a == 3 for a, _, _ in pairs) == sum(b == 3 for _, b, _ in pairs) == 1
        assert sum(a == b for a, b, _ in pairs) == (1 if w.count("1") % 2 else 3)
        assert sum(c == 3 for _, _, c in pairs) == (0 if w.count("1") % 2 else 1)
        for t in PANEL:
            assert results[t, w, 2][0][0] == results[t, w, 1][0][0]
    for t, q in product(labels, (1, 2)):
        assert results[t, "0000", q] == results[t, "1111", q]
    print(
        level,
        lab["outputs"],
        lab["last"],
        [prices[q].total() for q in (1, 2)],
        "512 matched trials, 6 controls",
    )
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    early = load("early", "early")
    for level in (4, 5, 202):
        audit(level, early[str(level)])
