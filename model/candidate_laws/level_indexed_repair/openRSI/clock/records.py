"""Change global reading order while preserving every observer record and matched message."""

from collections import Counter, defaultdict, deque
from gzip import decompress
from hashlib import sha256
from heapq import heappush, heappop
from itertools import groupby
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
BLIND = (
    ROOT
    / "experiments/particle_identification/joint/field_probe_x/reversible_command/continuation/lattice/same_clock/peer/two_returns/orbit/source/turn/blind"
)
HASHES = {
    "books": "1fe2cd9685fe12764fe490dfc8d61a0cdbda2b10f70e2011b06563ca8a085f6d",
    "offset": "2160acf4b81c2bb5f1c8674923f9e6d8c07963b2c8f07f034fc0a6f5354ed647",
}


def panels(name):
    raw = decompress((BLIND / (name + ".json.gz")).read_bytes())
    assert sha256(raw).hexdigest() == HASHES[name]
    return json.loads(raw)


def match(books, chart):
    # The order along each directed door identifies the partner of every payment.
    issues = defaultdict(deque)
    for u, word in books.items():
        for i, op in enumerate(word):
            if op < 3 and (v := chart[u][0][op]) >= 0:
                issues[u, v].append((u, i))
    sent = {}
    incoming = {}
    for v, word in books.items():
        for j, op in enumerate(word):
            if op >= 3:
                u = chart[v][1][op - 3]
                assert u >= 0
                a = issues[u, v].popleft()
                sent[a] = (v, j)
                incoming[v, j] = a
    assert not any(issues.values())
    return sent, incoming


def scan(sites, books, chart, sent, incoming, order):
    """An enabled event has its previous local event and any incoming packet."""
    p, h, d, s, x, f, y = sites
    pos = Counter()
    credit = Counter()
    stamps = defaultdict(lambda: (0, 0))
    packets = {}
    ranks = []
    dates = []
    hmarks = []
    xmarks = []
    reports = {}
    pcount = 0
    ready = []

    def enable(u):
        j = pos[u]
        if j < len(books[u]) and ((u, j) not in incoming or (u, j) in packets):
            heappush(ready, order * u)

    for u in books:
        enable(u)
    processed = 0
    while ready:
        u = heappop(ready) * order
        i = pos[u]
        a = (u, i)
        op = books[u][i]
        processed += 1
        if op < 3:
            if a in sent:
                b = sent[a]
                packets[b] = stamps[u]
                if pos[b[0]] == b[1]:
                    enable(b[0])
        else:
            credit[u] += 1
            old = stamps[u]
            payload = packets.pop(a)
            hm = max(payload[0], old[0])
            xm = max(payload[1], old[1])
            if u == x:
                xmarks.append(hm)
                xm = credit[u]
            if u == h:
                sender = chart[h][1][op - 3]
                pcount += int(sender == p)
                dates.append(pcount)
                ranks.append(processed)
                hmarks.append(xm)
                hm = credit[u]
                if xm > old[1] and 73 <= pcount <= 89:
                    assert sender == p
                    start = xmarks[xm - 1] - 1
                    assert start >= 0
                    reports[xm] = (dates[start], pcount, processed - ranks[start])
            stamps[u] = (hm, xm)
        pos[u] += 1
        enable(u)
    assert not packets and all(pos[u] == len(w) for u, w in books.items())
    return [xmarks, hmarks], reports


def read(lab, name, stats):
    sites = lab["sites"]
    chart = {int(k): v for k, v in lab["chart"].items()}
    run = lab["runs"][name]
    books = {int(u): bytes.fromhex(w) for u, w in run["words"].items()}
    sent, incoming = match(books, chart)
    out = []
    for order in (1, -1):
        marks, reports = scan(sites, books, chart, sent, incoming, order)
        assert marks == run["marks"]
        out.append(reports)
    assert set(out[0]) == set(out[1])
    stats["histories"] += 1
    stats["matched payments"] += len(sent)
    stats["local operations"] += sum(map(len, books.values()))
    stats["compared mark entries"] += sum(map(len, run["marks"]))
    for m, (a, b, j) in out[0].items():
        c, d, k = out[1][m]
        assert a == c and b == d and b - a == 3
        stats["reports in 73 to 89"] += 1
        stats["order-sensitive gaps"] += int(j != k)
    return out[0]


def check():
    stats = Counter()
    for k, (ordinary, offset) in enumerate(
        zip(panels("books"), panels("offset"), strict=True)
    ):
        assert ordinary["sites"] == offset["sites"]
        assert ordinary["sites"][0] == (662994, 1728332)[k]
        for label in ("U30", "W43", *(f"A{n}{j}" for n in (3, 4) for j in range(4))):
            first = read(ordinary if not k else offset, f"{label}-{25+k}", stats)
            second = read(offset, f"{label}-{26+k}", stats)
            original = {m: (a, b) for m, (a, b, _) in first.items() if b <= 88}
            assert len(original) == 2
            for m, (a, b) in original.items():
                assert second[m][:2] == (a + 1, b + 1)
                stats["paired reports"] += 1
                stats["crossing 88"] += int(b == 88)
                stats["wrong with old start"] += int(second[m][1] - a != 3)
    assert stats["histories"] == 40 and stats["paired reports"] == 40
    assert stats["crossing 88"] == 2 and stats["wrong with old start"] == 40
    assert stats["order-sensitive gaps"] > 0
    return dict(stats)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
