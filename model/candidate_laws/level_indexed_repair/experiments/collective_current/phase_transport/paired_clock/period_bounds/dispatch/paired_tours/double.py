"""Reverse two replies before N next pays. The clock data come from native receipts."""

from bisect import bisect_left
from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import accumulate
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "check.py"))
N, W, P, Z = T["LAB"]["CREW"]
CREW = (N, W, P, Z)
DIGEST = "35cf5d41ced577375e2f20ad1d48dcc8318840eed796980891737e51d3a50be6"


def baseline():
    r = T["R"]
    lab = T["LAB"]["read"]("books.json.gz")
    data = T["archive"]("AB")
    row = data["5/1"]
    assert data["6/-1"] == row
    table = r["table"]()
    answers = tuple(r["decode"](bytes.fromhex(row["words"][str(N)]), table))
    ledger = []
    r["audit"](lab["5/1"], row, data["pairs"], answers,
               r["TEST"]["local_reader"]()[1], payment_count=361233, ledger=ledger)
    return row, answers, ledger


def changes(ledger):
    """Find X's reply and the next granted responder D, using the serial record."""
    sites = {}
    for i, (x, target, _, _, _, j) in enumerate(ledger):
        if x not in (P, Z) or target != N or (j - 2) % 14 != 8:
            continue
        a, b, c, d, e, f, g = ledger[i-1:i+6]
        if (a[:2] == [N, x] and c[0] == N and d[1] not in CREW and e[1] == N
                and e[0] not in (x, c[1]) and f[0] == N and g[1] not in CREW):
            assert c[1] == d[0] and e[0] == f[1] == g[0] and e[5] == j+1
            sites[i] = (x, a[5], e[0], j)
    assert Counter(x for x, *_ in sites.values()) == {P: 32, Z: 32}
    assert (P, 8300, W, 9544) in sites.values()
    assert all(i+6 < j for i, j in zip(sites, list(sites)[1:]))
    return sites


def plan(ledger, sites, reverse):
    # The two sends and two receipts involve distinct leaf operations.
    # Only their recipient's two credit ordinals exchange owners.
    issued = ledger.copy()
    grants = {i: u for i, (u, *_) in enumerate(ledger)
              if i == 0 or ledger[i-1][1] not in CREW}
    original = list(grants.values())
    for i, (x, r, donor, j) in sites.items():
        b, c, d, e = ledger[i:i+4]
        grants[i] = grants.pop(i+3)
        assert grants[i] == donor
        if reverse:
            b, e = e[:-1] + [j], b[:-1] + [j+1]
        issued[i:i+4] = [b, e, c, d]
    assert [grants[k] for k in sorted(grants)] == original
    return issued, grants


def score(row, answers, plan_data, sites, reverse, archive):
    issued, grants = plan_data
    books = {int(k): bytearray() for k in row["words"]}
    counts = {int(k): a.copy() for k, a in row["offsets"].items()}
    stock = dict.fromkeys(CREW, 1)
    reports = {x: [] for x in CREW[1:]}
    confirmed = dict.fromkeys(CREW[1:])
    incoming = {x: [] for x in CREW[1:]}
    for i, (u, v, out, inc, debit, credit) in enumerate(issued):
        if i in grants:
            stock[grants[i]] += 1
        assert stock[u] > 1
        stock[u] -= 1
        if v in stock:
            stock[v] += 1
        counts[u][0] += 1
        counts[v][1] += 1
        assert (debit, credit) == (counts[u][0], counts[v][1])
        books[u].append(out)
        books[v].append(inc)
        if v == N:
            confirmed[u] = counts[u][1]
            for x in incoming:
                incoming[x].append(confirmed[x])
        elif u == N:
            reports[v].append((counts[N][1], confirmed[v]))
        if i-5 in sites:
            assert stock == dict.fromkeys(CREW, 1)
        if i in sites:
            x, _, donor, j = sites[i]
            assert credit == j and u == (donor if reverse else x)
            assert issued[i+1][:2] == [x if reverse else donor, N]

    for x in CREW[1:]:
        signals = archive[str(x)]
        stamps, acks, at_n = [list(accumulate(series)) for series in signals]
        assert len(stamps) == len(acks) == len(reports[x])
        assert len(at_n) == len(incoming[x])
        assert all(m == s and (a is None or a == t)
                   for (m, a), s, t in zip(reports[x], stamps, acks, strict=True))
        assert all(a is None or a == b for a, b in zip(incoming[x], at_n, strict=True))
    for u, word in books.items():
        if u != N:
            assert word.hex() == row["words"][str(u)]
    r = T["R"]
    assert tuple(r["decode"](books[N], r["table"]())) == answers
    return books[N]


def enclosures(sites, first, last):
    """Price no step. Use only what the recipient learns at its next receipt."""
    counts = Counter()
    for key in first:
        stamps, acks, home = (list(accumulate(a)) for a in first[key])
        other = list(accumulate(last[key][2]))
        # Both local and foreign arrays start at their author's lifetime credit 2.
        for i, ack in enumerate(acks[1:]):
            r = i + 2
            if ack != r:
                continue
            low, high = stamps[i:i+2]
            counts[high - low] += 1
            for stream in (home, other):
                j = bisect_left(stream, r)
                assert stream[j] == r and low < j+2 <= high
        for x, r, _, j in sites.values():
            if int(key) == x:
                assert stamps[r-2:r] == [j-1, j+1] and acks[r-1] == r
                assert bisect_left(home, r)+2 == j
                assert bisect_left(other, r)+2 == j+1
    assert counts == {1: 25223, 2: 29532, 3: 7841}
    return counts


def check():
    raw = decompress((HERE / "double.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    trials = json.loads(raw)
    assert trials["5/1"] == trials["6/-1"]
    row, answers, ledger = baseline()
    sites = changes(ledger)
    serial = json.loads(decompress((HERE / "peers.json.gz").read_bytes()))
    for mount, arms in trials.items():
        first, last = arms
        a, b = [score(row, answers, plan(ledger, sites, j), sites, j, arm)
                for j, arm in enumerate(arms)]
        assert sum(i != j for i, j in zip(a, b, strict=True)) == 2*len(sites)
        for key in first:
            assert first[key][:2] == last[key][:2]
        enclosures(sites, first, last)
        assert any(first[k][2] != last[k][2] for k in first)
        assert any(first[k][0] != serial[mount]["AB"][k]["front"][1][1:] for k in first)
    return len(sites)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(), "interchanges per mount")
