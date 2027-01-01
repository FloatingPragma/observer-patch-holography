"""Decode one uninterrupted N book per mounting. Audit all delivered tickets separately."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE / "check.py"))
LAB, STATES = TEST["LAB"], TEST["STATES"]
N = TEST["N"]
ALIGNED = (0, 0, 0, 0)
SITES = "NWPZ"


def decode(word, first, later):
    """Only N's own ordered bytes enter. Require a complete paid word each time."""
    start = first[word[:12]]
    assert start == ALIGNED
    cursor, observations = 12, []
    while cursor < len(word):
        before = cursor
        s = start
        letters = []
        for _ in range(3):
            ((block, t),) = (
                (block, t)
                for block, t in later[s].items()
                if word.startswith(block, cursor)
            )
            (letter,) = (u for u in SITES if TEST["S"]["step"](s, u)[0] == t)
            letters.append(letter)
            cursor += len(block)
            s = t
        d, e, repeated = letters
        assert repeated == e
        ticks = sum(c >= 3 for c in word[before:cursor])
        observations.append((start, d, e, s, ticks, cursor - before))
        start = s
    assert start == ALIGNED and len(observations) == 864
    assert {row[:3] for row in observations} == set(product(STATES, SITES, SITES))
    return tuple(observations)


def audit(lab, records, sequence, observations):
    """Pay each grant independently from the measured chart and match both copies."""
    graph = {int(k): v for k, v in lab["chart"].items()}
    home = lab["preparation"]["start"]
    holdings = {u: home[str(u)].copy() for u in graph}
    pages = {u: bytearray() for u in graph}
    offsets = {u: [0, 0] for u in graph}

    def ordinal(u, v, k, i, debit, credit):
        for site, index, n in ((u, 0, debit), (v, 1, credit)):
            if site in offsets:
                offsets[site][index] += 1
                assert offsets[site][index] == n

    # The original archive also reports the eighth ticket on an intact copy.
    # This preparation commissions the four workers immediately after ticket seven.
    for op, ticket in lab["flight"]["preparation"]:
        if op == "turn":
            ordinal(*ticket)
    for ticket in lab["flight"]["tickets"][:7]:
        ordinal(*ticket)
    for op, ticket in lab["preparation"]["prep"]:
        if op == "turn":
            ordinal(*ticket)
    assert {str(u): a for u, a in offsets.items()} == records["offsets"]
    tickets = iter(records["tickets"])

    def grant(source):
        holdings[LAB["LOCAL"][source]][0] += 1
        while ready := [x for x in LAB["CREW"] if holdings[x][0] > 1]:
            (payer,) = ready
            u, v, k, i, debit, credit = next(tickets)
            assert payer == u and holdings[u] == [2, k]
            assert 0 <= k < 3 and graph[u][0][k] == v
            assert 3 <= i < 6 and graph[v][1][i - 3] == u
            ordinal(u, v, k, i, debit, credit)
            pages[u].append(k)
            pages[v].append(i)
            holdings[u] = [1, (k + 1) % 3]
            holdings[v][0] += 1
        assert all(holdings[u][0] == 1 for u in LAB["CREW"])

    for letter in "NNNNNN":
        grant(letter)
    assert len(pages[N]) == 12

    def buyers():
        return sum(len(v) for u, v in pages.items() if u not in LAB["CREW"])

    def height(s):
        return sum((0, 2, 1)[k] for k in s[1:])

    assert buyers() == 6
    for pair, (start, d, e, end, ticks, n) in zip(sequence, observations, strict=True):
        assert pair == d + e
        assert LAB["offsets"]({str(u): holdings[u] for u in graph}, home) == start
        j = len(pages[N])
        initial = buyers()
        for source in pair + pair[1]:
            prior = LAB["offsets"]({str(u): holdings[u] for u in graph}, home)
            begin = len(pages[N])
            old = buyers()
            for letter in source + "NNNNNN":
                grant(letter)
            final = LAB["offsets"]({str(u): holdings[u] for u in graph}, home)
            receipts = sum(x >= 3 for x in pages[N][begin:])
            assert 2 * receipts + height(prior) - height(final) == buyers() - old == 7
        assert 2 * ticks + height(start) - height(end) == buyers() - initial == 21
        assert LAB["offsets"]({str(u): holdings[u] for u in graph}, home) == end
        assert n == len(pages[N]) - j
        assert ticks == sum(c >= 3 for c in pages[N][j:])
    assert next(tickets, None) is None and len(records["tickets"]) == 52506
    assert records["words"] == {str(u): page.hex() for u, page in pages.items()}
    assert records["end"] == {str(u): h for u, h in holdings.items()}
    assert all(holdings[u][0] == 3026 for u in graph if u not in LAB["CREW"])


def panel():
    raw = decompress((HERE / "records.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "f8a8a200ffbc086dcefc749eeb34789f0298d1723696126a13c010274c4483f0"
    )
    records = json.loads(raw)
    first, later, _ = TEST["local_reader"]()
    result = {}
    for label, lab in LAB["read"]("books.json.gz").items():
        row = records[label]
        reports = decode(bytes.fromhex(row["words"][str(N)]), first, later)
        audit(lab, row, records["pairs"], reports)
        result[label] = reports
    assert result["5/1"] == result["6/-1"]
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required.")
    for mount, reports in panel().items():
        print(mount, "N", N, "transitions", len(reports))
        print("By new receipts", sorted(Counter(v[-2] for v in reports).items()))
        print("By new entries", sorted(Counter(v[-1] for v in reports).items()))
