"""N reads only its own paid stream. Then compare against the controller and all tickets."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TEST = run_path(str(HERE.parent / "check.py"))
LAB, S = TEST["LAB"], TEST["S"]
N = TEST["N"]
SITES = "NWPZ"
BEGIN = (1, 2, 0, 0)
ADJUST = ("NNNNNNN", "NNNNWWW", "NWWWWWW")


def h(s):
    return sum((0, 2, 1)[k] for k in s[1:])


def reading(s):
    a, b = S["charge"](s)
    return a % 3, b


CUTS = {s for s in TEST["STATES"] if h(s) == 1}
BY_READING = {reading(s): s for s in CUTS}
assert len(CUTS) == len(BY_READING) == 9 and BEGIN in CUTS


def prefix(word, n):
    return word[
        : next(i + 1 for i, x in enumerate(word) if x >= 3 and (n := n - 1) == 0)
    ]


def table():
    """Exhaust every legal preceding tail, without assuming the order of launches."""
    graph = LAB["read"]("books.json.gz")["5/1"]["chart"][str(N)]
    doors = [
        tuple(side.index(v) + 3 * j for v in LAB["CREW"][1:])
        for j, side in enumerate(graph)
    ]
    follow = TEST["follow"]
    rows = []
    tails = defaultdict(set)
    for s, d, e in product(CUTS, SITES, SITES):
        grants = "".join(u + "NNNNNN" for u in (d, e, e))
        mid, first = follow(s, grants, *doors)
        target = BY_READING[reading(mid)]
        ((end, last),) = (
            (end, last)
            for correction in ADJUST
            for end, last in [follow(mid, correction, *doors)]
            if end == target
        )
        w = first + last
        assert 2 * sum(c >= 3 for c in w) == 28 + h(end) - h(s) == 28
        tails[end].add(w[len(prefix(w, 14)) :])
        rows.append((s, w, end))
    assert all(len(tails[s]) == 2 for s in CUTS)
    # The first W pays N before N issues. Its trailing issue is an allowed tail.
    initial, first = follow((0, 0, 0, 0), "W", *doors)
    assert initial == BEGIN and first[1:] in tails[BEGIN]
    short, seventh, receipts = (defaultdict(set) for _ in range(3))
    for s, w, end in rows:
        for tail in tails[s]:
            short[prefix(tail + w, 6)].add(end)
            seventh[prefix(tail + w, 7)].add(end)
            receipts[bytes(x for x in w if x >= 3)].add(end)
    assert any(len(v) > 1 for v in short.values())
    assert any(len(v) > 1 for v in receipts.values())
    assert len(seventh) == 240 and all(len(v) == 1 for v in seventh.values())
    return {word: next(iter(v)) for word, v in seventh.items()}


def decode(word, code):
    """Yield (report, entry count) by the seventh and fourteenth new receipts."""
    ticks, buffer = 0, bytearray()
    for c in word:
        buffer.append(c)
        if c < 3:
            continue
        ticks += 1
        if ticks == 1:
            buffer.clear()  # W commissioning receipt, N's lifetime credit two
        elif (ticks - 1) % 14 == 7:
            report = code[bytes(buffer)]
        elif (ticks - 1) % 14 == 0:
            yield report, len(buffer)
            buffer.clear()
    assert (ticks - 1) % 14 == 0


def audit(lab, record, pairs, answers, later, *, payment_count=180657, ledger=None):
    """Replay the full ledger without consulting the acquisition or its controller."""
    home = lab["preparation"]["start"]
    graph = {int(u): x for u, x in lab["chart"].items()}
    state = {key: row.copy() for key, row in home.items()}
    marks = {u: [0, 0] for u in graph}
    books = {u: bytearray() for u in graph}

    def ordinal(u, v, k, i, debit, credit):
        for site, index, tick in ((u, 0, debit), (v, 1, credit)):
            if site in marks:
                marks[site][index] += 1
                assert marks[site][index] == tick

    for op, ticket in lab["flight"]["preparation"]:
        if op == "turn":
            ordinal(*ticket)
    for ticket in lab["flight"]["tickets"][:7]:
        ordinal(*ticket)
    for op, ticket in lab["preparation"]["prep"]:
        if op == "turn":
            ordinal(*ticket)
    assert record["offsets"] == {str(u): a.copy() for u, a in marks.items()}
    # The longer tour stores both endpoint words and the digest of the
    # ticket list. Reconstruct each ticket independently of its donor labels.
    raw = {int(u): bytes.fromhex(w) for u, w in record["words"].items()}
    reconstructed = []

    def grant(letter):
        u = LAB["LOCAL"][letter]
        state[str(u)][0] += 1
        while u in LAB["CREW"]:
            k = raw[u][len(books[u])]
            assert k < 3
            v = graph[u][0][k]
            i = raw[v][len(books[v])]
            debit, credit = marks[u][0] + 1, marks[v][1] + 1
            reconstructed.append([u, v, k, i, debit, credit])
            assert state[str(u)] == [2, k]
            assert 0 <= k < 3 and graph[u][0][k] == v
            assert 3 <= i < 6 and graph[v][1][i - 3] == u
            ordinal(u, v, k, i, debit, credit)
            books[u].append(k)
            books[v].append(i)
            state[str(u)] = [1, (k + 1) % 3]
            state[str(v)][0] += 1
            u = v
        assert all(state[str(v)][0] == 1 for v in LAB["CREW"])

    grant("W")
    assert LAB["offsets"](state, home) == BEGIN and marks[N][1] == 2
    observations = []
    for pair, correction, (report, length) in zip(
        pairs, record["resets"], answers, strict=True
    ):
        start = mid = LAB["offsets"](state, home)
        initial = marks[N][1]
        for donor in pair + pair[1]:
            credit = marks[N][1]
            j = len(books[N])
            for letter in donor + "NNNNNN":
                grant(letter)
            prev = mid
            mid = later[mid][bytes(books[N][j:])]
            assert mid == LAB["offsets"](state, home)
            assert 2 * (marks[N][1] - credit) == 7 + h(mid) - h(prev)
        assert correction in ADJUST
        assert BY_READING[reading(mid)] == report
        for letter in correction:
            grant(letter)
        end = LAB["offsets"](state, home)
        assert end == report
        assert marks[N][1] - initial == 14
        d, e = pair
        observations.append((start, d, e, end, 14, length))
    assert LAB["offsets"](state, home) == BEGIN
    if "tickets" in record:
        assert reconstructed == record["tickets"]
    else:
        assert len(reconstructed) == payment_count
        assert (
            sha256(
                json.dumps(reconstructed, separators=(",", ":")).encode()
            ).hexdigest()
            == record["payments"]
        )
    assert record["words"] == {str(u): word.hex() for u, word in books.items()}
    assert state == record["end"]
    if ledger is not None:
        ledger.extend(reconstructed)
    return tuple(observations)


def panel():
    raw = decompress((HERE / "records.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "44c928fd03153ae1a1d2efbc3e79943f56324c39409c6078c7a3d3cef283c719"
    )
    data = json.loads(raw)
    _, later, _ = TEST["local_reader"]()
    code = table()
    out = {}
    for label, lab in LAB["read"]("books.json.gz").items():
        row = data[label]
        word = bytes.fromhex(row["words"][str(N)])
        answers = tuple(decode(word, code))
        reports = audit(lab, row, data["pairs"], answers, later)
        assert len(row["tickets"]) == 11289
        assert len(reports) == 144
        assert {r[:3] for r in reports} == set(product(CUTS, SITES, SITES))
        assert Counter(row["resets"]) == dict(zip(ADJUST, (30, 66, 48), strict=True))
        out[label] = reports
    assert out["5/1"] == out["6/-1"]
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required.")
    for mount, records in panel().items():
        print(
            mount, N, len(records), "transitions", Counter(row[-2] for row in records)
        )
