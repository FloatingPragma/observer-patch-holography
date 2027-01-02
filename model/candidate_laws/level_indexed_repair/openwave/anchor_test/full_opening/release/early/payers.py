"""A passive reading on the two senders' free histories before payments to W."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

E = run_path(str(Path(__file__).resolve().with_name("read.py")))
BIDS = E["BIDS"]
LABEL = {b: "".join(map(str, row)) for b, row in E["LABELS"].items()}
W = E["W"]
SENDERS = (22, 28)
ONE = {"IIRIRRI", "IRIRIRR", "RIIRIRR", "RRIIRIR"}
# Words at receipts 25 through 30, and the simpler last-contact check.
TABLE = {
    "000": ("000111", "110000"),
    "010": ("001111", "111000"),
    "011": ("000101", "110000"),
    "100": ("110100", "001000"),
    "110": ("110111", "001010"),
    "111": ("110101", "001000"),
}


def decoder():
    lookup = {}
    for row, (word, simple) in TABLE.items():
        assert E["R"]["period"](simple) == 6
        for j in range(6):
            # Last six bits, ending on the j-th position (zero based).
            token = word[j + 1 :] + word[: j + 1]
            assert token not in lookup
            lookup[token] = row, j
    assert len(lookup) == 36 > 2**5
    return lookup


def histories(pages, doors, slots):
    # Match the directed ordinal. Only the seven signs BEFORE the issue
    # are used. The book begins at release. Discard the sender's identity.
    send = {}
    for u in SENDERS:
        sends = []
        prior = ""
        for op in bytes.fromhex(pages[u]):
            if op < 251 and doors[u][op - 248] == W:
                sends.append(prior)
            prior = (prior + ("I" if op < 251 else "R"))[-7:]
        send[u] = sends
    used = Counter()
    stream = []
    for op in bytes.fromhex(pages[W]):
        if op >= 251:
            u = slots[W][op - 251]
            stream.append(send[u][used[u]])
            used[u] += 1
    assert all(used[u] == len(send[u]) for u in SENDERS)
    return stream


def encode(stream):
    return "".join(str(int(x in ONE)) for x in stream)


def lower(samples):
    # Use all twelve arms. Multiple tokens for a single target are allowed.
    histories = {b: [x[-6:] for x in s[19:30]] for b, s in samples.items()}
    symbols = sorted({x for v in histories.values() for x in v})
    assert len(symbols) == 9 and all(len(s) == 6 for s in symbols)
    for assignment in product((0, 1), repeat=len(symbols)):
        labels = dict(zip(symbols, assignment, strict=True))
        answers = {}
        for b in BIDS:
            bits = tuple(labels[x] for x in histories[b])
            for j in range(6):
                answers.setdefault(bits[j : j + 6], set()).add((LABEL[b], j))
        assert any(len(outcomes) > 1 for outcomes in answers.values())


def same_history(archive, doors, slots, f, n):
    snapshots = {}
    for bid in (14, 29):
        setup, pages = archive[f, bid, n]
        assert all(not segment[u] for segment in setup for u in (22, 28, W))
        snapshots[bid] = E["C"]["decode"](pages, doors, slots)
    (a, r), (b, s) = snapshots.values()
    assert a[W] == b[W] and a[28] == b[28]
    assert len(a[28]) == 3 * n
    assert next(j for j, (x, y) in enumerate(zip(a[22], b[22])) if x != y) == 28 + f
    assert set(r[22][14][0]) == {13, 21} and s[22][14][0] == (21,)
    for w, receipts in snapshots.values():
        _, _, index = receipts[22][14]
        # The issue that closes the group goes to W, its tenth receipt.
        j = index
        while not w[22][j][0]:
            j += 1
        assert w[22][j] == (True, W) and w[22][:j].count((True, W)) == 4
        z = receipts[W][9][2]
        assert w[W][z] == (False, 22) and w[W][:z].count((False, 22)) == 4


def free_table(archive, doors, orders, lookup):
    streams = {}
    full_w = {}
    boundary_failures = set()
    for f, n, b in product(range(2), (96, 102), BIDS):
        _, pages = archive[f, b, n]
        stream = histories(pages, doors, orders[f])
        assert len(stream) == n
        assert full_w.setdefault((f, n), pages[W]) == pages[W]
        expected, short = TABLE[LABEL[b]]
        bits = encode(stream)
        assert all(len(s) == 7 for s in stream[17 : n - 11])
        word = expected * (n // 6)
        assert bits[17 : n - 11] == word[17 : n - 11]
        for t in (17, n - 10):
            if bits[t - 1] != word[t - 1]:
                boundary_failures.add((f, n, t))
        assert "".join(str(int(s[-1] == "I")) for s in stream[24:42]) == short * 3
        for t in range(25, 43):
            assert lookup[bits[t - 6 : t]] == (LABEL[b], (t - 25) % 6)
        streams[f, n, b] = stream
    for f, n in product(range(2), (96, 102)):
        same_history(archive, doors, orders[f], f, n)
        assert (f, n, 17) in boundary_failures and (f, n, n - 10) in boundary_failures
    lower({b: streams[0, 96, b] for b in BIDS})
    return streams


def compare(pages, cut, t, prior, doors, slots, lookup):
    # Compare each sender's past on the untouched and intervention copies.
    assert cut == 2 * t - 1
    assert histories(pages, doors, slots)[:t] == prior[:t]
    ident = lookup[encode(prior[t - 6 : t])]
    company = E["bits"](bytes.fromhex(pages[W])[cut:])
    assert len(company) == 5
    return ident, company


def response(streams, doors, orders, lookup):
    result = {}
    counts = Counter()
    for path, digest in (
        ("books.json.gz", E["EARLY"]),
        ("../whole/books.json.gz", E["OLD"]["DIGEST"]),
    ):
        for f, n, b, t, d, cut, _, pages in E["rows"](path, digest):
            if d != 3:
                continue
            key, bits = compare(
                pages, cut, t, streams[f, n, b], doors, orders[f], lookup
            )
            assert result.setdefault(key, bits) == bits
            counts[f, n, b, t] += 1
    assert counts == {k: 1 for k in product(range(2), (96, 102), BIDS, range(25, 43))}
    # All 36 positions differ on the menu of six possible later grants.
    assert (
        len({tuple(result[row, (j + d) % 6] for d in range(6)) for row, j in result})
        == 36
    )
    assert tuple("".join(map(str, result[row, 5])) for row in ("111", "100")) == (
        "11001",
        "11000",
    )
    for row in sorted(TABLE):
        print(
            row, TABLE[row][0], *("".join(map(str, result[row, j])) for j in range(6))
        )
    print("Equal releases", counts.total(), "distinct profiles", len(result))
    return result


def matched(doors, orders, lookup, result):
    groups = {}
    for f, pair, b, t, d, cut, _, pages in E["rows"]("matched.json.gz", E["MATCH"]):
        assert d == (3 if t else 0)
        sample = groups.setdefault((f, tuple(pair), b), {})
        assert t not in sample
        sample[t] = cut, pages
    totals = Counter()
    for (f, pair, b), trials in groups.items():
        _, free = trials.pop(0)
        prior = histories(free, doors, orders[f])
        t0 = len(prior) - 71
        assert sorted(trials) == list(range(t0, t0 + 6))
        totals[f, b, t0] += 1
        for t, (cut, pages) in trials.items():
            key, bits = compare(pages, cut, t, prior, doors, orders[f], lookup)
            assert key == (LABEL[b], (t - 25) % 6) and result[key] == bits
    assert totals == {k: 1 for k in product(range(2), E["REPS"], range(25, 31))}
    print("Matched starts", totals.total(), "checked responses", totals.total() * 6)


def check():
    doors, slots, _, _ = E["B"]["opening"]()
    orders = (slots, [row[::-1] for row in slots])
    lookup = decoder()
    streams = free_table(E["C"]["archive"](), doors, orders, lookup)
    result = response(streams, doors, orders, lookup)
    matched(doors, orders, lookup, result)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
