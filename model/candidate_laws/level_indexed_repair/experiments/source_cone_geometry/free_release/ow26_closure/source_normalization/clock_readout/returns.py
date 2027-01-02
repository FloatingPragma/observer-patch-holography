"""Identify the three inputs at W before inspecting the cashier purchases."""

from hashlib import sha256
from itertools import combinations
from pathlib import Path
from runpy import run_path
from gzip import decompress

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
W = R["W"]
DIGEST = "e08d67d7a247eb54a308424480d972b65eed2e540e0d8b5e630c40cce17120af"
COUNTS = (7, 9, 34, 47, 51)
PAYERS = (1, 4, 9, 20, 32, 57)


def select(items, indices):
    return tuple(items[i - 1] for i in indices)


def signatures(paths):
    arrivals = [tuple(u for u, v in path if v == W) for path in paths]
    counts = tuple(map(len, arrivals))
    payers = sum(arrivals, ())
    return counts, payers


def forecast():
    # The earlier calibration enumerates placements and starting doors.
    # A complete turn at the donor has the same door as no previous issue.
    chart = R["calibration"]()
    calls = [{}, {}]
    for filled, advance, _, _, _ in R["build"]().values():
        x, hand, _, _ = R["pulse"](chart, filled, advance)
        paths = [R["admission"](chart, x, hand, W) for _ in range(52)]
        for lookup, seq, positions in zip(
            calls, signatures(paths), (COUNTS, PAYERS), strict=True
        ):
            assert lookup.setdefault(select(seq, positions), filled) == filled
    return calls


def window_tests(counts, payers, books):
    pairs = list(combinations(counts, 2))
    steps = [(x, y) for x, y in pairs if len(x[0] ^ y[0]) == 1]
    assert len(steps) == 45

    def test(rows, steps, end, witness):
        full = (1 << len(steps)) - 1
        seen = 0
        masks = []
        for col in range(end):
            item = sum(
                1 << k for k, (a, b) in enumerate(steps) if rows[a][col] != rows[b][col]
            )
            assert seen != full
            seen |= item
            masks.append(item)
        assert seen == full
        if witness:

            def covers(options):
                union = 0
                for h in options:
                    union |= h
                return union == full

            assert covers(select(masks, witness))
            # Repeated columns distinguish the same pairs.
            assert not any(map(covers, combinations(set(masks), len(witness) - 1)))

    work = [(a, b) for a, b in pairs if len(a[0]) != len(b[0])]
    source = [(a, b) for a, b in pairs if a[0] != b[0]]
    for edges in (steps, work):
        test(counts, edges, 32, (12, 22, 32))
        test(payers, edges, 49, (1, 32, 49))
    test(counts, source, 51, COUNTS)
    test(books, source, 51, None)
    test(payers, source, 57, PAYERS)
    for i, j in combinations(range(53), 2):
        assert any(sum(counts[x][i:j]) == sum(counts[y][i:j]) for x, y in steps)
    assert all(
        len(
            {
                (sum(t[12:22]), sum(t[13:32]))
                for (subset, _), t in counts.items()
                if len(subset) == m
            }
        )
        == 1
        for m in range(4)
    )
    assert len({(sum(t[12:22]), sum(t[13:32])) for t in counts.values()}) == 4


def earlier(records):
    # Include every possible reporter that made an entry. Others have no updates.
    project = run_path(str(HERE / "reports.py"))["project"]
    a, b = records
    peers = {int(k) for stream in records for tape, _ in stream for k in tape} - {W}
    changes = {}
    for u in peers:
        left, right = (project(t, W, u) for t in (a, b))
        assert len(left) == len(right) == 10
        if left != right:
            changes[u] = (left, right)
    assert len(peers) == 65
    assert changes == {7: ([2, 2] + [5] * 8, [1, 1] + [4] * 8)}


def check():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    by_count, by_payer = forecast()
    assert (
        sha256(decompress((HERE / "later.json.gz").read_bytes())).hexdigest() == DIGEST
    )
    load = R["load"]
    panel = load(HERE.parent / "books.json.gz")
    old = load(HERE / "sealed.json.gz")
    more = load(HERE / "later.json.gz")
    assert old["cases"].keys() == more["cases"].keys() == panel["cases"].keys()
    assert not old["roster"].keys() & more["roster"].keys()
    roster = old["roster"] | more["roster"]
    chart = R["calibration"]()
    counts, payers, books, early = {}, {}, {}, {}
    legs = 0
    for label, row in old["cases"].items():
        shots = row["shots"] + more["cases"][label]
        assert len(shots) == 52
        words = tuple(R["measured"](s["close"], W, roster) for s in shots)
        n = tuple(sum(v % 8 >= 3 for v in seq) for seq in words)
        arrivals = tuple(
            roster[str(W)]["incoming"][v % 8 - 3]
            for seq in words
            for v in seq
            if v % 8 >= 3
        )
        assert sum(n) == len(arrivals) == 59 and sum(n[:21]) == 16
        filled = by_count[select(n, COUNTS)]
        assert by_payer[select(arrivals, PAYERS)] == filled
        assert (
            select(n, (12, 22, 32))
            == ((0, 0, 1), (2, 0, 1), (2, 0, 3), (2, 1, 3))[len(filled)]
        )
        # Now open the separate local bids and later exterior job bills.
        src = panel["cases"][label]
        assert {u for u, bid in src["source"] if len(bid) == 1} == filled
        assert R["price"](src["adaptive"], panel["roster"]) == 6 - len(filled)
        d = len(bytes.fromhex(src["formation"].get("2", "")))
        key = frozenset(filled), d
        assert key not in counts
        counts[key], payers[key], books[key] = n, arrivals, words
        loaded, hand, _, _ = R["pulse"](chart, filled, d % 3)
        for shot, expected in zip(shots, n, strict=True):
            path = R["admission"](chart, loaded, hand, W)
            assert R["verify_path"](path, shot, roster) == expected
            legs += len(path)
        if d == 1 and set(R["ABC"][1:]) <= filled:
            early[len(filled)] = [
                (src[q], panel["roster"]) for q in ("formation", "pulse")
            ]
            early[len(filled)].extend((s["books"], roster) for s in shots[:17])
    assert len(counts) == 15 and len({s for s, _ in counts}) == 8
    window_tests(counts, payers, books)
    earlier((early[2], early[3]))
    a, b = [(frozenset(R["ABC"][i:]), 1) for i in (1, 0)]
    assert books[a][:21] == books[b][:21] and counts[a][21] == 0 and counts[b][21] == 1
    assert payers[a][:48] == payers[b][:48]
    assert [str(payers[k][48])[-6:] for k in (a, b)] == ["788151", "788049"]
    print("15 bills, 780 launches,", legs, "bilateral payments, 885 arrivals at W")
    print(
        "All 1,378 single windows miss an addition. Three counts read all four bills."
    )


if __name__ == "__main__":
    check()
