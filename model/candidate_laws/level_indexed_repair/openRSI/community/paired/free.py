"""Read unweighted free releases from the joined books and X's own receipt word."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


THREE = Path(__file__).resolve().parents[3] / "experiments/tidal_shape/reply_area/three"
F = run_path(str(THREE / "future.py"))
P, R = F["P"], F["R"]
DIGEST = {
    "books": "4645899efee68908c465c866411e183e7ccc843b5b8af90556201440b6e9986d",
    "moved": "a96061ef134f5a532f3be2b885b0c726b150ddbc4e02f70113bb380580bae19e",
    "phase": "2684cd307d3754a4eb702e4ed20ab0196f7f7b282ae3f66c765a8ac86854a279",
    "busy": "3947b167e4e53234be2b27c4e19352ebdf12a9fa45e3c0f219371b66da6eb23f",
    "balance": "0b6c19defe7f3cb10884a354e14a14c2b5ac44c1d9a919b263484d8b884594ae",
    "pair": "9362f3f86868226d9d92a840fe9ade9d6760f358914fad5410bab93682fa840d",
}


def read(name):
    raw = (THREE / (name + ".json.gz")).read_bytes()
    assert sha256(raw).hexdigest() == DIGEST[name]
    return json.loads(decompress(raw))


def window(row, inlet, n):
    """Use the serially replayable suffix after the registered 512 arrivals."""
    d, slots = R["contacts"](row, inlet)
    tapes = [bytes.fromhex(x) for x in row["words"]]
    it, last = R["cleared_prefix"](tapes, (d, slots), inlet, row.get("phase", 0))
    cuts, local, transfers = [], [], Counter()
    assert not any(
        v < 12 and d[v][last[v]] == u
        for u, v in enumerate(d[i][last[i]] for i in range(12))
    )
    for _ in range(n):
        cuts.append(tuple(last))
        i, v = 12, inlet
        while v < 12:
            z = next(it[v])
            assert z == slots[v][i]
            expected = (last[v] + 1) % 3
            last[v] = next(it[v])
            assert last[v] == expected
            if v == 0:
                local.append(int(i == 1))
            transfers[v, d[v][last[v]]] += 1
            i, v = v, d[v][last[v]]
    assert len(set(cuts)) == n and cuts[0] == tuple(last)
    u, e, r = transfers[6, 7], transfers[6, len(d)], transfers[7, 6]
    if inlet in (7, 1):
        assert (u, e, r) == ((1831, 1831, 4647) if inlet == 7 else (27, 27, 9))
    return cuts, [[v if v < 12 else -1 for v in r] for r in d[:12]], local


def balances(d, cuts):
    pays = Counter(d[6][s[6]] for s in cuts)

    def contrast(v):
        return pays[v] - sum(d[6][s[6]] == -1 and d[v][s[v]] != 6 for s in cuts)

    biased = [P["features"](d, P["table"](cuts, c), c)[3] for c in (0, 3)]
    return (
        pays[7],
        pays[-1],
        pays[3],
        contrast(7),
        contrast(3),
        3 * pays[7] - 2 * pays[-1],
        *biased,
    )


def switches(d, cuts):
    """Check all allowed switches directly at predicted entrance differences."""
    n = len(cuts)
    assert n == 12110 and (47 * 6958 - 56) % n == 0
    power = {-1: 0, 7: 1, 6: 3, 3: 8, 1: 6958, 0: 8764, 2: 7216, 8: 3367, 9: 10093}
    for c in (7, 6, 3, 1, 0, 8):
        assert (3 * power[c] - sum(power[v] for v in d[c])) % n == 0
    counts = Counter()
    for k, s in enumerate(cuts):
        for c in (7, 6, 3, 1, 0, 8):
            for e in (-1, 1):
                q = (s[c] + e) % 3
                w = d[c][q]
                if w != -1 and d[w][s[w]] == c:
                    continue
                v = d[c][s[c]] if e < 0 else w
                j = (k + e * (power[c] - power[v])) % n
                assert cuts[j] == s[:c] + (q,) + s[c + 1 :]
                counts[c] += 1
    assert sum(counts.values()) == 102576
    return counts


def from_x(row):
    """X's pairs 501 through 983 and the actual next receipt. Ignore cut labels."""
    x = bytes.fromhex(row["words"][0])[1000:1967]
    assert len(x) == 967
    if not all((z >= 3) == (k % 2 == 0) for k, z in enumerate(x)):
        return None
    assert all(
        (z >= 3) == (i % 2 == 0)
        for i, z in enumerate(bytes.fromhex(row["words"][0])[:1000])
    )
    peers = row["incoming"][0]
    a, b, y = [3 + peers.index(row["sites"][j]) for j in (1, 2, 3)]
    receipts = x[::2]
    assert Counter(receipts[:-1]) == {a: 342, b: 69, y: 72}
    assert receipts[0] == receipts[-1]
    assert Counter(x[1::2]) == {0: 161, 1: 161, 2: 161}
    return sum(p != a and q != a for p, q in zip(receipts, receipts[1:]))


def controls():
    busy = read("busy")

    def key(r):
        return (r["level"], r["priority"], r["depth"])

    template = {key(r): r for r in busy}
    counts = Counter()
    for case in busy + read("balance") + [read("pair")]:
        r = template[key(case)] | case
        direct = from_x(r)
        tapes = [bytes.fromhex(v) for v in r["words"]]
        separated = F["separated"](tapes, *R["contacts"](r, 1), require_root=False)
        assert separated == (direct is not None)
        if separated:
            assert 28 <= direct <= 34
        counts[separated] += 1
    assert counts == {True: 73, False: 72}
    print("Additional controls, eleven-book serial replay", counts)


def main():
    long = [r for r in read("books") if r["kind"] == "long"]
    moved = read("moved") + read("phase")
    assert len(long) == 4 and len(moved) == 60
    for row in long:
        cuts, d, _ = window(row, 7, 12110)
        # Before every entrance, 6's door preceding its outlet depends
        # on the placement. Its change is visible three entrances later.
        assert d[6][d[6].index(-1) - 1] == {2: 7, 202: 3}[row["level"]]
        assert balances(d, cuts) == (3662, 5493, 2955, 0, 0, 0, 0, 0)
        for c in (0, 3):
            result, _ = R["measure"](cuts, d, c)
            assert result == (
                {0: (7042, 7398, 7482), 3: (7185, 7237, 7482)}[c],
                R["EXPECTED"][c],
                1974,
            )
        print("7", row["level"], row["priority"], balances(d, cuts), switches(d, cuts))
    signal, both = Counter(), Counter()
    for row in moved:
        cuts, d, bits = window(row, 1, 865)
        assert len(bits) == 483
        h = from_x(row)
        assert h == sum(
            u == v == 0 for u, v in zip(bits, bits[1:] + bits[:1], strict=True)
        )
        signal[h] += 1
        u, e, t, c7, c3, D, x, y = balances(d, cuts)
        assert x and y and c3 and D
        both[c7 == 0] += 1
        if "phase" not in row:
            assert (u, e, c7, c3, D) == {
                2: (259, 387, -6, 21, 3),
                202: (259, 399, 0, -12, -21),
            }[row["level"]]
            print("1", row["level"], row["priority"], balances(d, cuts), h)
    assert signal == {28: 20, 30: 8, 32: 8, 33: 10, 34: 14}
    assert both == {True: 22, False: 38}
    print("Moved and phase controls, double returns", signal)
    controls()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
