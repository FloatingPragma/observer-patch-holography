"""How many previous operation codes does a positive local clock need?"""
from collections import Counter
from hashlib import sha256
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
NBOOK = (HERE.parents[4] / "particle_identification/joint/field_probe_x"
         / "reversible_command/continuation/lattice/same_clock")
SOURCES = (
    ("records", 144, "44c928fd03153ae1a1d2efbc3e79943f56324c39409c6078c7a3d3cef283c719"),
    ("later", 2305, "acfd1a63fc215c22225a95987473d9c1b24397bea46020800105cfe09e36dbdf"),
)
LAB = run_path(str(HERE / "intake.py"))
R = LAB["RELAY"]
Y, Z = LAB["Y"], LAB["Z"]
U, V = R["U"], R["V"]


def read(path, digest):
    raw = gzip.decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def coefficients(word):
    """Through this operation, date = a*t + b*p + k in units of one issue."""
    a = b = k = 0
    dates = [(a, b, k)]
    for op in word:
        assert 0 <= op < 6
        if op < 3:
            k += 1
            assert k <= 7
        else:
            if k:
                b += 1
            else:
                a += 1
            k = 0
        dates.append((a, b, k))
    return dates


def difference(x, y):
    return tuple(a-b for a, b in zip(x, y, strict=True))


def tour(name, length, word):
    dates = coefficients(word)
    ends = [i for i, op in enumerate(word, 1) if op >= 3]
    assert len(ends) == 1 + 14*length
    cuts = ends[::14]
    assert max(k for _, _, k in dates) == 7
    sizes = []
    for i, j in zip(cuts, cuts[1:]):
        assert difference(dates[j], dates[i]) == (0, 14, 0)
        sizes.append(j-i)
    if name == "rotation":
        return
    if name == "records":
        short = word[cuts[3]:cuts[4]]
        long = word[cuts[57]:cuts[58]]
        assert long == bytes((0, 1, 2)) + short
        assert (min(sizes), max(sizes)) == (47, 55)
        # Proposed ordering control on the local word only.
        i = ends[960]  # lifetime credit 962
        assert word[i-1:i+2] == bytes((4, 2, 5))
        changed = word[:i] + bytes((5, 2)) + word[i+2:]
        check_dates = coefficients(changed)
        assert [j for j, op in enumerate(changed, 1) if op >= 3][::14] == cuts
        assert difference(check_dates[cuts[69]], check_dates[cuts[68]]) == (1, 13, 0)
        assert all(check_dates[j] == (a+1, b-1, k)
                   for j in cuts[69:] for a, b, k in (dates[j],))
        return
    assert (min(sizes), max(sizes)) == (47, 56)
    # Include the true past before each window. Never reset the code reader.
    delta = Counter()
    for sign, windows in ((1, (331, 632, 917)), (-1, (1399, 1854, 2268))):
        for window in windows:
            i, j = cuts[window-1:window+1]
            assert i >= 6
            for k in range(i, j):
                delta[word[k-6:k+1]] += sign
    assert delta == Counter(bytes(map(int, s)) for s in ("0120120", "1201201", "2012012"))


def neighbour(row):
    """Read four W endpoints from W’s own words, then enclose them from N."""
    n, w = 33358336, 32670721
    assert row["offsets"][str(n)] == [2, 1] and row["offsets"][str(w)] == [3, 1]
    words = {x: bytes.fromhex(row["words"][str(x)]) for x in (n, w)}
    # W's next two operations, and the 236 preceding codes at their start.
    short, long = 61560, 62412
    book = words[w]
    assert book[short-236:short+2] == book[long-236:long+2]
    assert book[short:short+2] == bytes((0, 5))
    assert book[short-237] != book[long-237]

    # Pair the two physical doors by directed ordinal from the start of
    # the registered tour. Operation positions are one-based in these words.
    positions = {}
    for x, word in words.items():
        for op in (2, 3) if x == n else (0, 5):
            positions[x, op] = [i for i, value in enumerate(word, 1) if value == op]
    assert len(positions[n, 2]) == len(positions[w, 5])
    assert len(positions[w, 0]) == len(positions[n, 3])
    dates = coefficients(words[n])
    for start, receipt, issue, k, c0, c1, c2, c3 in (
        (short, 26275, 11763, 26274, 30323, 30324, 30324, 30325),
        (long, 26647, 11923, 26646, 30756, 30757, 30759, 30760),
    ):
        assert 1 + book[:start].count(5) == receipt
        assert positions[w, 5][k-1:k+1] == [start, start+2]
        first, second = positions[w, 0][issue-1:issue+1]
        assert first == start+1 and second > start+2
        out1, out2 = positions[n, 2][k-1:k+1]
        back1, back2 = positions[n, 3][issue-1:issue+1]
        assert dates[out1] == (1, c0-2, 1 if start == short else 7)
        assert dates[back1] == (1, c1-2, 0)
        assert dates[out2] == (1, c2-2, 3 if start == short else 1)
        assert dates[back2] == (1, c3-2, 0)


def constraints(books, sources):
    """Project every paid path ending on the pair to its affine inequality."""
    _, sent = LAB["LEDGER"](books)
    inward = {target: issue for issue, target in sent.items()}
    times = {x: coefficients(books[x]) for x in sources}
    result = []
    for src, dst in (sources, sources[::-1]):
        known = {}

        def past(x, i):
            if x == src or not i:
                return i
            if (x, i) not in known:
                previous = past(x, i-1)
                if (x, i) in inward:
                    previous = max(previous, past(*inward[x, i]))
                known[x, i] = previous
            return known[x, i]

        terms = set()
        last = 0
        for j in range(1, len(books[dst])+1):
            i = past(dst, j)
            if i > last:
                terms.add(difference(times[src][i], times[dst][j]))
                last = i
        result.append(terms)
    return result


def check():
    for name, length, digest in SOURCES:
        data = read(NBOOK / (name + ".json.gz"), digest)
        for mounting in ("5/1", "6/-1"):
            tour(name, length, bytes.fromhex(data[mounting]["words"]["33358336"]))
            if name == "later":
                neighbour(data[mounting])

    rotation = read(NBOOK / "rotation.json.gz",
                    "13700657fad8de85bb30dd58e2d670df08b5be4bffbde4b746c906c5b2ec40eb")
    for arm in ("original", "forward", "reverse"):
        for mounting in ("5/1", "6/-1"):
            tour("rotation", 532, bytes.fromhex(rotation[arm][mounting]["words"]["33358336"]))

    new = read(LAB["FILE"], "6c8999447763dc1e135af6a70a85050dede608df1de891cf4b57110c2bc26f7e")
    assert [q for q, row in new] == list(LAB["OFFSET"])
    for q, row in new:
        books, marks = R["decode"](row)
        assert constraints(books, (Y, Z)) == [
            {(2, -1, 1), (3, -1, 1)},
            {(-1, 0, 1), (-2, 0, 1), (-3, 0, 2), (-2, 0, 2), (-1, -2, 2)},
        ]
        for x in (Y, Z):
            dates = coefficients(books[x])
            assert all(difference(dates[i], dates[i-24]) == (4, 8, 0) for i in range(25, 145))
        if q == 19:
            z, y = marks
            assert (y[55], z[60], z[61], y[67]) == (55, 63, 64, 67)
        if q == 28:
            _, tickets = LAB["LEDGER"](books)
            total = Counter()
            for x, i, y, j, w in ((U, 4, V, 1, 6), (U, 28, V, 25, 1), (V, 6, U, 6, 7)):
                assert tickets[x, i] == (y, j)
                for h, k, sign in ((x, i, w), (y, j, -w)):
                    for a, cost in enumerate((1, *coefficients(books[h])[k])):
                        total[h, a] += cost*sign
            assert [total[h, a] for h in (U, V) for a in range(4)] == [0, 5, 0, 7, 0, 2, 0, 7]
    old = {tuple(k): R["decode"](row)[0] for k, row in read(R["FILE"], R["DIGEST"])}
    lower, upper = constraints(old[5, True], (Y, Z))
    assert (3, -1, 1) in lower and (-2, 1, 1) in upper
    return 2 * sum(size for _, size, _ in SOURCES) + 6 * 532


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check(), "N intervals. Minimum prior-code memory: 7.")
