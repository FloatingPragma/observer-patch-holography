"""Read two endpoints, two adjacent roots and the B bridge. No service simulation."""

from array import array
from collections import Counter
from gzip import open as gzip_open
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parent / "switch" / "aperture"
# Compressed SHA-256 pins permit skipping the feeder and deeper branches.
FILES = (
    (
        "tour1.gz",
        "838c425bf64fdd3bfc54d777afcde2b434fa2971a002b511e55cd0b6dd0d6d83",
        309894,
    ),
    (
        "tour2.gz",
        "2806cb427671a6ebad783116b829e73d2bcdcf52b23d5e1e93aea57e8583033d",
        302496,
    ),
)
# Eleven-bit classifier from the parent lists, before reading the books.
# This set means first layout at A and second at C.
FIRST_AT_A = set(
    b"""
00100101001 00101001001 00101001010 01001001010
01001010010 01010010010 01010010100 10010010100
10010100100 10010100101 10100100101 10100101001
""".split()
)
# Rows are return and no return. Columns are B, selected door, exterior.
EXPECTED = {
    (0, 3): ((32655, 52941, 0), (52870, 85714, 85714)),
    (0, 5): ((38445, 62205, 0), (49396, 79924, 79924)),
    (1, 3): ((37392, 60504, 0), (48298, 78151, 78151)),
    (1, 5): ((32007, 51888, 0), (51529, 83536, 83536)),
}


def read(path, expected):
    h = sha256()
    with path.open("rb") as inp:
        for chunk in iter(lambda: inp.read(65536), b""):
            h.update(chunk)
    assert h.hexdigest() == expected
    pages = {}
    with gzip_open(path, "rb") as src:
        meta = json.loads(src.readline(8192))
        assert meta["funds"] == 17200000
        addr = src.tell()
        for i, (site, n) in enumerate(zip(meta["sites"], meta["lengths"], strict=True)):
            if site in (3, 0, 5, 10, 14):
                assert 0 < n <= 1100000 and n % 2 == 0
                src.seek(addr)
                book = src.read(n)
                assert len(book) == n
                incoming = book[::2]
                issues = book[1::2]
                assert set(incoming) <= {3, 4, 5}
                assert issues == (issues[:3] * (len(issues) // 3 + 1))[: len(issues)]
                assert set(issues[:3]) == {0, 1, 2}
                pages[site] = (incoming, issues, meta["inlets"][i], meta["doors"][i])
            addr += n
    return pages


def positions(book, parent):
    """Position of the next parent receipt after each number of parent sends."""
    incoming, _, inlets, _ = book
    tag = 3 + inlets.index(parent)
    return array("I", (i for i, x in enumerate(incoming) if x == tag))


def offset(book, dest):
    # Among the first k issues a door occurs (k+offset)//3 times.
    _, issues, _, doors = book
    return 2 - issues[:3].index(doors.index(dest))


# Same entrance in both records. Last 31 marks and ten answers agree.
COMMON_31 = b"0000010000010000000010000010000"
COMMON_10 = b"0101001010"


def endpoint(layout, w, books, cuts):
    root, selected = (10, 8) if w == 3 else (14, 76)
    receipts, issues, inlets, doors = books[w]
    to_root = doors.index(root)
    via = 3 + inlets.index(root)
    marks = receipts.translate(bytes(49 if x == via else 48 for x in range(256)))
    gap = offset(books[w], root)
    pulses = marks[3 - gap :: 3]  # actual next receipt after each issue to the root
    starts = positions(books[root], w)
    back = books[root][3].index(w)
    root_issues = books[root][1]
    use_first_set = (layout, w) in {(0, 3), (1, 5)}
    totals = Counter()
    last_only = set()
    words = set()
    histories = set()
    control = None
    delivered = set()
    for entrance, k in enumerate(cuts, 8193):
        assert k >= 33
        raw = marks[k - 32 : k]
        # Two predictions made from receipt marks before consulting the answer key.
        predicted = b"1" in raw[-2:]
        anchor = raw.rindex(b"1") % 3
        word = raw[anchor::3] + (b"0" if anchor == 2 else b"")
        assert len(word) == 11 and (word in FIRST_AT_A) == use_first_set
        # Separately count actual issued doors. A final unmatched payment
        # contributes a loss only under the cleared-cut convention.
        sent = (k + gap) // 3
        pending = issues[k - 1] == to_root
        done = sent - int(pending)
        assert done >= 11 and (anchor == 2) == pending
        observed = pulses[done - 11 : done]
        assert len(observed) == 11 and (observed in FIRST_AT_A) == use_first_set
        previous = marks[k - 33 : k]
        assert previous[previous.rindex(b"1") % 3 :: 3] == observed
        assert word == (observed[1:] + b"0" if pending else observed)
        if entrance == (11422 if w == 3 else 10845):
            extra = b"0" if use_first_set else b"1"
            assert raw == extra + COMMON_31 and word == observed == extra + COMMON_10
            assert k == ((15330, 15705)[layout] if w == 3 else 2177)
            if w == 5:
                assert inlets[receipts[k - 32] - 3] == (14, 0)[layout]
            control = (k, receipts[k - 31 : k], issues[k - 31 : k])
        delivered.add(observed)
        # At a cleared cut the root has processed these sends and all
        # resulting child excursions. Its next receipt comes from W.
        assert starts[sent] > 0
        actual = root_issues[starts[sent] - 1] == back
        assert predicted == actual
        totals[actual, doors[issues[k - 1]]] += 1
        last_only.add((raw[-1], actual))
        words.add(word)
        histories.add(raw)
    rows = tuple(
        tuple(totals[m, d] for d in (0, selected, root)) for m in (True, False)
    )
    assert (
        rows == EXPECTED[layout, w]
        and (ord("0"), False) in last_only
        and (ord("0"), True) in last_only
    )
    assert words == delivered and len(words) == (12 if use_first_set else 29)
    assert len(histories) == (31 if use_first_set else 75)
    print(
        f"Opening {layout + 1}, site {w}, {len(cuts)} cuts. Counts {rows}. "
        f"{len(words)} answer words and {len(histories)} mark histories."
    )
    assert control is not None
    return words, histories, control


def check(layout):
    name, digest, n = FILES[layout]
    books = read(ARCHIVE / name, digest)
    for src, dst in ((3, 0), (0, 5), (3, 10), (5, 14)):
        for x, y in ((src, dst), (dst, src)):
            assert books[x][1].count(books[x][3].index(y)) == books[y][0].count(
                3 + books[y][2].index(x)
            )
    a = positions(books[3], 8)[8192 : 8192 + n]
    assert len(a) == n
    ab = positions(books[0], 3)
    bc = positions(books[5], 0)
    x, y = offset(books[3], 0), offset(books[0], 5)
    c = array("I", (bc[(ab[(k + x) // 3] + y) // 3] for k in a))
    return endpoint(layout, 3, books, a), endpoint(layout, 5, books, c)


def main():
    first, second = check(0), check(1)
    for side, x, y in zip("AC", first, second, strict=True):
        for q, r, shared in zip(x[:2], y[:2], (COMMON_10, COMMON_31), strict=True):
            assert q.isdisjoint(r)
            assert {u[1:] for u in q} & {v[1:] for v in r} == {shared}
        if side == "C":
            assert x[2] == y[2]
    print("Same-entrance controls pass at 11422 and 10845.")
    print("At C the receipt count and last 31 receipt-issue pairs agree.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
