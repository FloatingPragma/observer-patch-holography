"""Transfer the optical buyer-count identity to the two enclosing payment intervals."""

from pathlib import Path
from runpy import run_path

STUDY = run_path(str(Path(__file__).with_name("priority.py")))
GRAPH = STUDY["BOOK"]
step = GRAPH["step"]
Y, Z = (-1, -1), (-2, -1)


def report(books, centre, ends):
    """Read only outward issues below each cut in the supplied comparison group."""
    _, incoming, _, _ = GRAPH["graph"](books)
    leaves = {step(centre, j) for j in range(3)}
    result = []
    for j in ends:
        past = GRAPH["closure"](incoming, (centre, j - 1))
        inward = outward = height = 0
        for x in leaves:
            back = next(i for i in range(3) if step(x, i) == centre)
            # Use the first known issue as calibration of a leaf's initial side.
            word = [(i, v) for i, v in enumerate(books[x]) if v < 3]
            first = word[0][1]
            assert all(v == (first + i) % 3 for i, (_, v) in enumerate(word))
            sends = [v for i, v in word if (x, i) in past]
            inward += sends.count(back)
            outward += len(sends) - sends.count(back)
            height += (0, 2, 1)[(first + len(sends) - back) % 3]
        credits = sum(op >= 3 for op in books[centre][:j])
        assert inward == credits
        result.append((credits, height, outward))
    assert len({2 * r - h - d for r, h, d in result}) == 1
    return tuple(zip(*result, strict=True))


def check():
    books = STUDY["baseline"]()
    _, _, issue, pay = GRAPH["graph"](books)
    links = {entry: pay[ticket] for ticket, entry in issue.items()}
    # Signed local operations are one-based in the description.
    for x, start, y, end in (
        (Z, 1, Y, 1),
        (Y, 7, Z, 7),
        (Y, 14, Z, 13),
        (Z, 19, Y, 20),
    ):
        assert links[x, start - 1] == (y, end - 1)
    rows = {}
    for x, ends in ((Y, (1, 7, 14, 20)), (Z, (1, 7, 13, 19))):
        _, sites, _, distance, _ = STUDY["LAB"]["panel"](202, 1, False)
        assert 2 * sites[x] + distance[sites[x]] % 2 == (65183 if x == Y else 65176)
        star = {u: books[u] for u in {x, *(step(x, i) for i in range(3))}}
        for subset in (star, books):
            rows[x, len(subset)] = report(subset, x, ends)
    assert rows[Y, 4] == rows[Y, 85] == ((1, 4, 8, 11), (5, 6, 6, 6), (0, 5, 13, 19))
    assert rows[Z, 4] == ((0, 3, 6, 9), (4, 6, 6, 6), (0, 4, 10, 16))
    assert rows[Z, 85] == ((0, 3, 6, 9), (4, 5, 6, 6), (0, 5, 10, 16))
    return rows


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for name, row in check().items():
        print(name, row)
