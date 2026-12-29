"""Test the named midpoint against the endpoint line on the paid-work ruler."""

from fractions import Fraction as Q
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
RULER = run_path(str(HERE.parent / "read.py"))
FLIGHT = run_path(str(HERE.parents[1] / "read.py"))


def height(h, a, m, b):
    def distance2(u, v):
        return h[u, u] + h[v, v] - h[u, v] - h[v, u]

    am, mb, ab = distance2(a, m), distance2(m, b), distance2(a, b)
    assert min(am, mb, ab) > 0
    # Project AM onto AB; represent distances in units of the endpoint chord.
    along = (am + ab - mb) / (2 * ab)
    normal2 = am / ab - along**2
    assert 0 < along < 1 and normal2 > 0
    return along, normal2, (sqrt(am) + sqrt(mb)) / sqrt(ab)


def check_three_space(h, sites):
    # Use the basis e_i-e_0 of the zero-sum subspace on six landmarks.
    def squared(i, j):
        return h[i, i] + h[j, j] - h[i, j] - h[j, i]

    origin, *others = sites
    max_distance2 = max(squared(i, j) for i in sites for j in sites)
    floor = Q(2, 5) * max_distance2
    matrix = [
        [
            (squared(origin, i) + squared(origin, j) - squared(i, j)) / 2
            - floor * (1 + int(i == j))
            for j in others
        ]
        for i in others
    ]
    assert len(matrix) == 5 and all(
        matrix[i][j] == matrix[j][i] for i in range(5) for j in range(5)
    )
    for i in range(5):
        assert matrix[i][i] > 0
        for k in range(i + 1, 5):
            factor = matrix[k][i] / matrix[i][i]
            for j in range(i + 1, 5):
                matrix[k][j] -= factor * matrix[i][j]


def straight_chain_control():
    # A--M--B--drain with unit bonds. Injecting at j raises the potential
    # at i by the number of bonds shared by their routes to the drain.
    h = {(i, j): Q(3 - max(i, j)) for i in range(3) for j in range(3)}
    for source in range(3):
        v = [h[i, source] for i in range(3)] + [Q(0)]
        currents = (v[0] - v[1], 2 * v[1] - v[0] - v[2], 2 * v[2] - v[1] - v[3])
        assert currents == tuple(int(i == source) for i in range(3))
    along, normal2, _ = height(h, 0, 1, 2)
    assert along == Q(1, 2) and normal2 == Q(1, 4)


def main():
    straight_chain_control()
    load = RULER["load"]
    base = load(HERE.parent / "books.json.gz")
    marks = load(HERE / "books.json.gz")
    flight = load(HERE.parents[1] / "books.json.gz")
    assert marks.keys() == base.keys() and len(base) == 6
    near = {int(u): v for u, v in flight["near"].items()}
    priority = {int(u): v for u, v in flight["priority"].items()}
    for key, row in sorted(base.items()):
        port, _ = key.split("/")
        inc = flight["incoming"]
        line = flight["lines"][port]
        before, after = inc["science"], line["signal"]
        a, b, c, d = row["ends"]
        m, n = marks[key]["marks"]
        assert [a, m, b] == [before[0], before[7], before[14]]
        assert [c, n, d] == [after[0], after[4], after[8]]
        paid, _, _ = FLIGHT["follow"](
            flight["trials"][row["key"]],
            near,
            priority,
            a,
            c,
            line["pilots"]["4"],
            inc["pilots"]["8"],
            {"0": None, "2": 1835, "4": 1875}[port],
        )
        assert (
            paid["target"][: len(before)] == before
            and paid["target"][-len(after) :] == after
        )
        assert set(marks[key]["rows"]) == {str(m), str(n)}
        combined = dict(
            row, ends=[a, b, c, d, m, n], rows=row["rows"] | marks[key]["rows"]
        )
        for scale, h in zip(
            ("384-grant", "Green"), RULER["responses"](combined), strict=True
        ):
            check_three_space(h, combined["ends"])
            for leg, tri in (("in", (a, m, b)), ("out", (c, n, d))):
                along, normal2, stretch = height(h, *tri)
                print(
                    f"{key} {scale} {leg} station {tri[1]}, projection {float(along):.5f}, "
                    f"height/chord {sqrt(normal2):.6f}, two lengths/chord {stretch:.6f}"
                )
                assert normal2 > Q(1, 4)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
