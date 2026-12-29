"""Read the actual threshold jobs and certify the positive response cone."""

from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
RETURN = runpy.run_path(str(HERE.parent / "read.py"))
PRIOR = RETURN["PRIOR"]


def origin_matrix(sites):
    archive = PRIOR["load"](PRIOR["CHARGE"] / "buried_target/books.json.gz")
    columns = [
        PRIOR["exit_calibration"](archive, [int(i == j) for i in range(6)], sites)
        for j in range(6)
    ]
    matrix = list(zip(*columns, strict=True))
    for i, row in enumerate(matrix):
        assert sum(row) == 1 and all(a > 0 for a in row)
        assert all(
            3 * a - b - c == int(i == j)
            for j, (a, b, c) in enumerate(
                zip(row, matrix[i - 1], matrix[(i + 1) % 6], strict=True)
            )
        )
    assert matrix[0] == tuple(F(n, 320) for n in (144, 56, 24, 16, 24, 56))
    return matrix


def main():
    old = PRIOR["load"](HERE.parent / "books.json.gz")
    data = PRIOR["load"](HERE / "books.json.gz")
    ring, rim, roster = (old[k] for k in ("ring", "rim", "roster"))
    sites = ring + rim
    assert len({v for u in rim for v in roster[str(u)][0]}) == 18
    prices = PRIOR["load"](HERE.parents[1] / "tasks.json.gz")
    first = PRIOR["paid_boundary"](prices, "out/blank", sites, roster)
    assert first == [[2] * 3 for _ in rim]
    for j in range(6):
        after = PRIOR["paid_boundary"](prices, f"out/{6 + j}", sites, roster)
        assert after == [[2 - int(i == j)] * 3 for i in range(6)]

    matrix = origin_matrix(sites)
    w = [F(sum(t > 0 for t in row), 3) for row in PRIOR["TASKS"]]
    gains = [sum(a * b for a, b in zip(row, w, strict=True)) for row in matrix]
    assert w == [1, F(2, 3), 1, 0, F(1, 3), 0]
    assert gains == [F(2, 3)] * 3 + [F(1, 3)] * 3
    source_hits = defaultdict(list)
    for name, row in old["cases"].items():
        scientific = defaultdict(str)
        for cut in row["cuts"]:
            for k, v in cut["entries"].items():
                scientific[k] += v
        for side in range(3):
            trial = data[f"{name}/{side}"]
            assert scientific == trial["science"]
            hits = []
            assert set(trial["panel"]) == {str(u) for u in rim}
            for j, u in enumerate(rim):
                status, words = trial["panel"][str(u)]
                if status == 8:
                    assert words == {}
                    continue
                dest = roster[str(u)][0][side]
                slot = roster[str(dest)][1].index(u)
                assert status == 0 and words == {
                    str(u): f"{side:02x}",
                    str(dest): f"{3 + slot:02x}",
                }
                hits.append((j, int(PRIOR["TASKS"][j][side] > 0)))
            if not row["grants"]:
                assert not hits
            else:
                assert len(hits) == 1
                assert RETURN["contacts"](row, roster)[-1][1] == rim[hits[0][0]]
                source_hits[name].append(hits[0][1])
        if row["grants"] and name.startswith("return/"):
            path = [
                row["grants"][0],
                *[v for _, v, _ in RETURN["contacts"](row, roster)],
            ]
            for weights in ([*gains, *w], [1 - v for v in (*gains, *w)]):
                trace, _ = PRIOR["track"](row, roster, sites, weights)
                g = weights[ring.index(path[0])]
                assert trace == [({u: g}, {u: 1}) for u in path]
    assert len(data) == 21
    outputs = {k: sum(bits) for k, bits in source_hits.items()}
    assert outputs == {"return/0": 2, "return/3": 1, "turn2/0": 3, "turn5/3": 0}
    for k, n in sorted(outputs.items()):
        print(k, "positive-group threshold jobs:", n, "of 3")
    pair = PRIOR["load"](HERE / "pair.json.gz")
    assert len(pair) == 3
    for side in range(3):
        joint = pair[f"return/pair/{side}"]
        plus, minus = (data[f"return/{j}/{side}"] for j in (0, 3))
        assert plus["science"].keys().isdisjoint(minus["science"])
        assert joint["science"] == plus["science"] | minus["science"]
        selected = []
        for j, u in enumerate(rim):
            positive, negative = (panel["panel"][str(u)] for panel in (plus, minus))
            assert positive[0] == 8 or negative[0] == 8
            got = joint["panel"][str(u)]
            assert got == (positive if positive[0] == 0 else negative)
            if got[0] == 0:
                selected.append((j, PRIOR["TASKS"][j][side]))
        assert [j for j, _ in selected] == [1, 4] and sum(v for _, v in selected) == 0
    print("The held simultaneous return pays one job of each group on every aim.")

    # The two measured endpoint profiles span every nonnegative solution:
    # w=(alpha,A,alpha,beta,B,beta). Check them as exact linear identities.
    def boundary(a, b):
        return (2 * a - b, a, 2 * a - b, 2 * b - a, b, 2 * b - a)

    assert tuple(w) == boundary(F(2, 3), F(1, 3))
    assert tuple(1 - i for i in w) == boundary(F(1, 3), F(2, 3))
    for a, b in ((1, 0), (0, 1)):  # Verify the identity on a basis, for all real A,B.
        alpha, beta = 2 * a - b, 2 * b - a
        assert boundary(a, b) == tuple(alpha * i + beta * (1 - i) for i in w)

    best_raw = sum(max(a, b) for a, b in zip(matrix[0], matrix[3], strict=True)) / 2
    coarse = (
        sum(
            max(a, b)
            for a, b in zip(
                (gains[0], 1 - gains[0]), (gains[3], 1 - gains[3]), strict=True
            )
        )
        / 2
    )
    assert best_raw == F(4, 5) and coarse == F(2, 3)
    assert max(a / b for a, b in zip(matrix[0], matrix[3], strict=True)) == 9
    print(
        "Sharp likelihood ratios: 9 from the exit alone; 2 for a positive fully transported reading."
    )
    print(
        "Best balanced binary accuracy:",
        best_raw,
        "for raw exits and",
        coarse,
        "for the transported panel.",
    )
    runpy.run_path(str(HERE / "recoil.py"))["check"]()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions for the independent replay.")
    main()
