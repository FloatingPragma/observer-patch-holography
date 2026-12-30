"""Price all nine enrolled edges and classify actual drains on the wider purchases."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "read.py"))
PATH = R["COAST"]
OLD = R["load"](HERE.parents[1] / "books.json.gz")


def read(width, data):
    assert data["different_hands"] == [32676889]
    withheld = OLD["1/mirror/withheld"]
    assert data["withheld"] == withheld
    wait = R["R"]["signed"](withheld)
    W, S = PATH[-1], PATH[-2]
    assert [tag for p, q, tag in wait[W] if (p, q) == (S, W)] == [0] * 15
    readings = []
    for arm in ("direct", "mirror"):
        d = data[arm]
        assert d["cut_W"] == d["prefix"][str(W)]
        blank = d["panel"]["blank"]
        true = OLD[f"1/{arm}/clock"]
        for u, page in blank["words"].items():
            assert d["prefix"].get(u, "") + page == true["pages"].get(u, "")
        base, unused = R["counters"](d, blank, True)
        assert unused == [0, 0]
        counts = {}
        leak = []
        for buyer in PATH:
            full = d["panel"]["192"][str(buyer)]
            observed, loss = R["counters"](d, full, False)
            counts[buyer] = {u: observed[u] - base[u] for u in PATH}
            leak.append(loss)

        def price(a, b):
            return counts[a][a] + counts[b][b] - counts[a][b] - counts[b][a]

        nums = [price(a, b) for a, b in zip(PATH, PATH[1:])]
        assert all(x > 0 for x in nums)
        bounds = [x / 24 for x in R["path_bounds"](nums)]
        drains = [(min(t), max(t)) for t in zip(*leak)]
        print(
            width,
            arm,
            "edges",
            nums,
            "route",
            *[round(float(x), 9) for x in bounds],
            "chord",
            price(PATH[0], W),
            "physical/artificial",
            drains,
            flush=True,
        )
        readings.append((nums, price(PATH[0], W), bounds, drains))
    return readings


if __name__ == "__main__":
    assert __debug__
    historic = R["load"](HERE.parent / "books.json.gz")
    for width in (8, 9):
        data = dict(historic[f"{width}/1"], withheld=OLD["1/mirror/withheld"])
        read(width, data)
    for width in (10, 12):
        data = R["load"](HERE / f"width{width}.json.gz")
        for arm in ("direct", "mirror"):
            for field in ("cut_W", "prefix", "charts"):
                assert data[arm][field] == historic["9/1"][arm][field]
        d, r = read(width, data)
        expected = {
            10: (
                [381, 384, 381, 384, 384, 383, 383, 378, 383],
                [380, 384, 381, 383, 384, 383, 383, 378, 383],
                (382, 382),
                [(86, 102), (81, 97)],
                (F("1.0002908271"), F("1.0002908272")),
            ),
            12: (
                [382, 385, 379, 383, 383, 381, 383, 378, 382],
                [382, 385, 379, 383, 383, 381, 383, 378, 383],
                (381, 379),
                [(96, 110), (73, 87)],
                (F("0.9998546399"), F("0.9998546400")),
            ),
        }
        first, second, chords, loss, ratio = expected[width]
        assert d[0] == first and r[0] == second and (d[1], r[1]) == chords
        assert d[3] == r[3] == loss
        assert ratio[0] < d[2][0] / r[2][1] <= d[2][1] / r[2][0] < ratio[1]
