"""Check every exclusion pair with fresh native masks, once in each worker order."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "exchange.py"))
CHECK = run_path(str(HERE / "placement_read.py"))


def run():
    data = CHECK["load"]()
    a = LAB["LAB"]["prepare"](0, placement=2, seed=267, stock=1)
    a.stock[[0, 11]] = 3
    a.hand[[0, 11]] = 0
    initial = a.hand.copy()
    cases = CHECK["witnesses"](data)
    for mask, index in cases.items():
        a.sources = [2*i for i in range(19) if mask & (1 << i)]
        a.mask[:] = 0
        a.mask[a.sources] = [1, 2, 4, 8, 16]
        views = []
        answers = []
        for key in CHECK["PAIRS"][index]:
            a.hand[:] = initial
            for change in key.split(","):
                u, door = map(int, change.split("/"))
                a.hand[u] = door
            row = LAB["capture"](a, False)
            assert row == LAB["capture"](a, True)
            packets, _, counts, _ = CHECK["E"]["replay"](row)
            assert row["fronts"] == data[key]["fronts"]
            views.append((row["sites"]["0"][3][:22], packets[:5]))
            answers.append(counts[0][5])
        assert views[0] == views[1] and set(answers) == {2, 3}
    print(len(cases), "placements. Equal inputs at 0 and different answers in every pair.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    run()
