"""Compare local issue and receipt counts under four drives and on the motor links."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "clock.py"))
L = C["LIGHT"]
N, Z = L["N"], L["Z"]
TEST = L["TEST"]


def cycle(panel, graph):
    expected = {
        "Z": (9, 9, 21, 3),
        "W": (9, 9, 3, 3),
        "P": (9, 9, 3, 3),
        "N": (9, 3, 3, 3),
    }
    assert set(panel["rows"]) == set(expected)
    for label, record in panel["rows"].items():
        count = 6 if label == "N" else 18
        assert len(record) == 2 * count
        initial = start = panel["preparation"]["start"]
        date = {}
        clocks = {N: [0, 0], Z: [0, 0]}
        delta = {N: [], Z: []}
        for j, shot in enumerate(record, 1):
            TEST["inspect"](shot, graph, date, start, funds=[TEST["LOCAL"][label]])
            for u, v, *_ in shot["tickets"]:
                if u in clocks:
                    clocks[u][0] += 1
                if v in clocks:
                    clocks[v][1] += 1
                if {u, v} == {N, Z}:
                    delta[u].append(clocks[N][0] - 3 * clocks[Z][1])
            start = shot["after"]
            if j == count or j == 2 * count:
                assert TEST["offsets"](start, initial) == (0, 0, 0, 0)
                assert (*clocks[N], *clocks[Z]) == tuple(
                    j // count * x for x in expected[label]
                )
        assert len(set(delta[N])) == 1
        assert max(delta[Z]) - min(delta[Z]) == (2 if label == "Z" else 0)
        print(
            label,
            expected[label],
            "hub-to-leaf spread",
            0,
            "reverse",
            max(delta[Z]) - min(delta[Z]),
        )


def gravity():
    panels = C["GRAV"]["load"](C["FORK"] / "clocked.json.gz")
    for name, panel in panels.items():
        for key, records in C["observations"](panel):
            raw = [i - 3 * r for (i, _), (_, r) in records]
            selected = [i - 3 * j for j, ((i, _), _) in enumerate(records, 1)]
            assert len(set(selected)) == 1
            assert max(raw) - min(raw) == 3
            assert all(y - x in (0, -3) for x, y in zip(raw, raw[1:]))
        print(name, "motor pilot periods and one extra science credit verified")


if __name__ == "__main__":
    assert __debug__
    archive = L["LOAD"](HERE / "payers.json.gz")
    reference = L["LOAD"]("books.json.gz")
    assert set(archive) == set(reference)
    for key, row in archive.items():
        assert row["preparation"] == reference[key]["preparation"]
        cycle(row, {int(k): v for k, v in reference[key]["chart"].items()})
    gravity()
