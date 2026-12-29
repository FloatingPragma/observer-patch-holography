"""Locate the six-catcher detector on whole small spheres and compare all single shots."""

from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PARENT = runpy.run_path(str(HERE.parent / "read.py"))
PARTICLES, load = PARENT["PARTICLES"], PARENT["load"]
SMALL = runpy.run_path(str(PARTICLES / "families/face_returns/small_charge/profile.py"))
OPENINGS = PARENT["PRIOR"]["OPENINGS"]


def fixtures(level):
    homes, _ = SMALL["geometry"](level)
    doors = {
        2 * h + lane: tuple(2 * v + 1 - lane for v in row)
        for h, row in homes.items()
        for lane in (0, 1)
    }
    cycles = []

    def visit(path):
        if len(path) == 6:
            if path[0] in doors[path[-1]] and path[1] < path[-1]:
                cycles.append(tuple(path))
            return
        for v in doors[path[-1]]:
            if v in doors and v > path[0] and v not in path:
                visit([*path, v])

    for u in doors:
        visit([u])
    eligible = []
    for original in cycles:
        for ring in (original, (original[0], *original[:0:-1])):
            rim = []
            for i, u in enumerate(ring):
                row = doors[u]
                behind = row.index(ring[i - 1])
                if row[(behind + 1) % 3] != ring[(i + 1) % 6]:
                    break
                rim.append(row[(behind + 2) % 3])
            if len(rim) != 6 or any(w not in doors for w in rim):
                continue
            outer = [v for u, w in zip(ring, rim) for v in doors[w] if v != u]
            if (
                set(outer) <= doors.keys()
                and len(set(ring) | set(rim) | set(outer)) == 24
            ):
                eligible.append((ring, tuple(rim)))
    return doors, len(cycles), eligible


def mounting():
    chart, cycles, selections = fixtures(1)
    assert (cycles, len(selections)) == (54, 42)
    ring, rim = selections[0]
    old = load(PARTICLES / "charge/buried_target/books.json.gz")
    big = old["ring"]
    shifts = []
    for i, (u, b) in enumerate(zip(ring, big)):
        bigrow = old["charts"][str(b)][0]
        behind = bigrow.index(big[i - 1])
        assert bigrow[(behind + 1) % 3] == big[(i + 1) % 6]
        shifts.append((chart[u].index(ring[i - 1]) - behind) % 3)
    return chart, ring, rim, shifts, old


def main():
    _, cycles, eligible = fixtures(0)
    assert (cycles, eligible) == (0, [])
    chart, ring, rim, shifts, old = mounting()
    small = load(HERE / "books.json.gz")
    assert small["ring"] + small["rim"] == list(ring + rim)
    oldsites = old["ring"] + old["rim"]
    sites = ring + rim

    def localize(rows, sites):
        ix = {u: i for i, u in enumerate(sites)}
        return tuple(
            zip(
                *[
                    [[ix.get(v) for v in column] for column in rows[str(u)]]
                    for u in sites
                ]
            )
        )

    oldrows = localize(old["charts"], oldsites)
    newrows = localize(small["charts"], sites)
    _, drains = SMALL["geometry"](1)
    for u in sites:
        sent, payers = small["charts"][str(u)]
        assert sent == list(chart[u])
        assert set(payers) == {v for v in sent if v // 2 not in drains}
    read = PARENT["PRIOR"]["decode"]
    for j, h in enumerate(OPENINGS):
        actual = tuple((s + d) % 3 for s, d in zip(h, shifts))
        for i in range(6):
            observed = read(small["cases"][str(i)][j], -1, i, actual, *newrows)
            expected = read(old["cases"][f"-1/{i}"][j], -1, i, h, *oldrows)
            assert observed == expected
    print("Complete Level 0: no six-contact simple cycle on working registers.")
    print(
        "Complete Level 1: 42 eligible circuits; all 4,374 native flights match the physical Level 202 detector."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
