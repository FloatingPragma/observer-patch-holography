"""Check the transfer of the four paired archives, including silent entry slots."""

from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
LOAD = run_path(str(HERE / "read.py"))["load"]
GRID = run_path(str(HERE.parents[3] / "levels.py"))


def charts():
    for name in ("books", "pilot", "side"):
        for settings in LOAD(HERE / f"{name}.json.gz").values():
            for rows in (settings.values() if name == "side" else [settings]):
                for trial in rows.values():
                    yield trial["charts"]
    for shot in LOAD(HERE / "echoes.json.gz").values():
        yield {u: [c["doors"], c["incoming"]] for u, c in shot["charts"].items()}


def check():
    door = GRID["door"]
    roster = {}
    count = 0
    for chart in charts():
        count += 1
        for address, (doors, incoming) in chart.items():
            u = int(address)
            native = tuple(door(202, u, i)[0] for i in range(3))
            roster[u] = native
            # A null export means the endpoint is outside the compact
            # dictionary. Preserve its physical slot even on a silent side.
            assert len(doors) == len(incoming) == 3
            assert all(x is None or x == y for x, y in zip(doors, native))
            assert any(all(x is None or x == y for x, y in zip(incoming, order))
                       for order in (sorted(native), sorted(native, reverse=True)))
    sites = set(roster) | {v for slots in roster.values() for v in slots}
    assert (count, len(roster), len(sites)) == (206, 70, 108)
    homes = {v//2 for v in sites}
    assert not any(GRID["drains"](202, v) for v in sites)
    for level in range(4, 203):
        assert not homes.intersection(GRID["protected"](level))
        assert not GRID["compare"](roster, level, GRID["fixed"])
    assert roster[2000][0] == 1833 and door(3, 2000, 0)[0] == 2313
    return count, len(roster), len(sites)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    print(check(), "Levels 4 through 202")
