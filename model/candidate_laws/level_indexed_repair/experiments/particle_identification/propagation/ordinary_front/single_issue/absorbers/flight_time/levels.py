"""Transfer all used contacts, next-door purchases and work sites on the physical screen."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PI = HERE.parents[4]
GEOM = run_path(str(PI / "levels.py"))
BENCH = run_path(str(HERE / "bench.py"))
paths = [BENCH[name] for name in ("SHORT", "MATCHED", "LONG", "CLOCK", "LATE")]
paths.extend([(390, 385, 32), (390, 387)])
stations = {u for path in paths for u in path}
door = GEOM["door"]
sides = {(u, v) for path in paths for u, v in zip(path, path[1:])}
used = {(u, next(k for k in range(3) if door(202, u, k)[0] == v)) for u, v in sides}

if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    # The first outgoing door of each interior guide is mounted. After
    # receiving from D, 385 uses its next door. D also advances by one.
    assert (next(k for k in range(3) if door(202, 385, k)[0] == 390) + 1) % 3 == next(
        k for k in range(3) if door(202, 385, k)[0] == 32
    )
    assert (next(k for k in range(3) if door(202, 390, k)[0] == 385) + 1) % 3 == next(
        k for k in range(3) if door(202, 390, k)[0] == 387
    )
    for level in range(4, 203):
        for u, k in used:
            v, back = door(202, u, k)
            assert door(level, u, k) == (v, back)
            assert door(level, v, back) == (u, k)
        assert all(not GEOM["drains"](level, u) for u in stations)
    k = next(k for k in range(3) if door(202, 196, k)[0] == 387)
    assert door(3, 196, k)[0] == 771
    print(
        f"Levels 4 through 202 preserve {len(used)} mounted doors on {len(stations)} named working stations. Level 3 sends 196 to 771."
    )
