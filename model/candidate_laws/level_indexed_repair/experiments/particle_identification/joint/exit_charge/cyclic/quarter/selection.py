"""Select the held pair without consulting the fourth science frequency."""

from functools import cache
from itertools import combinations
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
CYCLIC = runpy.run_path(str(HERE.parent / "read.py"))
PROBES = (0, 2, 3, 4, 5)


@cache
def calibration():
    archive = CYCLIC["load"](CYCLIC["PARTICLES"] / "charge/buried_target/books.json.gz")
    _, rooted, step, exit_at = CYCLIC["calibration"](archive)
    coordinates, _ = CYCLIC["check_group"](rooted, step)
    orbits, signatures = {}, {}
    for h in sorted(rooted):
        path = [h]
        for _ in range(4):
            path.append(step[step[path[-1], 0], 3])
        assert len(set(path[:4])) == 4 and path[4] == h
        a, b = coordinates[h]
        assert [coordinates[k] for k in path] == [
            ((a + 30 * n) % 40, b) for n in range(5)
        ]
        orbits[h] = path
        signatures[h] = [tuple(exit_at[k, i] for i in PROBES) for k in path]
    return archive, exit_at, orbits, signatures


def held_pair():
    _, exit_at, orbits, signatures = calibration()
    eligible = [h for h in orbits if len(set(signatures[h][:4])) == 4]
    for a, b in combinations(eligible, 2):
        if all(
            sum(exit_at[orbits[h][n], 1] == 1 for h in (a, b)) == count
            for n, count in enumerate((2, 1, 0))
        ):
            return a, b
    raise ValueError("No pair passes the registered three-setting selection")


def pattern(h):
    _, exit_at, orbits, _ = calibration()
    return tuple(int(exit_at[k, 1] == 1) for k in orbits[h][:4])


@cache
def transfer_pair():
    """Identify new openings from the five non-science sources' double probes."""
    archive, _, orbits, _ = calibration()
    _, rooted, step, exits = CYCLIC["calibration"](archive)

    def code(h):
        return tuple((exits[h, i], exits[step[h, i], i]) for i in PROBES)

    classes = {}
    for h in CYCLIC["PRIOR"]["OPENINGS"]:
        classes.setdefault(code(h), []).append(h)
    alternatives = {}
    for h in rooted:
        matches = classes[code(h)]
        new = sorted(k for k in matches if k not in orbits)
        if new and sum(k in orbits for k in matches) == 1:
            alternatives[h] = new[0]
    for a, b in combinations(sorted(alternatives), 2):
        if tuple(map(sum, zip(pattern(a), pattern(b), strict=True))) == (2, 1, 0, 1):
            old = (a, b)
            new = tuple(alternatives[h] for h in old)
            return old, new, tuple(code(h) for h in old)
    raise ValueError("No independently identifiable transfer pair.")
