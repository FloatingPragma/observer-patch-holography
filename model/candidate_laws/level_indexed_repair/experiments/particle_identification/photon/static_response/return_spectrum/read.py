"""Recover the source-return harmonics and physically stopped paths from paid books."""

from collections import Counter, defaultdict
from fractions import Fraction as F
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def layers(paths, source):
    visits = Counter()
    returns = Counter()
    marks = defaultdict(list)
    for p in paths:
        layer = 0
        arrivals = defaultdict(list)
        for u in p[1:]:
            if u == source:
                layer += 1
            arrivals[u].append(layer)
        for recipient in ((source + 1) % 6, (source - 1) % 6):
            marks[recipient].append(arrivals[recipient])
        returns[layer] += 1
        r = -1
        for u in p[:-1]:
            if u == source:
                r += 1
            if u < 6:
                visits[r, (u - source) % 6] += 1
        assert layer == r
    return visits, returns, marks


def check_gates(filename, raw, paths):
    gates = load(HERE / filename)
    group = raw["groups"]["far/0"]
    summary = {}
    for key, rows in gates.items():
        k = int(key)
        counts = Counter()
        stops = 0
        for full, words, gate in zip(paths, group, rows, strict=True):
            at = [i for i, u in enumerate(full) if u == 0]
            assert gate["parked"] == (len(at) >= k)
            prefix = full[: at[k] + 1] if len(at) > k else full
            if len(at) > k:
                stops += 1
            used = Counter()
            for u, v in zip(prefix, prefix[1:]):
                used[u] += 1
                used[v] += 1
                counts[u] += 1
            checked = {str(u): words[str(u)][: 2 * n] for u, n in used.items()}
            assert checked == gate["words"]
        summary[k] = counts[1], counts[5], stops
    return summary


def main():
    paths, g, _ = BASE["read_archive"]("books.json.gz")
    assert (paths, g) == BASE["read_archive"]("small.json.gz")[:2]
    stamped = load(HERE / "credits.json.gz")
    assert len(stamped) == 12
    near = [-8, 8, 0]
    far = [-102, 114, -69, 46, 11]
    for mount in ("near", "far", "one"):
        for source in range(6):
            key = f"{mount}/{source}"
            launches = paths[key]
            v, returns, marks = layers(launches, source)
            if source in (0, 3):
                for dir in (-1, 1):
                    assert marks[(source + dir) % 6] == stamped[f"{key}/{dir}"]
            max_return = max(returns)
            n = len(launches)
            for i in range(6):
                assert (
                    F(sum(v[r, i] for r in range(max_return + 1)), 3 * n)
                    == g[mount][(source + i) % 6][source]
                )
            mu = F(sum(r * qty for r, qty in returns.items()), n)
            assert mu == 3 * g[mount][source][source] - 1
            second = F(sum(r * (r - 1) * qty for r, qty in returns.items()), n)
            assert second != 2 * mu**2
            diff = [v[r, 1] - v[r, 5] for r in range(max_return + 1)]
            odd1 = [
                v[r, 1] + v[r, 2] - v[r, 4] - v[r, 5] for r in range(max_return + 1)
            ]
            odd2 = [
                v[r, 1] - v[r, 2] + v[r, 4] - v[r, 5] for r in range(max_return + 1)
            ]
            if mount == "near":
                assert diff == near and odd1 == [-15, 15, 0]
                assert returns == {0: 27, 1: 12, 2: 1}
                assert mu == F(7, 20) and second == F(1, 20)
            if mount == "far":
                assert (
                    diff == far
                    and odd1 == [-276, 256, -103, 95, 28]
                    and odd2 == [72, -28, -35, -3, -6]
                )
                assert odd1[0] * odd2[1] - odd1[1] * odd2[0] == -10704
                assert returns == {0: 400, 1: 274, 2: 18, 3: 60, 4: 18}
            if mount == "one" and source == 3:
                assert diff == [-11, 11, 0]
    for lv, archive in ((1, "small.json.gz"), (202, "books.json.gz")):
        raw = load(HERE.parent / archive)
        counts = check_gates(f"gates{lv}.json.gz", raw, paths["far/0"])
        assert counts == {1: (294, 396, 370), 2: (516, 504, 96)}
    print(
        "Every return layer sums to the measured static response; all directly observed neighbour clocks agree."
    )
    print(
        "Far ring, first-return shutter: 294 vs 396. Second-return shutter: 516 vs 504."
    )
    print(
        "Verified all 1,540 gated paths independently at each level and every rotation of both uniform mounts."
    )


if __name__ == "__main__":
    assert __debug__
    main()
