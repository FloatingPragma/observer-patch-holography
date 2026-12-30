"""Test the dimension of a continuous central-force orbit on measured ranges."""

from fractions import Fraction as F
from itertools import combinations, product
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
LIVE, load = R["LIVE"], R["load"]


def height_bound(q, anchor, sites, table, error):
    # For real affine coefficients summing to zero the squared norm is
    # -sum_{i<j} d_ij² c_i c_j. For each sign pattern, the adverse end of
    # every length interval therefore gives a lower quadratic form.
    factors = ((1 - error) ** 2, (1 + error) ** 2)
    heights = []
    for bits in product((0, 1), repeat=len(sites) - 1):
        signs = dict(zip(sites, (0, *bits)))
        corner = {
            (i, j): table[i, j] * factors[signs[i] == signs[j]]
            for i in sites
            for j in sites
        }
        height, _ = R["check_span"](q, anchor, sites, [corner], F(0))
        heights.append(height)
        if not error:
            break
    return min(heights)


def main():
    native = load(HERE.parents[1] / "books.json.gz")["2"]["records"]
    source = load(HERE.parents[3] / "late.json.gz")["2"]
    chart = {int(h): v for h, v in source["chart"].items()}
    d, sink = source["target"], source["sink"]
    surveys = load(HERE / "longer.json.gz")
    earlier = load(HERE / "survey.json.gz")
    minima = {}
    count = 0
    for science, sample in surveys.items():
        donor, funding, launcher = science.split("/")
        key, q = donor + "/" + funding, int(launcher)
        journal = native[key][launcher]
        path, _ = LIVE["LAB"]["flight"](journal["words"], q, chart, sink)
        visited = [q]
        for stop, (_, _, v) in enumerate(path, 1):
            if v not in visited:
                visited.append(v)
            if len(visited) == 5:
                break
        sites = sample["sites"]
        assert sites == sorted([d, *visited]) and len(sites) == len(set(sites)) == 6
        cuts = sample["cuts"]
        assert len(cuts) == 2
        for k, cut in zip((0, stop), cuts):
            assert LIVE["LAB"]["flight"](cut["prefix"], q, chart, sink)[0] == path[:k]
            zero = cut["books"]["zero"]
            assert all(
                cut["prefix"].get(h, "") + zero.get(h, "")
                == journal["words"].get(h, "")
                for h in set(zero) | {str(i) for i in sites}
            )
        for dose in R["DOSES"]:
            tables = [LIVE["table"](cut, sites, chart, sink, dose) for cut in cuts]
            assert tables[0] == tables[1]
            if science in earlier:
                old = earlier[science]
                exact = LIVE["table"](old, old["sites"], chart, sink, dose)
                common = set(sites) & set(old["sites"])
                assert all(
                    tables[0][i, j] == exact[i, j] for i, j in combinations(common, 2)
                )
            for name, anchor, all_sites in (
                ("four stops and source", d, visited[:4] + [d]),
                ("five stops only", visited[-1], visited),
                ("five stops and source", d, visited + [d]),
            ):
                for error in (F(0), F(1, 100), F(1, 50)):
                    lower = height_bound(q, anchor, all_sites, tables[0], error)
                    group = (name, error)
                    minima[group] = min(lower, minima.get(group, lower))
            count += 1
        print(
            q,
            key,
            "first five",
            visited,
            "last at paid transfer",
            stop,
            "local receptions through that landing",
            sum(v == q for _, _, v in path[:stop]),
        )
    assert count == 18
    for (name, err), squared in minima.items():
        print(
            name,
            "error",
            err,
            "minimum certified height",
            sqrt(squared) if squared > 0 else None,
        )
    assert minima["four stops and source", F(1, 50)] > 0
    assert minima["five stops only", F(1, 50)] > 0
    assert minima["five stops and source", F(1, 50)] > F(6827, 10000) ** 2


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
