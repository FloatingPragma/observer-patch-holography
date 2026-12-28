"""Test the unfiltered distance and area readings through every paid transfer."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read_modes import AMP, GATES, IDENTITY, RING, after_source, book, dsq, load, measure, mul  # noqa: E402


def metrics(coords):
    a, b, c = coords[13], coords[47], coords[51]
    side = dsq(c, b)

    def area2(u, v, w):
        x, y, z = dsq(u, v), dsq(v, w), dsq(w, u)
        return (4 * x * y - (x + y - z) ** 2) / 16

    near = area2(a, coords[4], coords[26])
    return dict(
        rangeRatio=str(dsq(a, b) / side) if side else None,
        farToNearAreaSquared=str(area2(a, b, c) / near) if near else None,
    )


def check():
    prefix = load(AMP / "parity_report/recovery/held/books.json.gz")
    cold = {int(k): v for k, v in prefix["sites"].items()}
    archive = load(HERE / "stages.json.gz")
    p = [
        [Q(n, 40) for n in row]
        for row in json.loads((HERE / "readings.json").read_text())["counts"]
    ]
    result = {}
    for m, banks in archive.items():
        src = after_source(cold, book(prefix["modes"]["location"]["runs"][m]["words"]))
        records = {}
        for home, frames in banks.items():
            h = int(home)
            sites = src
            cells = []
            for k, raw in enumerate(frames):
                if k == 0 and h == 51:
                    assert raw == {}
                    n = [2400 * int(g == 51) for g in GATES]
                else:
                    inlet = (h, 2400) if k == 0 else None
                    n, flow, _ = measure(sites, raw, inlet, complete=False)
                    assert all(
                        sum(v for (u, _), v in flow.items() if u == g)
                        == (0 if k == 0 else 3 * (cells[-1][i] // 3))
                        for i, g in enumerate(GATES)
                    )
                    if k:
                        assert all(
                            flow[g, RING[i]] == cells[-1][i] // 3
                            for i, g in enumerate(GATES)
                        )
                    assert sum(n) == (
                        2400 if k == 0 else sum(x // 3 for x in cells[-1])
                    )
                    sites = after_source(sites, book(raw))
                cells.append(n)
            assert max(cells[-1]) < 3
            records[h] = cells
        modeled = IDENTITY
        observations = []
        comparisons = min(len(stages) for stages in records.values())
        for i in range(comparisons):
            prior = modeled
            modeled = mul(modeled, p)
            population = {h: sum(r[i]) for h, r in records.items()}
            if not all(population.values()):
                break
            x = {h: [Q(v, population[h]) for v in r[i]] for h, r in records.items()}
            expected = {
                h: modeled[RING.index(h)] if h != 51 else prior[GATES.index(51)]
                for h in records
            }
            if i < 2:
                assert x == expected
            observations.append(
                dict(
                    passNumber=i + 1,
                    received=population,
                    measured=metrics(x),
                    wholeTurnPrediction=metrics(expected),
                )
            )
        result[m] = dict(
            comparisons=observations,
            finalPerGate={h: r[-1] for h, r in records.items()},
        )
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(check(), indent=2) + "\n"
    path = HERE / "stage-readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print(
        "All stage tickets, integer exposure budgets, shape ratios and stopping conditions checked."
    )
