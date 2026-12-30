"""Check meridional forecasts against the actual joint five-buyer work records."""

from itertools import permutations
from math import asin, degrees, prod, sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "angle.py"))
RAY = PARENT["RAY"]
load = PARENT["LOAD"]


def determinant(matrix):
    size = len(matrix)
    return sum(
        (-1) ** sum(p[i] > p[j] for i in range(size) for j in range(i + 1, size))
        * prod(matrix[i][p[i]] for i in range(size))
        for p in permutations(range(size))
    )


def decode(before, extra, chart, emitter):
    assert not before["blank"]
    local = before["local"] | extra["local"]
    members = [*before["members"], emitter]
    columns = {}
    losses = {}
    for n, first in before["columns"].items():
        raw = first | {str(emitter): extra["emitter_columns"][n]}
        assert len(raw) == len(set(members)) == 5
        losses[int(n)] = [RAY["certify_column"](words, chart) for words in raw.values()]
        columns[n] = {
            buyer: {h: words.get(h, "") for h in local} for buyer, words in raw.items()
        }
    ds = RAY["CAL"](
        dict(local=local, blank=dict.fromkeys(local, ""), columns=columns),
        members,
        chart,
    )
    return ds, losses


def prediction(ds, v, c, e, port):
    # VE, VC, CE and the already registered port ranges suffice for both bounds.
    radial = ds[v, c]
    lamp = ds[v, e]
    step = ds[v, port]
    lc = (lamp + radial - ds[e, c]) / 2
    pc = (step + radial - ds[port, c]) / 2
    lamp_perp = lamp - lc**2 / radial
    port_perp = step - pc**2 / radial
    assert lamp_perp > 0 and port_perp > 0
    centre = lamp + step - 2 * lc * pc / radial
    half_squared = 4 * lamp_perp * port_perp
    return centre, half_squared, lamp_perp


def geometry(ds, v, c, e, a, b):
    def dot(h, k):
        return (ds[v, h] + ds[v, k] - ds[h, k]) / 2

    basis = [c, e, a, b]
    gram = [[dot(h, k) for k in basis] for h in basis]
    minors = [determinant([row[:k] for row in gram[:k]]) for k in range(1, 5)]
    readings = {}
    for port in (a, b):
        mid, spread_squared, lamp_perp = prediction(ds, v, c, e, port)
        bought = ds[e, port]
        residual = spread_squared - (bought - mid) ** 2
        assert residual > 0
        # The residual is four times the transverse Gram determinant.
        sin_squared = residual / (4 * lamp_perp * ds[v, port])
        assert 0 < sin_squared <= 1
        off_plane = degrees(asin(sqrt(sin_squared)))
        near, far = (sqrt(float(mid) + sign * sqrt(spread_squared)) for sign in (-1, 1))
        held = sqrt(bought)
        assert near < held < far
        error = min(held - near, far - held) / held
        readings[port] = (off_plane, near, held, far, error)
    return minors, readings


def main():
    archive = load(HERE / "emitter.json.gz")
    for book, survey in (("books", "survey"), ("second", "second-survey")):
        trials = load(HERE.parent / (book + ".json.gz"))
        previous = load(HERE.parent / (survey + ".json.gz"))
        for width in ("14", "18"):
            box = archive[f"{book}/{width}"]
            chart = previous[width]["roster"] | box["roster"]
            data = previous[width]["readings"]
            cuts = trials[width]["trials"]["ring"]
            assert set(data) == set(box["rows"])
            receipts = {}
            for key, before in data.items():
                arm, handle = key.split("/", 1)
                emitter, mark = map(int, handle.split("/"))
                v, a, b, c = before["members"]
                assert v == cuts["receiver"] and c == trials[width]["ring"][0]
                assert mark == 7 and emitter in map(int, cuts["requests"])
                row = cuts["trials"][arm]["books"][handle]
                cut = bytes.fromhex(before["book"])
                assert bytes.fromhex(
                    row["prior"][str(v)] + row["words"][str(v)]
                ).startswith(cut)
                op = cut[-1] % 8
                assert cut[-1] // 8 & 8 and op in (3, 4)
                port = chart[str(v)]["incoming"][op - 3]
                assert port == (a, b)[op - 3]
                doses, leaks = decode(before, box["rows"][key], chart, emitter)
                for n, ds in doses.items():
                    if width == "18" or n == 96:
                        assert not any(leaks[n])
                    minors, readings = geometry(ds, v, c, emitter, a, b)
                    assert all(m > 0 for m in minors)
                    receipts[emitter, n, arm] = (
                        ds,
                        port,
                        readings[port],
                        minors[-1] / minors[-2],
                        max(leaks[n]),
                    )
            for e in map(int, cuts["requests"]):
                for n in (96, 192):
                    for source, control in (("on", "fill"), ("drop", "off")):
                        first, second = (
                            receipts[e, n, arm] for arm in (source, control)
                        )
                        assert first[0] == second[0] and first[1] != second[1]
                        print(
                            width,
                            e % 10**6,
                            n,
                            source,
                            "miss angle, lower option, measured, upper option, fractional miss, fourth squared height, largest loss",
                            [
                                tuple(round(float(x), 4) for x in (*r[2], r[3], r[4]))
                                for r in (first, second)
                            ],
                        )
                    assert receipts[e, n, "on"] == receipts[e, n, "refill"]
                    assert receipts[e, n, "fill"] == receipts[e, n, "quiet"]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
