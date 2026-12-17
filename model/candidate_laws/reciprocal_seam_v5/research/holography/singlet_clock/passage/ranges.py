"""Check what the phase counts on earlier pairs, with the original release unchanged."""

import json

import numpy as np

from . import pair, sampling, transfer, witness


def report(grid):
    rng = np.random.default_rng(744152)
    runs = []
    for o in (0, 1):
        rho, kept = pair.bank(o)
        runs.append([pair.draw(rng, grid, pair.trials(o, rho, m)[2], kept, m)
                     for m in range(1, 9)])
    return dict(version=pair.replay.VERSION, manifest=pair.route.lens.stream.PIN,
                base=pair.route.lens.BASE, path=list(pair.route.PATH),
                delays=list(pair.leading.DATES), runs=runs)


def unit(z):
    return z/abs(z)


def affine_exclusion(early, middle, late):
    """Test a fixed phase origin and rate directly on the circle, without a count cutoff."""
    data = [witness.read(row) for row in (early, middle, late)]
    # 8 + 7 = 15 and 8*1 + 7*16 = 15*8.
    phase = sum(k*np.angle(z) for k, (z, _, _) in zip((8, -15, 7), data, strict=True))
    error = sum(k*np.arcsin(r/abs(z)) for k, (z, r, _) in zip((8, 15, 7), data, strict=True))
    return abs(np.angle(np.exp(1j*phase)))-error


def read():
    near = json.loads((transfer.HERE / "ranges.json").read_bytes())["runs"]
    end = json.loads((transfer.HERE / "pair.json").read_bytes())["runs"]
    for o, data in enumerate(end):
        a, b = [witness.read(data[k]) for k in ("near", "extra")]
        for m, result in enumerate([*near[o], data["far"]], 1):
            d = witness.read(result)
            t, periods, required = pair.passage(m)
            fixed = d
            if required:
                k = pair.stay(o)
                fixed = (d[0]*unit(k[1]*k[0].conj()), d[1]+1e-10, d[2])
            yield dict(offset=o, distance=m, records=t-3, price=periods[1]-3,
                       lower=min(abs(d[0])-d[1]), hit=min(d[2]), stay=required,
                       raw=witness.counts(a, b, d, 64),
                       counts=witness.counts(a, b, fixed, 64),
                       wide=witness.counts(a, b, fixed, 1024))


if __name__ == "__main__":
    sampling.reproduce("ranges", report, write=True)
    for row in read():
        print(*(row[k] for k in ("offset", "distance", "records", "price", "lower", "stay")),
              sum(row["price"] in v for v in row["raw"]),
              sum(v.tolist() == [row["price"]] for v in row["counts"]),
              min(map(len, row["wide"])))
