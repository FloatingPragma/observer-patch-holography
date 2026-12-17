"""Audit the calibrated clocks, open the sealed stop indices and score forecasts."""

import json

import numpy as np

from . import charge as c
from . import inverse as inv
from . import ordinary as a
from . import records, replay, spectrum as s


def read():
    return json.loads((replay.HERE / "counts.json").read_bytes())


def blind(row, bank):
    o, ref = row["offset"], row["reference"]
    spectral = [inv.spectral_dates(o, ref, q) for q in row["tagged"]]
    ordinary = [a.dates(q, bank) for q in row["ordinary"]]
    return dict(spectral=spectral, ordinary=ordinary)


def predictions(recovered, held):
    # No later charge counts or true dates in either forecast.
    out = []
    for o, calls in enumerate(recovered):
        assert len(calls["ordinary"]) == len(calls["spectral"]) == a.DATES
        for spec, raw in zip(calls["spectral"], calls["ordinary"], strict=True):
            assert len(spec) == len(raw) == 1
            assert raw[0] == [o, spec[0]]
            n = spec[0]
            out.append((held[o, n], held[o, (n+1) % a.PERIOD], held[3-o, n]))
    return np.array(out)


def validate(data, known, held):
    found = [blind(row, known) for row in data]
    forecast = predictions(found, held)
    later = np.array([row["later"] for row in data]).reshape(-1, 12)/a.HELD_N
    for o, row in enumerate(data):
        truth = [[o, n] for n in row["answers"]]
        assert [x[0] for x in found[o]["ordinary"]] == truth
    diff = abs(forecast-later[:, None, :])
    return dict(dates=found, largest=round(float(diff[:, 0].max()), 8),
                missed_questions=(diff > a.tolerance(a.HELD_N)).sum(axis=(0, 2)).tolist(),
                missed_dates=(diff.max(axis=2) > a.tolerance(a.HELD_N)).sum(axis=0).tolist())


def scale_checks(data):
    intervals = []
    cases = []
    for row in data:
        o = row["offset"]
        _, u, d = c.sweep(o)
        lines = s.calibrate(u, d)
        bands = s.isolate(o, lines)
        freq, err = inv.measured(o, row["reference"])
        err += 2*s.RESIDUAL
        true = np.array([np.angle(lines.phases[i]*lines.phases[j].conjugate())
                         for i, j in s.PAIRS])
        assert (abs(true-freq) <= err).all()
        intervals.append((freq, err))
        price = np.array([lines.prices[j]-lines.prices[i] for i, j in s.PAIRS])
        assert not inv.matchings(price, np.full(4, s.PRICE_ERROR), freq, err)
        for band, f, e in zip(bands, freq, err, strict=True):
            band.update(frequency=round(float(f)*1e9), error=int(np.ceil(e*1e9+.5)))
        cases.append(bands)
    for i, j in ((0, 1), (3, 2), (0, 2), (3, 1)):
        assert not inv.matchings(*intervals[i], *intervals[j])
    for i, j in ((0, 3), (1, 2)):
        x, dx = intervals[i]
        y, dy = intervals[j]
        assert all(abs(x-y) <= dx+dy)
    return cases


def report():
    data = read()["runs"]
    watch = np.array([a.questions(o, a.WATCH, a.native) for o in range(4)])
    held = np.array([a.questions(o, a.HELD, a.native) for o in range(4)])
    gap, bound = inv.separation(watch)
    return dict(**validate(data, watch, held), separation=round(gap, 8),
                risk=float(f"{bound:.4g}"), bands=scale_checks(data))


if __name__ == "__main__":
    records.save("result.json", report())
