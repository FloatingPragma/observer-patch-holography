"""Distinguish preparations even with unknown launch phase and positive delays."""

import json
from pathlib import Path

import numpy as np

from . import packet_clock as v

m = v.m
OUT = Path(__file__).with_suffix(".json")
UNIT = 10**9
ERR = 301000
# Each rejects delayed mixtures of the indicated arm as a model of the other.
WEIGHTS = ((-14, -25, 6, 8, 0, -5, 10), (16, 0, -12, 0, 1, 0, -6, -2, 1, 7, 24))


def send(rho, i, j, start):
    """One ray suffices by covariance. The normalized blank is subtracted."""
    order = np.argsort(m.ROWS[i].ravel())
    rest = sum(rho[np.ix_(row, row)] for row in m.ROWS[i])
    delta = np.kron(np.diag([1, -0.5, -0.5]), rest)[np.ix_(order, order)]
    values = []
    for n in range(12):
        layer = (start + n) % 2
        for k in (layer, layer + 2):
            idx = m.SWAPS[k]
            delta = delta + 1j * delta[idx]
            delta = (delta - 1j * delta[:, idx]) / 2
        values.append(round(np.diag(delta)[m.ROWS[j][0]].real.sum() * UNIT))
    assert values[0] == 0
    return values[1:]


def bounds(rows, arm):
    w = WEIGHTS[arm]
    n = len(w)
    lows = []
    highs = []
    for row in rows:
        x, y = row["signals"][arm], row["signals"][1 - arm]
        for delay in range(n - row["missed_contact"]):
            score = sum(a * b for a, b in zip(w[delay:], x))
            lows.append(
                score - ERR * sum(abs(r) for r in w[delay + row["missed_contact"] :])
            )
        later = [0, 0, *y]
        for p in (0, 3):
            score = sum(a * ((100 - p) * b + p * c) for a, b, c in zip(w, y, later))
            highs.append(score + 100 * ERR * sum(abs(r) for r in w))
    assert min(lows) > 0 and max(highs) < 0
    return dict(
        weights=list(w),
        tested_shifts=len(lows),
        delayed_lower=min(lows) / UNIT,
        other_upper=max(highs) / (100 * UNIT),
    )


def read():
    data = json.loads(v.OUT.read_bytes())
    states, (a, _) = m.refs.model()
    initial = [states[:2], [a @ r @ a.conj().T for r in states[:2]]]
    rows = []
    for entry in data["packets"]:
        i, j = entry["sender"], entry["receiver"]
        for start in (0, 1):
            signals = [send(r, i, j, start) for r in initial[start]]
            missed = int(start != entry["launch"])
            for key, signal in zip(("reference", "uniform"), signals, strict=True):
                assert signal[:missed] == [0] * missed and signal[missed] > UNIT // 10
                if not missed:
                    assert (
                        max(
                            abs(x / UNIT - y / data["unit"])
                            for x, y in zip(signal[:5], entry[key], strict=True)
                        )
                        < 1e-9
                    )
            rows.append(
                dict(
                    sender=data["holders"][i],
                    receiver=data["holders"][j],
                    launch=start,
                    missed_contact=missed,
                    signals=signals,
                )
            )
    return dict(
        packet_clock_sha256=m.source.digest(v.OUT),
        elapsed=list(range(2, 13)),
        unit=UNIT,
        preparations=["reference", "uniform"],
        trials=rows,
        absolute_budget=ERR / UNIT,
        bounds=[bounds(rows, k) for k in (0, 1)],
        proper_delay=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
