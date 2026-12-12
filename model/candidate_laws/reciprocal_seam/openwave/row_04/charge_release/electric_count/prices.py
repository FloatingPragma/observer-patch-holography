"""Predict another observer's price differences from short electric records."""

from hashlib import sha256
import json

import numpy as np
import sympy as sp

from .count import HERE, D, require


def forecast(cal, steps):
    def matrix(rows):
        return sp.Matrix([[sp.Rational(x) for x in t] for t in rows])

    a, b = map(matrix, cal["differences"])
    inv = a[:, :D].inv()
    pick = matrix([cal["far"]]) * inv
    step = b[:, :D] * inv
    require(b[:, D:] == step * a[:, D:], "inconsistent source pulses")

    def to_array(x):
        return np.array(x.tolist(), float)

    step, pick = map(to_array, (step, pick))
    held = np.zeros((steps + 1, 3))
    prev = np.zeros((D, 3))
    now = to_array(a[:, D:])
    for n in range(1, steps + 1):
        held[n] = held[n - 1] + (pick @ now)[0]
        prev, now = now, step @ now - prev
    return (
        np.stack([held, held, (held + np.vstack([held[0], held[:-1]])) / 2], axis=-1)
        / 3
    )


def compare(r, raw):
    p = json.loads(raw)
    for key in ("manifest_sha256", "seed", "release"):
        require(p[key] == r[key], "wrong run")
    require(
        [pair["owners"] for pair in r["contacts"]] == p["pairs"]
        and p["receiver"] == [52, 56],
        "geometry",
    )
    times = np.array(p["ages"])
    expected = forecast(r["calibration"], max(times) + 1)
    signed = (2 * np.asarray(p["bits"]) - 1) / 4
    rows = []
    for bank in p["banks"]:
        q = bank["q"]
        prices = np.einsum("ia,tib->tab", signed, np.array(bank["counts"]) / p["unit"])
        signals = prices * np.array([1 / 3, 3 / q, 3 / q])
        diff = signals - expected[times]
        error = np.max(abs(diff), axis=(0, 1))
        late = np.max(abs(signals - expected[times + 1]), axis=(0, 1))
        rows.append(
            dict(
                thirds=q,
                errors=np.round(error, 14).tolist(),
                late=np.round(late, 5).tolist(),
            )
        )
    return dict(
        source=sha256(raw).hexdigest(),
        appointments=len(times),
        last=int(max(times)),
        rows=rows,
    )


if __name__ == "__main__":
    r = json.loads((HERE / "readings.json").read_bytes())
    raw = (HERE.parents[2] / "row_23/price_spectrum/records.json").read_bytes()
    print(json.dumps(compare(r, raw), indent=2))
