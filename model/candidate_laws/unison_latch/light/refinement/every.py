"""Withhold every close, decode in parallel, then mask individual predictions."""

from pathlib import Path
import json
import numpy as np

from ....chime import ports
from ....unison_loom import connection
from . import cone, ordinary

OUTPUT = Path(__file__).with_suffix(".json")


def entrance(data, mask):
    # Same arithmetic as in the calibration. Omitted inputs produce identity.
    lo, hi = data.opening[:, mask]
    x, z = (lo + hi) / 2, (lo - hi) / 2
    r2 = x * x + z * z
    incoming = z / np.sqrt(r2) * np.sqrt(1 + r2)
    c = np.zeros((len(mask), 1, 1), complex)
    c[mask, 0, 0] = np.expm1(1j * (np.sqrt(1 / 3) * (incoming - (-incoming)) / 2))
    port = data.mesh.port
    links = np.eye(5) + c * ports.P[port] + c.conj() * ports.Q[port]
    return links, np.zeros_like(links)


def decode(data, instrument, lo, hi, native):
    """All targets concurrently. The force reads only adjacent loop inputs."""
    mask = np.ones(len(data.mesh.pair), bool)
    state = entrance(data, mask) if native else ordinary.entrance(data, mask)
    result = []
    for j, gain in enumerate(data.gains):
        prior = connection.central(state[1])
        if native:
            state = instrument.step(*state, gain)
        else:
            state = ordinary.step(data.mesh, state, gain)
        x = (lo[j] + hi[j]) / 2 - prior
        z = (lo[j] - hi[j]) / 2
        factor = np.sqrt(
            1 + (1 + 2 * abs(prior) - gain * gain - 2 * prior * gain) / (x * x + z * z)
        )
        result.append(connection.central(state[1]) + x * factor)
    return np.asarray(result)


def restricted(data, instrument, bins, w, cache=None):
    """One receiver. Omit every opening or gain outside the sufficient cone."""
    if cache is None:
        start = 0
        state = entrance(data, bins <= w)
    else:
        start = w - int(bins.max())
        state = cache
    for j in range(start, w):
        previous = state[1]
        allow = bins <= w - j - 1
        gains = np.zeros(len(bins))
        gains[allow] = data.gains[j, allow]
        state = instrument.step(*state, gains)
    return ordinary.close(data, w - 1, previous, state[1])


def masked_series(data, instrument, bins):
    width = int(bins.max())
    cache = None
    result = []
    for w in range(1, len(data.gains) + 1):
        if w == width:
            cache = entrance(data, bins <= w)
        elif w > width:
            cache = instrument.step(*cache, data.gains[w - width - 1])
        result.append(restricted(data, instrument, bins, w, cache))
    return np.asarray(result)


def score(y, observed, pairs, n):
    error = abs(y - observed)
    if not np.isfinite(error).all():
        raise ArithmeticError("nonfinite close")
    miss = error > ordinary.TOL
    affected = np.unique(pairs[miss.any(axis=0)])
    return dict(
        tested=error.size,
        hits=int(error.size - miss.sum()),
        homes=n,
        homes_exact=n - len(affected),
        max_error=float(error.max()),
        first_miss=int(np.nonzero(miss)[0][0] + 1) if miss.any() else None,
    )


def check(info, t):
    if not info["passes"]:
        return dict(writes=0)
    # Only the measurement inputs needed for the transfer pass this boundary.
    inputs = {k: t[k] for k in ("lo", "hi", "lab")}
    data = cone.inputs(info, inputs)
    instrument = connection.Mesh(info)
    np.testing.assert_array_equal(instrument.ends, data.mesh.pair)
    bins = cone.geometry(info)["cone"][:, data.target]
    native = decode(data, instrument, t["lo"], t["hi"], True)
    taylor = decode(data, instrument, t["lo"], t["hi"], False)
    masked = masked_series(data, instrument, bins)
    # Open the answers only after reconstruction.
    actual = t["close"]
    n = len(info["faces"])
    return dict(
        writes=len(actual),
        target=data.target,
        native=score(native, actual, instrument.ends, n),
        taylor=score(taylor, actual, instrument.ends, n),
        masked=ordinary.scores(masked, actual[:, data.target]),
        parallel_difference=float(np.max(abs(masked - native[:, data.target]))),
        predictions=masked.tolist(),
    )


def report():
    out = {}
    for key in ("fit", "point", "aperture", "fine", "holdout"):
        out[key] = {
            str(seed): check(info, tape) for seed, (info, tape, _) in cone.controls(key)
        }
    return out


if __name__ == "__main__":
    result = report()
    OUTPUT.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    for key, rows in result.items():
        print(
            key,
            [
                (s, r["native"]["hits"], r["native"]["tested"], r["masked"]["hits"])
                for s, r in rows.items()
                if r["writes"]
            ],
        )
