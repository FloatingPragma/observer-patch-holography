"""One finite material encounter with the stationary, weighed magnetic field."""

import argparse
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.held.loop import (
    program as hold,
)
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.direct.beam import (
    history,
)

HERE = Path(__file__).resolve().parent
H, KAPPA, C = 1 / 3, 18, 1 / np.sqrt(6)
PERIOD, SLOTS, END = 384, 352, 332
ROW = -24
IMPACT = np.array([-24, -20, -18, 18, 20, 24])
FACES = np.vstack([[0, 0], hold.U])
OFFSETS = np.vstack([[-1, 0], [0, 0], [1, 0], hold.U[hold.U[:, 1] != 0]])
STATIONS = np.stack((IMPACT - 1, 0 * IMPACT + 2), axis=-1)[:, None, :] + OFFSETS
UNIT = OFFSETS @ np.array([[1, 0], [0.5, np.sqrt(3) / 2]])


def visibility():
    t = np.arange(PERIOD) * np.pi / PERIOD
    x, y = t[:, None], t[None, :]
    lam = 4 * (np.sin(x) ** 2 + np.sin(y) ** 2 + np.sin(x - y) ** 2)
    v = np.mean(np.sqrt(lam / (1 - lam / 36))) / 36
    return np.exp(-v / 2)


def signal(length):
    """One unit of stream on a horizontal row at count zero."""
    old = np.zeros(PERIOD)
    pulse = np.zeros(PERIOD)
    pulse[ROW] = 1

    def lap(y):
        return 4 * y - 2 * np.roll(y, 1) - 2 * np.roll(y, -1)

    b = -H * lap(pulse)
    records = [old]
    for n in range(length):
        records.append(b)
        old, b = b, 2 * b - old - H**2 * lap(b)
    return np.array(records)


def green(length, faces, stations):
    # Pulse at one face. No other periodic image enters the observation.
    relative = stations[..., None, :] - faces
    assert length + abs(relative).max() < PERIOD
    kick = np.zeros((3, 3))
    kick[1, 1] = -6 * H
    kick[tuple((1 + hold.U).T)] = H
    return history(kick, length, relative)


def induce(raw, sites, source, turns=2, handed=1):
    """Signed loop current after opposite pilot shots, retaining both exits."""
    return (
        handed
        * turns
        * visibility() ** (turns**2)
        / 2
        * np.sin(turns * raw[:, sites[:, 1]] / KAPPA)
        * np.cos(turns * 3 * source / KAPPA)
    )


def propagate(kernel, current):
    total = 2 * len(current)
    v = np.fft.rfft(kernel, total, axis=0)
    u = np.fft.rfft(current, total, axis=0)
    return np.fft.irfft(np.einsum("txye,te->txy", v, u), total, axis=0)[: len(current)]


def smooth(y, width):
    p = (1 - (2 * np.arange(width + 1) / width - 1) ** 2) ** 6
    return np.apply_along_axis(lambda x: np.convolve(x, p)[: len(x)], 0, y)


def observe(blank, diff, reference):
    """Finite contrast and derivative in the fraction of held preparations."""
    t = np.arange(len(reference))
    db = np.gradient(reference)

    def angle(trace):
        slope = (trace[:, :, 2] - trace[:, :, 0]) / 2
        return -C * (db @ slope) / (db @ db)

    b, d = blank[:, :, 1], diff[:, :, 1]
    base = t @ (b * b) / (b * b).sum(axis=0)
    gain = t[:, None] - base
    delay = (gain * d * (2 * b + d)).sum(axis=0) / ((b + d) ** 2).sum(axis=0)
    slope = 2 * (gain * d * b).sum(axis=0) / (b * b).sum(axis=0)
    return dict(
        count=base,
        delay=delay,
        slope=slope,
        angle_change=angle(diff),
        angle_held=angle(blank + diff),
    )


def bearing(trace):
    gradient = trace @ UNIT / 3
    dt = np.gradient(trace[:, :, 1], axis=0)
    v = -np.einsum("tx,txy->xy", dt, gradient)
    assert np.all(v[:, 1] > 0)
    return np.arctan2(v[:, 0], v[:, 1])


def passage(raw, kernel, turns, offset=0):
    faces = FACES[:1]
    field = np.array([6])
    trial = induce(raw, faces, field, turns)
    assert np.array_equal(trial, induce(raw, faces, -field, turns))
    ref = induce(raw, faces, 0 * field, turns)
    # Each launch moves within the unchanged 352-slot exposure window.
    take = slice(offset, offset + END + 1)
    base = propagate(kernel, ref)[take] / SLOTS
    delta = propagate(kernel, trial - ref)[take] / SLOTS
    bands = {}
    for width in (260, 280, 140):
        free, y, z = (smooth(x, width) for x in (raw[take, 2], base, delta))
        direct = np.broadcast_to(free[:, None, None], y.shape)
        observed = observe(direct + y, z, free)
        observed["delay_vs_free"] = observe(direct, y + z, free)["delay"]
        aperture = smooth(raw[take, STATIONS[..., 1]], width)
        observed["bearing_held"] = bearing(aperture + y + z)
        observed["bearing_change"] = observed["bearing_held"] - bearing(aperture + y)
        bands[str(width)] = {k: v.tolist() for k, v in observed.items()}
    return bands


def run():
    raw, kernel = signal(END), green(END, FACES[:1], STATIONS)
    field = np.array(list(hold.lap(hold.UNIT).values()))
    result = passage(raw, kernel, 2)
    # Same hold and encounter schedule, later launch.
    later = np.pad(raw, ((8, 0), (0, 0)))
    verify(passage(later, green(END + 8, FACES[:1], STATIONS), 2, 8), result)
    return dict(
        period=PERIOD,
        exposure_slots=SLOTS,
        final_count=END,
        emitter_row=ROW,
        x=IMPACT.tolist(),
        magnetic_work=float(field @ field / 12),
        visibility=visibility(),
        late_offset=8,
        switched_probability=(
            (1 - visibility() ** 16 * np.cos(12 * np.array([0, 6, -1]) / KAPPA)) / 4
        ).tolist(),
        bands=result,
        one_turn=passage(raw, kernel, 1)["280"],
    )


def verify(x, y):
    if isinstance(x, dict):
        assert x.keys() == y.keys()
        for key in x:
            verify(x[key], y[key])
    else:
        np.testing.assert_allclose(x, y, rtol=1e-8, atol=1e-14)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    result = run()
    if p.parse_args().verify:
        verify(result, json.loads((HERE / "readings.json").read_text()))
        print(
            "Verified the held-source timings, signed tilts and three response windows."
        )
    else:
        print(json.dumps(result, indent=2, allow_nan=False))
