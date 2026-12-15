"""Two local choices time a charged round trip on the Level 4 apparatus."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import send_line as send
from .meter import EPS, bounds, iv, probability

m = send.m


def round_trip(a, wait, sweep, rho, distance):
    """The remote observer records occupancy or lets both alternatives interfere."""
    j = 2*distance
    leg = np.linalg.matrix_power(sweep, distance)
    back = (a @ leg @ wait)[0]
    rows = []
    for phase in (-1j, 1j):
        launch = leg @ wait[:, :2] @ np.diag([phase, 1])
        incident = launch @ rho @ launch.conj().T
        recorded = incident.copy()
        recorded[j, :] = recorded[:, j] = 0
        recorded[j, j] = incident[j, j]
        rows.append([incident[j, j].real,
                     (back @ incident @ back.conj()).real,
                     (back @ recorded @ back.conj()).real])
    return np.round(rows, 11).tolist()


def limits(rows, distance, inertia, shift):
    """Test a shared translation ruler and causal speed without specifying either unit."""
    if distance not in (1, 2, 3) or np.shape(rows) != (2, 3):
        raise ValueError("Expected two choices on the four-cell guide")
    (p, off, on), (q, _, _) = [list(map(probability, row)) for row in rows]
    if (p-q).a <= 0 or abs(off-on).a <= 0:
        raise ValueError("Missing outward or return signal")
    counts = 4*distance+3
    speed = iv.mpf(4*distance)/counts
    price = iv.mpf(inertia)*speed**2/2
    return dict(counts=counts, speed_floor=bounds(speed)[0],
                rest_floor=bounds(price)[0], factor=bounds(price/iv.mpf(shift))[0])


def experiment(row, layers, rate=m.RATE):
    f = row["field"]
    _, half = m.flight(f, -3-f, layers[:1], rate=rate)
    _, both = m.flight(f, -3-f, layers, rate=rate)
    a, wait = [half(0, k)[1:9, 1:9] for k in (1, 0)]
    sweep = both(0, 1)[1:9, 1:9]
    launch = send.controller(a[:2, :2], wait[:2, :2], row["waits"])
    v = launch[:, row["lower_start"]]
    rho = send.age(a[:2, :2], np.outer(v, v.conj()))
    return [round_trip(a, wait, sweep, rho, n) for n in (1, 2, 3)]


def read(mounted=False):
    files = ("source_push", "send_line", "single_end")
    raw = [Path(__file__).with_name(k+".json").read_bytes().replace(b"\r\n", b"\n")
           for k in files]
    hashes = {k: sha256(v).hexdigest() for k, v in zip(files, raw, strict=True)}
    source, launches, clock = map(json.loads, raw)
    layers = m.visits(m.waves.wiring(mounted))
    assert hashes["source_push"] == launches["charge_sha256"]
    assert source["visits"] == layers and source["path"] == clock["holders"] == list(m.PATH)
    assert source["manifest_sha256"] == launches["manifest_sha256"] == clock["manifest_sha256"] == m.step.PIN
    panels = []
    for launch, push, hold in zip(launches["panels"], source["panels"], clock["panels"], strict=True):
        assert push["field"] == launch["field"] == hold["field"]
        assert push["strict"] == hold["strict"]
        inertia = send.push.estimate(push["blank"], push["readings"])["inertia"]
        shift = hold["ends"]["receiver"]["mean"]
        trials = []
        for n, rows in enumerate(experiment(launch, layers), 1):
            trials.append(dict(receiver=m.PATH[8+2*n], rates=rows,
                               **limits(rows, n, inertia, shift)))
        panels.append(dict(field=launch["field"], trials=trials))
    return dict(release=source["release"], seed=source["seed"], level=4,
                manifest_sha256=m.step.PIN, inputs=hashes, sender=m.PATH[8],
                resolution=EPS, panels=panels, electron_rest_energy=None)


if __name__ == "__main__":
    m.cli(read, __file__)
