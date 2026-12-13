"""Translate each complete signed nine by one link and compare its centre."""

from itertools import pairwise
import json

import numpy as np

from ...dynamics import RATE, Sector, _layers
from ...research.contact_price import release as source
from ...research.free_records.box import cli

STOPS = 16


def chart(mounted=False):
    seats, leg = source.path(mounted)
    info, _ = source.source(mounted)
    path = seats[-10:]
    edges = list(pairwise(path))
    data = json.loads(
        (source.camera.HERE.parents[1] / "row_04" / "phase-aperture.json").read_bytes()
    )
    levels = {(u, v): p for u, v, p, *_ in data["gateways"] if p}
    ranks = [levels[tuple(sorted(e))] for e in edges]
    order = sorted(range(9), key=ranks.__getitem__)
    groups = _layers([edges[j] for j in order])
    return dict(
        manifest_sha256=info["manifest_sha256"],
        enrollment_sha256=info["enrollment_sha256"],
        positions=path,
        parked=leg,
        priorities=ranks,
        layers=[[order[k] for k in group] for group in groups],
    )


def prepare(p):
    # Reuse all balanced, colour-resolved names. The companion stays outside.
    names = [w[:-1] for w in source.words() if w[-1] == 4 + p]
    labels = np.array(names, dtype=np.int16)
    tensor = source.signed(p)
    coeff = np.array([tensor.get(w, 0) for w in names]) / np.sqrt(7776)
    states = np.vstack([np.insert(labels, j, 0, axis=1) for j in range(10)])
    stride = 6 ** np.arange(9, -1, -1)
    sort = np.argsort(states @ stride)
    states = states[sort]
    codes = states @ stride
    assert len(states) == 226800 and np.all(np.diff(codes) > 0)
    # Left packet, right packet. The latter has its vacancy at site zero.
    launch = np.zeros((10, len(labels), 2), dtype=complex)
    launch[9, :, 0] = coeff
    launch[0, :, 1] = coeff
    return states, codes, stride, sort, launch.reshape(-1, 2)[sort]


def detector(v, inverse):
    ordered = v[inverse].reshape(10, -1, 2)
    left, right = ordered[:, :, 0], ordered[:, :, 1]
    base = (np.sum(abs(left) ** 2, axis=1) + np.sum(abs(right) ** 2, axis=1)) / 2
    cross = np.sum(left.conj() * right, axis=1)
    # z = 1, -1, i, -i. Launch (L + z R)/sqrt(2).
    ports = base + (np.array([1, -1, 1j, -1j])[:, None] * cross).real
    assert min(ports.ravel()) > -1e-14
    np.testing.assert_allclose(ports.sum(axis=1), 1, atol=2e-12, rtol=0)
    return ports


def response(ports, contiguous=False):
    # Centre relative to path midpoint, summed over the nine occupied sites.
    centre = (4.5 - np.arange(10)) / 9
    if contiguous:
        centre[1:-1] = 0
    centres = np.asarray(ports) @ centre
    return (centres[0] - centres[1] + 1j * (centres[3] - centres[2])) / 2


def history(p, layers, stops=STOPS):
    states, codes, stride, sort, v = prepare(p)
    inverse = np.argsort(sort)
    launch = v.copy()
    cuts = np.cumsum(np.asarray(source.Q)[states], axis=1)
    assert np.all(cuts[:, -1] == 3 * p)
    phases = np.exp(-1j * (cuts**2).sum(axis=1) / 108)[:, None]
    gates = [source.block(k, RATE, states, stride, codes, cuts) for k in range(9)]
    rows = []
    for t in range(stops + 1):
        ports = detector(v, inverse)
        x = response(ports)
        # Separately project on the two intact signed launches, retaining failures.
        overlap = launch.conj().T @ v
        arm = np.array([1, -1, 1j, -1j])
        signed = abs(overlap[:, 0] + arm[:, None] * overlap[:, 1]) ** 2 / 2
        signed_centre = signed @ [-0.5, 0.5]
        y = (
            signed_centre[0]
            - signed_centre[1]
            + 1j * (signed_centre[3] - signed_centre[2])
        ) / 2
        rows.append(
            dict(
                count=t,
                vacancy=ports.tolist(),
                signed_returns=signed.tolist(),
                real=float(x.real),
                imaginary=float(x.imag),
                size=float(abs(x)),
                contiguous=float(abs(response(ports, True))),
                retained=float(abs(y)),
            )
        )
        if t == stops:
            break
        v *= phases
        for k in layers[t % len(layers)]:
            stay, swap, idx = gates[k]
            v = stay * v + (swap * v)[idx]
    return rows


def calibration(guide):
    slots = guide["positions"]
    edges = list(pairwise(slots))
    order = np.argsort(guide["priorities"])
    sector = Sector(
        [edges[k] for k in order],
        dict.fromkeys(slots, 4) | {slots[-1]: 0},
        [0] * len(edges),
    )
    place = np.array([slots.index(sector.owners[w.index(0)]) for w in sector.words])
    assert place[0] == 9
    k = np.argsort(place)
    v = sector.launch()
    r = np.eye(10)[k[0]]
    readings = []
    for t in (8, 9, 10, 11, 13):
        ports = np.array(
            [
                abs(sector.evolve(t, (v + z * r) / np.sqrt(2))[k]) ** 2
                for z in (1, -1, 1j, -1j)
            ]
        )
        readings.append(
            dict(count=t, vacancy=ports.tolist(), size=float(abs(response(ports))))
        )
    return readings


def read(mounted=False):
    guide = chart(mounted)
    return dict(
        chart=guide,
        neutral=calibration(guide),
        N=history(0, guide["layers"]),
        P=history(1, guide["layers"]),
    )


if __name__ == "__main__":
    cli(read, __file__)
