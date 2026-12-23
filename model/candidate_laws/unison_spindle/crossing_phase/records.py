"""Reconstruct the crossing experiments from matched receiver packages."""

from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np

from ...spindle_projection import replay
from ...unison_loom import archive_math, connection
from .. import clock, split_clock
from ..relative_orientation import panel
from ..separated_charge import measure

LAWS = ("spindle", "loom")


def pinned(module):
    return json.loads(Path(module.__file__).with_name("measured.json").read_bytes())[
        "pins"
    ]


def matched(orientation, projection):
    yield from measure.matched(panel.deliveries(orientation, pinned(panel)))
    rows = {}
    for key in replay.KEYS:
        rows[key], data = replay.matched(projection, key)
        yield key, *data["spindle"], data["loom"][2]
    if replay.manifests(rows) != pinned(replay):
        raise ValueError("unrecognized projection panel")


def route(info, tape, signs):
    """Through departure, across link and after arrival. Empty tail is identity."""
    rows = split_clock.tickets(info, signs)
    rows = rows[rows["write"] >= 2]
    mesh = clock.reader.layout(info)
    links = connection.Mesh(info)
    np.testing.assert_array_equal(mesh.pair, links.ends)
    left, right = mesh.pair.T
    code = clock.sphere._codes(info).reshape(mesh.n, -1, 3).astype(int)
    edge = np.empty((mesh.n, 3), int)
    edge[left, mesh.slot[:, 0]] = edge[right, mesh.slot[:, 1]] = np.arange(len(left))
    contrast = tape["lo"] - tape["hi"]
    link = connection.turns(mesh.port, contrast[0])
    electric = np.zeros_like(link)
    start, stop = rows["origin"], rows["end"]
    found = (
        mesh.pair[edge[start], (start[:, None] == left[edge[start]]).astype(int)]
        == stop[:, None]
    )
    if not (found.sum(1) == 1).all():
        raise ValueError("nonadjacent endpoints")
    takeoff = found.argmax(1)
    seam = edge[start, takeoff]
    landing = mesh.slot[seam, (stop == right[seam]).astype(int)]
    before = np.broadcast_to(np.eye(5, dtype=complex), (len(rows), 5, 5)).copy()
    after = before.copy()
    across = np.empty_like(before)
    for t in range(1, int(rows["write"].max(initial=1))):
        word = code[left, t - 1, mesh.slot[:, 0]]
        link, electric = links.step(link, electric, word // 3 % 3 - word // 27)
        indices = np.flatnonzero(rows["write"] == t + 1)
        if len(indices) == 0:
            continue
        pulse = connection.turns(mesh.port, contrast[t])
        for r in indices:
            i, j = start[r], stop[r]
            for e in edge[i, : takeoff[r] + 1]:
                before[r] = (pulse[e] if i == left[e] else pulse[e].conj().T) @ before[
                    r
                ]
            e = seam[r]
            across[r] = link[e] if i == left[e] else link[e].conj().T
            for e in edge[j, landing[r] + 1 :]:
                after[r] = (pulse[e] if j == left[e] else pulse[e].conj().T) @ after[r]
    return rows, takeoff, landing, before, across, after


def spectrum(rows, u, link, tail):
    """Order the low bits by opening, sending, receiving and readout."""
    p = split_clock.SPLIT
    terms = np.empty((len(rows), 17), complex)
    for i, a in enumerate(p):
        for j, b in enumerate(p):
            first = link[:, :3, :3] @ b @ u[:, :3, :3] @ a
            for k, c in enumerate(p):
                last = tail[:, :3, :3] @ c @ first
                for l, d in enumerate(p):
                    terms[:, 8 * i + 4 * j + 2 * k + l] = (d @ last)[:, 0, 0] / 2
    terms[:, 16] = (tail @ link @ u)[:, 3, 3] * np.where(rows["end"] % 2, -1j, 1) / 2
    return terms


def reduce_terms(terms):
    """Set the receiving rotation to zero for the three-stage question."""
    low = terms[:, :16].reshape(-1, 4, 2, 2).sum(axis=2)
    return np.column_stack((low.reshape(-1, 8), terms[:, 16]))


def comparison(data, info, tape, signs):
    rows, _, _, before, across, after = data
    other, u, v = split_clock.factors(info, tape, signs)
    keep = other["write"] >= 2
    np.testing.assert_array_equal(rows, other[keep])
    old = split_clock.spectrum(rows, u[keep], v[keep])
    new = spectrum(rows, before, across, after)
    return new, float(np.max(abs(old - reduce_terms(new)), initial=0))


def collect(orientation, projection, kernel):
    blocks = []
    error = 0.0
    with archive_math.arithmetic(kernel):
        for k, (key, info, tape, s, c) in enumerate(matched(orientation, projection)):
            data = route(info, tape, s)
            rows, departure, arrival = data[:3]
            terms, delta = comparison(data, info, tape, s)
            error = max(error, delta)
            indices = (rows["write"] - 1, rows["end"])
            if not (c[indices] != 0).all():
                raise ValueError("missing Loom detector")
            blocks.append(
                dict(
                    booking=np.repeat(key, len(rows)),
                    write=rows["write"],
                    source=rows["origin"],
                    end=rows["end"],
                    departure=departure,
                    arrival=arrival,
                    mark=rows["opening"],
                    spindle=rows["plus"],
                    loom=c[indices] > 0,
                    terms=terms,
                )
            )
            if k % 32 == 0:
                print(k, key, error, flush=True)
    return dict(
        max_difference=error,
        **{name: np.concatenate([b[name] for b in blocks]) for name in blocks[0]},
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    for name in ("orientation", "projection", "kernel", "output"):
        cli.add_argument(name, type=Path)
    opt = cli.parse_args()
    np.savez(opt.output, **collect(opt.orientation, opt.projection, opt.kernel))
