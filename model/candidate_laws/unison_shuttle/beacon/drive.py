"""Read one measured drive from either receiver and predict held detector columns."""

from hashlib import sha256
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import shortest_path

from ...chime import ports
from ...unison_loom import connection, reader
from ...unison_weave import law as weave
from ..cycles import paths
from ..transit import surveys, audit_phase

HERE = Path(__file__).parent
FIRST, LAST = 562, 750
VARIANTS = ("recorded", "omit", "advance", "delay")
SURVEY = "3076ce8a097356f3e9c6c7c7156127599c84913d3aa77476bb1ac37ae886a716"


def extract(root, receiver):
    info, tape, digest = surveys.open_survey(root, receiver)
    if digest != SURVEY:
        raise ValueError("wrong L3 history")
    if receiver == 0:
        layout, _, _, u, _, x = paths.arrangements(info, tape["lab"])
        f = x[: LAST - 1] - u[: LAST - 1]
    elif receiver == 1279:
        layout = reader.layout(info)
        _, g, _, _ = audit_phase.census(info, tape)
        f = g[: LAST - 1]
    else:
        raise ValueError("unverified receiver")
    (edge,) = np.flatnonzero((layout.pair == [0, 3]).all(1))
    assert edge == 964 and f[FIRST - 2, edge] == 0 and f[FIRST - 1, edge] == -1
    assert tape["lab"][FIRST - 1, 0, 0] == 3
    # Whitelist the geometry, initial difference and measured signed currents.
    geometry = {
        k: info[k] for k in ("level", "faces", "neighbors", "partners", "ballots")
    }
    source = (
        geometry,
        (tape["lo"][0] - tape["hi"][0]).copy(),
        np.array(f, dtype="<i2", copy=True),
        int(edge),
    )
    rows = slice(FIRST, LAST)
    return source, (
        (tape["lo"][rows] + tape["hi"][rows]) / 2,
        tape["rate"][rows].copy(),
    )


def addresses(geometry, edge):
    layout = reader.layout(geometry)
    ends = np.empty((len(layout.pair), 2), int)
    for e, (i, j) in enumerate(layout.pair):
        ends[e] = sorted(set(geometry["faces"][i]) & set(geometry["faces"][j]))
    links = csr_matrix(
        (np.ones(len(ends)), ends.T), shape=(layout.corners, layout.corners)
    )
    radial = (
        shortest_path(links, directed=False, unweighted=True, indices=ends[edge])
        .min(0)
        .astype(int)
    )
    return (
        ends,
        radial[ends].min(1),
        radial,
        (layout.pair == 0).any(1),
        np.isin(np.arange(layout.corners), geometry["faces"][0]),
    )


def driven(f, edge, model, source=FIRST):
    x = f.copy()
    if model != "recorded":
        impulse = x[source - 1, edge]
        x[source - 1, edge] = 0
        if model in ("advance", "delay"):
            x[source - 2 if model == "advance" else source, edge] += impulse
        elif model != "omit":
            raise ValueError("unknown filter")
    return x


def decoder(geometry, contrast, independent):
    if independent:
        graph = reader.layout(geometry)
        links = reader.pulses(ports.H[graph.port], np.sqrt(reader.S) * contrast / 2)

        def advance(u, e, f):
            rate, grad = reader.loops_and_gradient(graph, u)
            out = e + f[:, None, None] * reader.Y - reader.H * grad
            return rate, u @ reader.drift(out), out
    else:
        graph = connection.Mesh(geometry)
        port = weave.setup(geometry)[-1]
        c = np.expm1(1j * (np.sqrt(connection.S) * contrast / 2))[:, None, None]
        links = np.eye(5) + c * ports.P[port] + c.conj() * ports.Q[port]

        def advance(u, e, f):
            rings, grad = graph.evaluate(u)
            v, y = graph.step(u, e, f, grad)
            return connection.channels(rings), v, y

    return advance, links, np.zeros_like(links)


def forecasts(source, independent, start=FIRST, stop=LAST, *, drives=None):
    geometry, contrast, f, edge = source
    advance, u, e = decoder(geometry, contrast, independent)
    # Start the branches just before a possible one-write advance.
    for i in range(start - 2):
        _, u, e = advance(u, e, f[i])

    def branch(x):
        link, el = u, e
        magnetic, electric = [], []
        for i in range(start - 2, stop):
            if i >= start:
                electric.append(connection.central(el))
            if i == stop - 1:
                if independent:
                    rate = reader.loops_and_gradient(reader.layout(geometry), link)[0]
                else:
                    rate = connection.channels(connection.Mesh(geometry).loops(link))
            else:
                rate, link, el = advance(link, el, x[i])
            if i >= start:
                magnetic.append(rate)
        return np.array(electric), np.array(magnetic)

    if drives is None:
        drives = {key: driven(f, edge, key, start) for key in VARIANTS}
    return {key: branch(x) for key, x in drives.items()}


def digest(source):
    _, contrast, flux, edge = source
    return dict(
        contrast=sha256(contrast.astype("<f8").tobytes()).hexdigest(),
        current=sha256(flux.tobytes()).hexdigest(),
        edge=edge,
    )
