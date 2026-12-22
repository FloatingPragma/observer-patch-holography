"""Two conditional power forecasts. Neither receives any loop observations."""

import json
import numpy as np

from ..beacon import drive
from ..cycles import prices


def power(rates):
    return rates[..., 0::2] ** 2 + rates[..., 1::2] ** 2


def bands(geometry, chosen):
    vertex = abs(prices.kick_matrix(drive.reader.layout(geometry)))
    active = abs(chosen[1:-2]) @ vertex > 0
    near = (active @ vertex.T) @ vertex > 0
    return np.where(active, 0, np.where(near, 1, 2))


def predict(geom, contrast, gains, chosen, method):
    geometry = json.loads(str(geom))
    independent = method == "independent"
    x = contrast.copy()
    if method == "spacing":
        x[0] = np.nextafter(x[0], np.inf)
    advance, u, e = drive.decoder(geometry, x, independent)
    omitted, empty = u, e
    if independent:
        graph = drive.reader.layout(geometry)

        def at(link):
            return power(drive.reader.loops_and_gradient(graph, link)[0])
    else:
        graph = drive.connection.Mesh(geometry)

        def at(link):
            return power(drive.connection.channels(graph.loops(link)))

    # The links entering label t are read before that label's gain.
    # On each branch set the following gain to zero algebraically.
    blank = np.zeros_like(gains[0])
    prefix = []
    quiet = []
    branches = []
    for i, f in enumerate(gains):
        if i == len(gains) - 1:
            prefix.append(at(u))
            quiet.append(at(omitted))
            break
        if 1 <= i < len(gains) - 2:
            t = []
            for g in (f, f - chosen[i]):
                _, v, w = advance(u, e, g)
                rate, v, _ = advance(v, w, blank)
                t.append((power(rate), at(v)))
            branches.append(t)
        rate, u, e = advance(u, e, f)
        prefix.append(power(rate))
        back, omitted, empty = advance(omitted, empty, blank)
        quiet.append(power(back))
    return dict(
        path=np.asarray(prefix), omit=np.asarray(quiet), toggles=np.asarray(branches)
    )
