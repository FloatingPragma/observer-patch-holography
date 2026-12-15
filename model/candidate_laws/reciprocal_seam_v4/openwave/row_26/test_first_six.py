"""Independent first-reception transmissions on the six ABCD station pairs."""

from itertools import combinations
import json

import numpy as np
import pytest

from ... import charts
from . import spot_metric as s

SIDES = ("ACEFG", "BDHI")
LINKS = ("AB", "AC", "AD", "BC", "BD", "CD")
Q = 1 / np.sqrt(5)


def registered():
    data = json.loads(s.reg.OUT.read_bytes())
    s.reg.verify(data)
    ports = {}
    for site, record in zip("ABCDEFG", data["records"], strict=True):
        for p in record["slots"]:
            if p["rank"]:
                peer = s.NAMES[s.IDS.index(p["neighbour"])]
                ports[site + peer] = p["port"]
                ports[peer + site] = p["opposite"]
    assert set(s.PAIRS) == {e for e in ports if e[0] < e[1]}
    case = s.Sector(
        [tuple(map(s.sid, e)) for e in s.PAIRS],
        dict.fromkeys(s.IDS, 1),
        [3, 4, -1, -1, 6, 8, -1, 1],
    )
    assert tuple(tuple(s.PAIRS[j] for j in layer) for layer in case.layers) == s.LAYERS
    assert dict(zip(case.owners, case.exterior, strict=True)) == {
        v: 9 * int(v == s.sid("H")) for v in s.IDS
    }
    return ports


def first(sender, receiver):
    # Start immediately before the first edge towards the target.
    way = 1 if sender < receiver else -1
    hop = {sender, chr(ord(sender) + way)}
    start = next(
        t for t, layer in enumerate(s.LAYERS) if any(set(e) == hop for e in layer)
    )
    reached = {sender: []}
    for t in range(start, start + 10):
        for e in s.LAYERS[t % 5]:
            if not reached.keys() & set(e):
                continue
            i, j = e if e[0] in reached else e[::-1]
            if j in reached:
                # A reunion cannot be traced by a one-path marginal.
                reached[i] = reached[j] = None
                continue
            route = reached[i]
            assert route is not None
            reached[j] = route + [(i + j, True)]
            reached[i] = route + [(i + j, False)]
        if receiver in reached:
            break
    assert receiver in reached and reached[receiver] is not None
    return start, t + 1, past_cone(receiver, start, t + 1), reached[receiver]


def past_cone(receiver, start, cut):
    past = {receiver}
    for k in reversed(range(start, cut)):
        for e in s.LAYERS[k % 5]:
            if past & set(e):
                past.update(e)
    return past


def test_causal_cuts():
    registered()
    assert LINKS == tuple(i + j for i, j in combinations("ABCD", 2))
    for forward, cuts in [(True, [3, 6, 7, 1, 2, 2]), (False, [3, 3, 8, 1, 6, 2])]:
        for edge, cut in zip(LINKS, cuts, strict=True):
            _, end, past, _ = first(*(edge if forward else edge[::-1]))
            assert end == cut and "H" not in past
    # The cut-one version starts the colour lottery before the first CD.
    result = {
        x: min(t for t in range(2, 19) if {"G", "H"} <= past_cone(x, 1, t))
        for x in "ABCD"
    }
    assert result == dict(D=9, C=12, B=16, A=18)


def distance(ports, side, link, flip):
    *_, visits = first(*(link if side == SIDES[0] else link[::-1]))
    plus = charts.booked_generators()[:, :3, :3]
    rho = np.broadcast_to(plus, (12, 12, 3, 3))
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    gate = (np.eye(9) + 1j * swap) / (1 + 1j)
    for edge, advance in visits:
        send = edge[0] in side
        p = ports[edge if send else edge[::-1]]
        q = s.reg.PAIR[p]
        angle = np.pi / 6 * (-1 if flip and set(edge) == set("CD") else 1)
        r = (charts.pulse(q, -angle) @ charts.pulse(p, angle))[:3, :3]
        turns = np.array([np.linalg.matrix_power(r, i) for i in range(12)])
        pulse = np.array(
            [np.kron(v, np.eye(3)) if send else np.kron(np.eye(3), v) for v in turns]
        )
        u = (pulse.conj().swapaxes(-1, -2) @ gate @ pulse)[:, None]
        pair = np.kron(rho, np.eye(3) / 3)
        evolved = (u @ pair @ u.conj().swapaxes(-1, -2)).reshape(12, 12, 3, 3, 3, 3)
        a = 2 if advance else 3
        rho = np.trace(evolved, axis1=a, axis2=a + 2)
    signs = np.einsum("mkij,kji->m", rho, plus - plus.conj()).real / 12
    assert signs[0] == pytest.approx(2.0 ** (-len(visits)), abs=1e-14)
    modes = np.fft.fft(signs / signs[0]) / 12
    assert max(abs(modes[4:9])) < 1e-13
    return 3 * sum(n * n * modes[n].real for n in range(1, 4))


@pytest.mark.parametrize("side", SIDES)
def test_area_and_booking_control(side):
    ports = registered()
    for flip in (False, True):
        values = [distance(ports, side, e, flip) for e in LINKS]
        q = -Q if flip else Q
        expected = [1, 2 + 2 * Q, 1 if flip else 5 + 4 * Q, 1, 2 + 2 * q, 1]
        np.testing.assert_allclose(values, expected, rtol=0, atol=1e-12)
        assert np.dot(values, [1, 1, -1, -1, 1, 1]) == pytest.approx(
            4 if flip else 0, abs=1e-12
        )
