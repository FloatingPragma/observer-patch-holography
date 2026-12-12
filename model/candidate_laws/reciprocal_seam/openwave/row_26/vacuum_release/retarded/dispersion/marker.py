"""Verify the marker-controlled exchange and a direct all-contact speed read."""

import itertools
from math import pi
from pathlib import Path
import json
import argparse
import numpy as np
from ..clock_pair.shield import kinetic as k
from ..clock_pair.meter import meter as m

HERE = Path(__file__).resolve().parent
NEAR = (-1, 2)
FAR = (-2, 4)
CORRIDOR = (FAR, (-1, 5), (-2, 7), (-1, 8), (1, 7), (2, 5), (4, 4), (5, 2), (4, 1))


def check_control(chis, exposure):
    # Mark the detector reference colour (control 0). The other colour
    # (control 1) reverses the signed part on the second half.
    _, basis, sign, echo = m.controls()
    z, d = m.local(1, sign), m.local(1, echo)
    s = m.exchange(1, chis[1])
    h = m.turn(m.exchange(0, chis[0]), pi / 2)
    u = d.conj().T @ h @ d @ h
    route = s @ u @ s @ u
    half = m.turn(s, exposure / 2)
    gate = route @ z @ half @ z @ half @ route
    W = m.input_map(basis)
    phase = 4 * chis[1]
    order = np.array([[0, np.exp(1j * phase)], [np.exp(-1j * phase), 0]])
    on = np.cos(exposure / 2) * np.eye(2) + 1j * np.sin(exposure / 2) * order
    target = np.eye(8, dtype=complex)
    target[:4, :4] = np.kron(np.eye(2), on)
    return float(np.max(np.abs(gate @ W + np.exp(-0.5j * exposure) * W @ target)))


def verify_route():
    assert NEAR in k.neighbours(FAR)
    assert NEAR in k.neighbours(k.PATH[1])
    assert CORRIDOR[-1] in k.neighbours(k.PATH[2])
    assert all(b in k.neighbours(a) for a, b in itertools.pairwise(CORRIDOR))
    assert not set(CORRIDOR) & set(k.PATH)
    # The control comes back unchanged on both orders. A full swap
    # down the path and back erases each temporary electric write.
    for tag in (1, 2):
        for case in itertools.product((2, 4, 5), repeat=3):
            inputs = [tag, *case, 4, 2, 4, 2, 2]
            stock = inputs.copy()
            changes = [0] * (len(stock) - 1)
            for i in [*range(len(changes)), *reversed(range(len(changes)))]:
                swap = k.swap_term(stock[i], stock[i + 1])
                changes[i] += swap.flux
                stock[i : i + 2] = swap.left, swap.right
            assert stock == inputs and not any(changes)


def release():
    sites, edges, extra = k.inventory()
    bridge = [sites.index(z) for z in (NEAR, FAR)]
    assert tuple(sorted(bridge)) in edges
    # Use identical background colours and rotate the global basis to
    # make the travelling colour the first one. The swaps are covariant.
    base = [k.r.LOWER, k.r.BLUE, k.r.BLUE, k.r.LOWER]
    stock = []
    for near, far in itertools.product((0, 1), repeat=2):
        w = base + [k.r.BLUE if x == k.GREEN else x for x in extra]
        if near:
            w[0], w[1] = w[1], w[0]
        if far:
            w[2], w[3] = w[3], w[2]
        for i in bridge:
            v = w.copy()
            v[i] = k.r.RED
            stock.append(tuple(v))
    # After an arbitrary history, only the bridge can move the mark
    # without leaving the two addresses. This includes the double flip.
    x = np.array([k.axial(sites[w.index(k.r.RED)]) for w in stock])
    H = np.zeros((8, 8))
    for i, word in enumerate(stock):
        for (end, current), a in k.paths(word, edges).items():
            if end in stock:
                j = stock.index(end)
                if x[i] != x[j]:
                    assert not any(current)
                    H[j, i] += a
    np.testing.assert_allclose(H, np.kron(np.eye(4), [[0, -0.5], [-0.5, 0]]))
    Z = np.diag(x)
    V = 1j * (H @ Z - Z @ H)
    packet = np.array([1.0, 1.0]) / np.sqrt(2)
    recoil = []
    for kick in (0, pi, -pi, 2 * pi):
        p = np.exp(1j * x[:2] * kick) * packet
        recoil.append(
            dict(
                k=kick,
                extra_work=float((p.conj() @ H[:2, :2] @ p).real + 0.5),
                speed=float((p.conj() @ V[:2, :2] @ p).real),
            )
        )
    return dict(edges=len(edges), locations=x[:2].tolist(), recoil=recoil)


def run():
    verify_route()
    err = max(
        check_control(pair, b)
        for pair in ((0, 0), (-0.37, 0.22), (0.5, 0.8))
        for b in (0, 0.63, pi / 2, pi, 3 * pi)
    )
    assert err < 1e-12
    return dict(controls=15, tolerance=1e-12, path=CORRIDOR, **release())


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    if p.parse_args().verify:
        expected = json.loads((HERE / "marker.json").read_text())
        actual = json.loads(json.dumps(run()))
        for a, b in zip(expected.pop("recoil"), actual.pop("recoil"), strict=True):
            for key in a:
                assert abs(a[key] - b[key]) < 1e-12
        assert actual == expected
        print("Verified the transfer paths, conditional gate and release.")
    else:
        print(json.dumps(run(), indent=2, allow_nan=False))
