"""Stationary optical transfer of the equal-cost four-stock doublet."""

import argparse
from itertools import permutations
import json
from pathlib import Path
import networkx as nx
import numpy as np

from .....electric import CHARGE_THIRDS, swap_term
from ....receipts import matches
from ...pentagon_light.atlas import neighbours
from ..measure import (
    Detector,
    Survey,
    Modes,
    KAPPA,
    receipt,
    FACES,
    rim,
    require,
    rounds,
    SCALE,
)

HERE = Path(__file__).resolve().parent
OWNERS = [256, 512, 768, 1024]
WORDS = [[1, 5, 2, 3], [1, 2, 5, 3]]
WINDOW = 48
SPAN = 38
OFFSET = 8


def launch(det, face):
    """Return a colour along its approach path after circling the sender."""
    graph = nx.Graph(det.s.full.seams)
    graph.remove_nodes_from(OWNERS[1:])
    cycle = [a for a, _ in rim(det.s, face)]
    path = nx.shortest_path(graph, OWNERS[0], min(cycle))
    route = path + cycle[:0:-1] + path[::-1]
    target = det.ch.C[:, det.faces[face]].toarray().ravel()
    for word in WORDS:
        for walk, sign in ((route, 1), (route[::-1], -1)):
            stock = np.zeros(len(det.s.g), dtype=int)
            stock[OWNERS] = word
            drive = np.zeros(det.ch.S)
            for a, b in zip(walk, walk[1:]):
                require(stock[a] == 1 and stock[b] == 0, "Vacant tour")
                t = swap_term(stock[a], stock[b])
                stock[a], stock[b] = t.left, t.right
                drive[det.idx[tuple(sorted((a, b)))]] += t.flux * np.sign(b - a)
            require(
                stock[OWNERS].tolist() == word and np.array_equal(drive, sign * target),
                "Tour",
            )
    return route, target


def source(det, m):
    t = swap_term(5, 2)
    k = np.zeros(det.ch.S)
    require((t.left, t.right, t.flux) == (2, 5, 4), "Swap")
    k[det.idx[512, 768]] = t.flux
    q = np.zeros((len(det.s.g), 2))
    q[OWNERS] = np.array(CHARGE_THIRDS)[WORDS].T
    minima = m.D.T @ m.solve.solve(q[1:])
    np.testing.assert_allclose(m.D @ k, q[1:, 1] - q[1:, 0], atol=1e-12)
    costs = (minima**2).sum(axis=0)
    require(abs(costs[0] - costs[1]) < 1e-11, "Nonstationary source")
    # A swap with nonzero write can contribute a linear optical signal
    # only if both its endpoints in word space are present initially.
    words = set()
    for a, b, c in permutations([1, 2, 3]):
        words.update([(a, 5, b, c), (a, b, 5, c)])
    for w in words:
        exits = []
        for j, a in enumerate(OWNERS):
            for b in det.s.g[a]:
                if b not in OWNERS or b < a:
                    continue
                y = list(w)
                idx = OWNERS.index(b)
                v = swap_term(y[j], y[idx])
                y[j], y[idx] = v.left, v.right
                if v.flux and tuple(y) in words:
                    exits.append((a, int(b)))
        require(exits == [(512, 768)], "Other coherent current")
    return k, costs


def evolve(det, ports, E, impulses=None):
    """First impulse at launch. Additional electric writes precede the next c2 link."""
    B = np.zeros((det.ch.F, E.shape[1]))
    out = [B[ports]]
    for n in range(SPAN):
        if impulses is not None:
            E += impulses(n)
        det.step.step(E, B)
        out.append(B[ports])
    return np.stack(out)


def probability(rot, d, sign):
    """Balanced exposure. Read the final R population, with no field selection."""
    # The R packet is rot, the exchanged L packet is rot+d with its Weyl phase.
    right = rot
    moved = rot + d
    phase = -(rot.imag @ d)
    inner = np.sum(moved.conj() * right, axis=1)
    z = np.exp(-np.sum(abs(right - moved) ** 2, axis=1) / 2 + 1j * (inner.imag - phase))
    # Output in the two-dimensional field span in the outgoing R sector.
    a = (1j + sign * z) / 2
    b = sign * np.sqrt(np.maximum(0, 1 - abs(z) ** 2)) / 2
    return abs(a) ** 2 + abs(b) ** 2


def crossings(seq):
    """First three positive-to-negative crossings. Each channel is read separately."""
    times = []
    for r in np.asarray(seq).T:
        n = np.flatnonzero((r[:-1] > 0) & (r[1:] < 0))[:3]
        require(len(n) == 3, "Ambiguous crossing")
        times.append(n + r[n] / (r[n] - r[n + 1]))
    return np.array(times)


def bearing(times):
    return np.exp(1j * np.arange(6) * np.pi / 3) @ times[1:]


def read(pair):
    t = np.array([crossings(y) for y in pair])
    require(np.array_equal(np.floor(t[0]), np.floor(t[1])), "Integer crossing switch")
    a, b = (bearing(x) for x in t)
    delta = t[0, 0] - t[1, 0]
    return dict(
        times=t[:, 0].round(10).tolist(),
        lag=delta.round(10).tolist(),
        bearing=np.angle([a, b], deg=True).round(9).tolist(),
        turn=np.angle(a / b, deg=True).round(9).tolist(),
    )


def trigger(det, pair, blank, rx, tx):
    """Time from the first mark to a pre-calibrated falling threshold."""
    n = np.flatnonzero((blank[:-1] > 0) & (blank[1:] < 0))[0]
    level = rounds(blank[n])
    hits = []
    for beam in pair[:, :, 0]:
        a = int(np.flatnonzero(beam > 1e-7)[0])
        b = int(
            1
            + np.flatnonzero((beam[1:] < level / SCALE) & (beam[:-1] > level / SCALE))[
                0
            ]
        )
        require(a == 6 and abs(beam[n] - level / SCALE) > 1e-7, "Unresolved")
        hits.append(dict(start=a, stop=b, hand=det.hand(rx, tx, a, b)))
    return dict(level=int(level), hits=hits)


def forecast(D, pilot, launch, rx, native, echo):
    """Forecast uses the unit-swap readings and dark odd energies, never modes."""
    g0 = pilot[:, launch, 0]
    incoming = native * g0
    incoming[1:] += echo * g0[:-1]
    return np.column_stack(
        [
            -D * np.convolve(np.sin(incoming / KAPPA), g)[: SPAN + 1]
            for g in pilot[:, rx].T
        ]
    )


def run():
    det = Detector(Survey(4))
    site = [[f, *neighbours(det.s, f)] for f in FACES]
    ports = np.array([[det.faces[x] for x in row] for row in site])
    require(np.all(det.ch.area("corners")[ports] == 1), "Area")
    routes, drive = zip(*(launch(det, f) for f in FACES))
    modes = Modes(det)
    k, costs = source(det, modes)
    field = evolve(det, ports, np.column_stack([k, *drive]))
    pilot = rounds(field[:, :, :, 0])

    def displacement(x):
        return ((det.ch.C.T @ x) @ modes.faces) / modes.factor

    d = displacement(k)
    D = np.exp(-(d @ d) / 2)
    dark = rounds((1 + np.array([1, -1]) * D) / 2)
    gap = (dark[0] - dark[1]) / SCALE
    angles = np.arange(SPAN + 1)[:, None] * modes.theta
    rows = []
    for i in range(2):
        j = 1 - i
        # The source arms start in their separate minima. Both receive the
        # same propagating displacement. Compare first and second traversals.
        for loops, echo in [(1, 0), (2, 0), (1, -1)]:
            rot = loops * displacement(drive[i]) * np.exp(-1j * angles)
            rot[1:] += echo * displacement(drive[i]) * np.exp(-1j * angles[:-1])
            probs = np.column_stack(
                [probability(rot, r * d, s) for s in [-1, 1] for r in [1, -1]]
            )
            delta = probs - 0.5
            unit = drive[i][:, None] * np.array([1, -1, 1, -1])[None, :]

            # Uniform single balanced exposure. At each mark average all
            # possible gate times, including those with no gate yet.
            def current(n):
                return k[:, None] * delta[n] / WINDOW + (echo * unit if n == 1 else 0)

            raw = evolve(det, ports[j], loops * unit, current)
            # Do not combine the launched and reverse tour before rounding.
            record = rounds(raw)
            pair = ((record[:, :, ::2] - record[:, :, 1::2]) / (2 * SCALE)).transpose(
                2, 0, 1
            )
            obs = WINDOW * (pair[0] - pair[1])
            expected = forecast(gap, pilot / SCALE, i, j, loops, echo)
            require(abs(obs - expected).max() < 1.2e-11, "Prediction")
            base = field[:, j, :, 1 + i] * loops
            base[1:] += echo * field[:-1, j, :, 1 + i]
            require(abs(pair.mean(axis=0) - base).max() < 2e-13, "Copied control")
            require(WINDOW >= SPAN + OFFSET, "Window")
            # Re-run with launch displaced by eight links and a fixed gate window.
            old = np.arange(SPAN + OFFSET + 1)
            past = np.maximum(old - OFFSET, 0)
            late = np.where((old >= OFFSET)[:, None], delta[past], 0)
            E = np.zeros((det.ch.S, 4))
            B = np.zeros((det.ch.F, 4))
            for n in old:
                if n >= OFFSET:
                    require(
                        abs(B[ports[j]] - raw[n - OFFSET]).max() < 1e-12, "Translation"
                    )
                if n == OFFSET:
                    E += loops * unit
                if n == OFFSET + 1:
                    E += echo * unit
                E += k[:, None] * late[n] / WINDOW
                det.step.step(E, B)
            rows.append(
                dict(
                    sender=FACES[i],
                    receiver=FACES[j],
                    loops=loops,
                    echo=echo,
                    threshold=trigger(det, pair, base[:, 0], FACES[j], FACES[i]),
                    **read(pair),
                    four_means=record.tolist(),
                )
            )
    return dict(
        run=receipt(det.s),
        collider=det.digests,
        owners=OWNERS,
        words=WORDS,
        norms=costs.round(11).tolist(),
        scale=SCALE,
        odd=dark.tolist(),
        apertures=site,
        tours=[list(map(int, r)) for r in routes],
        gates=WINDOW,
        offset=OFFSET,
        pilots=pilot.tolist(),
        rows=rows,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    data = run()
    if p.parse_args().verify:
        require(matches(HERE / "readings.json", data), "Changed measurement")
        print("Verified stationary transfer and both seven-channel readings.")
    else:
        print(json.dumps(data, separators=(",", ":")))
