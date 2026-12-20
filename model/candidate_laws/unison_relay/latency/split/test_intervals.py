"""Check every sign bracket and the reduction to five continuous intervals."""

import json
from pathlib import Path
import numpy as np
from flint import arb, acb, ctx

from ....chime import ports
from ....unison_loom import reader
from ....unison_reply import front
from ...elapsed import ordinary
from ..intact import runs
from . import intervals as inv


def test_records():
    r = inv.report()
    assert r == json.loads(Path(__file__).with_name("intervals.json").read_bytes())
    c = r["rows"]["202612393"]["support"]
    assert c["projection"][0] > -15381 / 1e9
    assert c["earliest_min"] > 1.9999131
    assert c["distance_max"] < 0.009322
    assert c["late_distance_max"] < 0.000087
    assert c["lapse_floor"] > 1.06061
    assert c["late_lapse_floor"] > 1.172975
    v = r["rows"]["202612444"]
    assert all(0 < x < y < 1 for x, y in v["totals"])
    assert sum(y for x, y in v["totals"][:2]) < 1.89


def test_free_turns():
    rng = np.random.default_rng(17)
    with ctx.workprec(144):
        for seed, a, d, (i, t, _) in runs.panel():
            visits, gates = inv.operations(i, t, a, d)
            if a != 0:
                continue
            terms = inv.model(visits, gates)
            for _ in range(24):
                gaps = [
                    [arb(float(v)) for v in rng.dirichlet(np.ones(k))]
                    for k in (2, 3, 5)
                ]
                u, v, w = gaps
                variables = [sum(u) + v[0], v[1], v[2] + w[0] + w[1], w[2] + w[3], w[4]]
                probs = inv.thresholds(gates, gaps)
                z = acb(probs[0] - probs[2], probs[3] - probs[1])
                assert z.overlaps(inv.contrast(terms, variables))
            control = inv.thresholds(gates, [[1, 0], [0.999, 0, 0], [1, 0, 0, 0, 0]])
            low, high = json.loads(
                Path(__file__).with_name("intervals.json").read_bytes()
            )["rows"][str(seed)]["data"][0]
            assert control[0] < low or control[0] > high


def test_shorter_with_independent_links():
    # Keep all link drift, offer pulses, and the final detector fixed.
    # Recompute with the floating-point field reader and full 5x5 clock.
    seed, a, d, (i, t, _) = next(row for row in runs.panel() if row[1] == 5)
    mesh = reader.layout(i)
    edges = {tuple(pair): e for e, pair in enumerate(mesh.pair)}
    gains = front._gains(mesh, front._words(i), t["lab"])
    m = np.eye(5)
    site = a
    for k, row in enumerate(inv.SHORTER):
        pulse = reader.pulses(
            ports.H[mesh.port], (t["lo"][k] - t["hi"][k]) / np.sqrt(12)
        )
        if k == 0:
            links = pulse
            field = np.zeros_like(links)
        slots = t["lab"][k]
        m = ordinary.step(float(row[0])) @ m
        j = 0
        for dt in row[1:]:
            peer = int(slots[site, j])
            e = edges[min(site, peer), max(site, peer)]
            m = (pulse[e] if site < peer else pulse[e].conj().T) @ m
            if gains[k, e]:
                m = (links[e] if site < peer else links[e].conj().T) @ m
                site, j = peer, list(slots[peer]).index(site)
            j += 1
            m = ordinary.step(float(dt)) @ m
        assert j == 3
        field += (
            gains[k, :, None, None] * reader.Y
            - reader.H * reader.loops_and_gradient(mesh, links)[1]
        )
        links = links @ reader.drift(field)
    assert site == d == 10
    data = json.loads(Path(__file__).with_name("intervals.json").read_bytes())["rows"][
        str(seed)
    ]["data"]
    for j, (lo, hi) in enumerate(data):
        assert lo < abs(m[0, 0] + (1j**j) * m[3, 3]) ** 2 / 4 < hi
