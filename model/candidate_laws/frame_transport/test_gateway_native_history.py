"""Two successive services on the registered 20-cell driver with a supplied count preparation."""
import numpy as np
import pytest

from . import gateways, law, turns


@pytest.mark.parametrize("giver", [0, 6])
def test_native_port_history_of_an_intact_pair(monkeypatch, giver):
    sphere = gateways.Sphere(0)
    assert (sphere.gu[0], sphere.gv[0]) == (0, 6)
    # Cell 10 provides a separate imbalance that starts the actual driver.
    # The first two services of the probe meet vacuum for either value of its bit.
    counts = [0] * sphere.cells
    counts[giver], counts[10] = 1, 2
    monkeypatch.setattr(gateways, "start", lambda *_: (counts.copy(), counts.copy()))
    native_rng = np.random.default_rng
    calls = {}

    class ObservedDraw:
        def __init__(self, rng, key):
            self.rng, self.key = rng, key

        def choice(self, size, *, p):
            calls.setdefault(self.key, []).append(p.copy())
            return self.rng.choice(size, p=p)

    def observe(seed):
        rng = native_rng(seed)
        if isinstance(seed, list) and len(seed) == 3 and seed[2] == 0:
            return ObservedDraw(rng, tuple(seed))
        return rng

    monkeypatch.setattr(np.random, "default_rng", observe)
    projectors = [basis @ basis.conj().T for basis in map(turns.code, law.FRAMED)]
    charts, _, inverses, _ = gateways.group()
    first_bits = set()
    changed = False
    for seed in range(4):
        records, histories, _ = gateways.run_contents(sphere, seed)
        prep = native_rng([seed, sphere.level, 3])
        for _ in range(2 * giver):
            prep.integers(1)  # all earlier cells are empty
        ports = tuple(int(prep.integers(law.PORTS)) for _ in law.FRAMED)
        owner, gate = giver, 0
        for step in range(2):
            u, v = int(sphere.gu[gate]), int(sphere.gv[gate])
            assert owner in (u, v)
            sign = 1 if owner == u else -1
            bit = gateways.coin(seed, gate, 0)
            assert records[0][gate] == (sign, sign, bit)
            if step == 0:
                first_bits.add(bit)
            actual_laws = calls[seed, gate, 0]
            assert len(actual_laws) == len(law.FRAMED)
            expected_draw = native_rng([seed, gate, 0])
            read = []
            for projector, port, actual in zip(projectors, ports, actual_laws, strict=True):
                p = np.abs(projector[:, port]) ** 2 / projector[port, port].real
                np.testing.assert_allclose(actual, p, atol=1e-12, rtol=0)
                read.append(int(expected_draw.choice(law.PORTS, p=p)))
            if step == 0:
                changed |= tuple(read) != ports
            if bit:
                c = sphere.chart[gate] if owner == u else inverses[sphere.chart[gate]]
                read = [charts[c][p] for p in read]
                owner = v if owner == u else u
            other = v if owner == u else u
            for cell, expected in ((owner, ((read[0],), (read[1],))), (other, ((), ()))):
                entry, = [e for e in histories[cell] if e[:2] == (gate, 0)]
                assert entry[2:] == expected
            ports = tuple(read)
            if step == 0:
                gate = min((g for g in sphere.at[owner] if g != gate), key=sphere.colour.__getitem__)
    assert first_bits == {0, 1} and changed
