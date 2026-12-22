"""A fresh receiver reads the phase of a crossing at matched terminal prices."""

import json
from pathlib import Path
import sys
import numpy as np

from model.candidate_laws.duet import candidate as law
from model.candidate_laws.duet.quantum.instrument import Branch, event
from model.candidate_laws.duet.receipts import same
from . import silent

OUT = Path(__file__).with_suffix(".json")


def trial(s, t, k, graph):
    sim, writers, e = silent.start(s, t, k, graph)
    sim.reserve2[[0, 6, 15, 10]] = [6, 8, 8, 10]
    sim.energy2 = sim.total()
    sim.check()

    def ask(op, key):
        assert 0 not in sim.actors(op)
        rec, _ = sim.compare(op, Branch(key))
        return rec["outcome"]

    for j in writers:
        assert ask(law.Opportunity("load", int(j), 0), (0, 0, 2, 2, 4, 4)) == "strict"
    assert np.array_equal(sim.electric, s * e)
    assert not (sim.cycles.T @ sim.electric).any()
    assert ask(event(sim, (10, 15), int(t < 0)), (0, 0, 2, 4)) == "odd"
    prior = sim.cycles.T @ sim.electric
    assert sim.reserve2[6] == sim.reserve2[15] == 9
    assert ask(event(sim, (6, 15), int(t > 0)), (0, 0, 2, 4)) == "odd"
    bill = 1 + 2 * s * t
    assert sim.reserve2[6] == sim.reserve2[15] == 9 - bill
    drain = event(sim, (6, 15), 0, "reserve")
    n = sum(ask(drain, (0, 0)) == "transferred" for _ in range(4))
    assert n == 3 - bill
    terminal = event(sim, (0, 6), 0)
    assert sim.snapshot(terminal) == dict(
        load=[1 - t, 1 + t], reserve2=[6, 6], electric=[0]
    )
    assert not sim.electric[sim.divergence[0] != 0].any()
    tags, approval, coarse, _ = silent.strict_detector(sim, terminal)
    return tags, approval, coarse, prior


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    rows = []
    for t in (1, -1):
        z = []
        for s in (1, -1):
            scans = []
            for k in (0, 1, 2, 3, None):
                tags, p, coarse, prior = trial(s, t, k, graph)
                if k is None:
                    if s == 1:
                        control = tags
                    np.testing.assert_allclose(tags, control, rtol=0, atol=2e-12)
                    break
                if s == 1 and k == 0:
                    price = p
                    template = coarse
                    original = prior
                assert abs(price - p) < 2e-12
                np.testing.assert_array_equal(prior, original)
                np.testing.assert_allclose(coarse, template, rtol=0, atol=2e-12)
                scans.append(tags)
            scans = np.array(scans)
            x = scans[:, 0] - scans[:, 3]
            u = (x[0] - x[2] + 1j * (x[1] - x[3])) / 2
            assert abs(u) > 0.01
            np.testing.assert_allclose(
                x, [u.real, u.imag, -u.real, -u.imag], atol=2e-12, rtol=0
            )
            z.append(u)
            rows.append(
                dict(
                    s=s,
                    t=t,
                    approval=price,
                    prior=original.tolist(),
                    tags=scans.tolist(),
                    contrast=x.tolist(),
                    upper=control.tolist(),
                )
            )
        np.testing.assert_allclose(z[0] / z[1], np.exp(-5j / 9), rtol=0, atol=2e-12)
    return rows


def verify():
    data = collect()
    assert same(data, json.loads(OUT.read_text()))
    return data


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        result = collect()
        OUT.write_text(json.dumps(result, indent=2) + "\n")
    else:
        result = verify()
    for r in result:
        print(r["s"], r["t"], r["approval"], r["tags"][0][0], r["contrast"][:2])
