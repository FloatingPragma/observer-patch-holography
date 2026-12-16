"""Independent full-sphere replay, including actual stopped electric backgrounds."""

from fractions import Fraction as Q
from itertools import pairwise, product
import json
import numpy as np

from . import face_order as p


def test_blind_recovery_and_single_sign():
    reg, chart, _, ports, bank = p.apparatus()
    db = json.loads(p.OUT.read_text())
    assert json.loads(json.dumps(p.report())) == db
    names = sorted(reg["holders"])
    # All launch and receiver gains vary independently by port.
    tap = (bank.multiply(1 / (3 * np.asarray(chart.areas, float))) @ bank.T).toarray()
    i = np.arange(600)
    h = tap**2 * (1 + i % 11)[:, None] * (1 + i % 19)
    ratio = np.sqrt(h * h.T / np.outer(h.diagonal(), h.diagonal()))
    linked = ratio > 0.86
    assert ratio[~linked].max() < 0.73 and ratio[linked].min() > 0.99
    assert not np.any((ratio > 0.73) & (ratio < 0.99))
    pairs, paths = p.decode(names, linked.astype(int), False)
    assert len(pairs) == 203 and len(paths) == 2 and db["path"] in paths
    assert db["ambiguous"] == [209, 162]
    # One positively oriented parallel pair excludes the other path.
    a, b = names.index(220), names.index(162)
    sub = linked[3 * a : 3 * a + 3, 3 * b : 3 * b + 3]
    assert np.argwhere(sub).tolist() == [[2, 2]]
    assert abs(tap[3 * a + 2, 3 * b + 2] - 4 / 11) < 1e-14
    assert [x for x in paths if (220, 162) not in pairwise(x)] == [db["path"]]
    assert db["signed_edges"] == 201 and db["path"] == p.step.SITES
    assert len(ports) == 3 * len(names)


def test_unsubtracted_charge_and_signed_two_way_controls():
    reg, chart, c, ports, bank = p.apparatus()
    saved = json.loads(p.OUT.read_text())
    v = bank[[ports.index(x) for x in p.PORTS]].toarray()
    area = np.asarray(chart.areas, float)
    # Keep the same compensating field on both arms.
    ext = np.zeros(len(chart.seams))

    def edge(a, b):
        return chart.index[tuple(sorted((a, b)))], 1 if a < b else -1

    for a, b, t in reg["fixed"]:
        j, g = edge(a, b)
        ext[j] = g * t
    wires = [edge(a, b) for a, b in pairwise(reg["holders"])]
    j, g = np.array(wires).T
    data = json.loads(p.OUT.parent.parent.joinpath("row_26/wide_push.json").read_text())

    def stopped(law):
        e = ext.copy()
        e[j] = g * (4 * np.cumsum(law[::-1])[-2::-1] - 2)
        return e

    e0, s0 = edge(*p.PORTS[0])
    assert (
        abs(s0 * (stopped([0] * 199 + [1])[e0] - stopped([1] + [0] * 199)[e0]) - 4)
        < 1e-14
    )
    arms = []
    for x, t in zip(saved["terminal_changes"], data["trials"], strict=True):
        live, blank = (stopped(t["end"][k]) for k in ("live", "blank"))
        assert abs(s0 * (live[e0] - blank[e0]) - x) < 2e-13 and x > 0.00068
        arms.extend((live, blank))

    # Direct E and face flux evolution with the mirror present on every turn.
    # At both launch sites, on both source arms, keep all four signatures.
    def echo(e, i, j, wait):
        idx, direction = edge(*p.PORTS[i])
        a, b = np.array(list(product((-1, 1), repeat=2))).T
        electric = np.tile(e[:, None], (1, 4))
        flux = np.zeros((len(area), 4))
        trace = []
        memory = np.zeros(4)
        for _ in range(7):
            if not trace:
                flux += v[i, :, None] * a
            flux -= c.T @ electric / 3
            electric += c @ (flux / (3 * area[:, None]))
            k, s = edge(*p.PORTS[j])
            now = s * electric[k]
            flux += v[j, :, None] * b * (now if not wait else memory)
            memory = now
            trace.append(direction * electric[idx] @ (a * b) / 4)
        return np.asarray(trace)

    for key, leg in saved["legs"].items():
        i, j = ("ABCD".index(k) for k in key)
        for e, wait in product(arms, (0, 1)):
            r = echo(e, i, j, wait)
            t = leg["first"] + wait
            np.testing.assert_allclose(r[: t - 1], 0, rtol=0, atol=2e-13)
            assert abs(r[t - 1] - float(Q(leg["echo"]))) < 2e-13
