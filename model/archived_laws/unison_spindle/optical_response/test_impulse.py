"""Cross-check the one-write response on complete delivered records."""

from hashlib import sha256
import json

import numpy as np
from scipy.special import logsumexp

from ...chime import ports, sphere
from ...unison_loom import balance, connection, reader
from ...unison_weave.continuity import endpoints
from .. import clock_trial
from ..conditional_entropy import generate
from . import impulse

KEY = "L2-826093"


def archive():
    root = generate.HERE
    book = (root / "spindle.json").read_bytes()
    assert (
        sha256(book).hexdigest()
        == "60387bd7af392ac3c32bea115c64988114cf914d4c637d4ad2f3a92346c12aee"
    )
    return clock_trial.read(root / "sample" / "spindle", KEY, json.loads(book)[KEY])


def layout(info):
    # Use incidence and each partner's own record. Rebuild the signed current
    # from the upper home, independently of the reader's lower-home copy.
    D = balance.design(info)[0]
    C = balance.loops(info, D)
    slots, direction = endpoints(info)
    h, k = np.where(direction < 0)
    log = sphere._codes(info).reshape(len(D), -1, 3).astype(int)
    digits = log[h, :, k][np.argsort(slots[h, k])].T
    current = digits // 27 - digits // 3 % 3
    return D, C, log, current


def selection(info, C, log):
    # Two launches conflict iff their complete incident rings share an edge.
    last = endpoints(info)[0][:, 2]
    pairs = {e: np.flatnonzero(last == e) for e in np.unique(last)}
    pairs = {e: h for e, h in pairs.items() if len(h) == 2}
    incident = {e: set(np.nonzero(C[:, C[e] != 0])[0]) for e in pairs}
    for t in range(1, info["passes"]):
        taken = set()
        loads = log[:, t, 2] // 3 % 3
        swapped = loads.copy()
        selected = []
        for e, (a, b) in pairs.items():
            if (log[a, t, 2] // 27 + log[b, t, 2] // 27) % 2 == 0:
                continue
            # These are the last local events. Reversing any subset only
            # permutes the final loads and therefore preserves consent.
            assert abs(loads[a] - loads[b]) == 1
            swapped[a], swapped[b] = loads[b], loads[a]
            if taken.isdisjoint(incident[e]):
                taken.update(incident[e])
                selected.append((t, e, loads[a] - loads[b]))
        np.testing.assert_array_equal(np.sort(swapped), np.sort(loads))
        continuing = 0 in swapped and 2 in swapped
        assert continuing == (info["stop_flags"][t + 1] == 3)
        assert continuing == (t + 1 < info["passes"])
        if continuing:
            yield from selected


def project(D, C, edge, field, remote):
    """Average each listener's inferred corner force in the launch orientation."""
    values = []
    for j in np.flatnonzero(C[edge]):
        ring = np.flatnonzero(C[:, j])
        if remote:
            f = ring[~D[D[:, edge] != 0][:, ring].any(axis=0)]
            assert len(f) == len(ring) - 3
        else:
            f = ring[ring != edge]
        values.append(C[edge, j] * len(ring) / 6 * np.mean(C[f, j] * field[f]))
    assert len(values) == 2
    return np.mean(values)


def test_launches_and_field_reports():
    info, tape, _ = archive()
    D, C, log, current = layout(info)
    t, e, s = np.array(list(selection(info, C, log))).T
    data = impulse.measure(info, tape)
    np.testing.assert_array_equal(data["label"], t + 2)
    np.testing.assert_array_equal(data["edge"], e)
    np.testing.assert_array_equal(data["sign"], s)
    a, b, c, d = tape["rate"].transpose(2, 0, 1)
    z = (2 * b - 3 * d) / 5
    opening = (tape["lo"][1:] + tape["hi"][1:]) / 2
    closing = tape["close"][:-1]
    force = 3 * ((opening + closing) / 2 + current[1:] - tape["close"][1:])
    blank = closing - opening
    for i, (step, edge) in enumerate(zip(t, e, strict=True)):
        direction = C[edge] / 2
        price = (
            2 * a[step + 1] * np.tan(1 / 18) + 3 * c[step + 1] * np.tan(1 / 12)
        ) / 5
        check = dict(
            earlier=direction @ z[step],
            loop=direction @ z[step + 1],
            triplet=direction @ b[step + 1],
            doublet=-direction @ d[step + 1],
            real=abs(direction) @ price,
            electric=project(D, C, edge, force[step], False),
            remote=project(D, C, edge, force[step], True),
            prior=project(D, C, edge, blank[step], True),
        )
        for name, value in check.items():
            assert abs(data[name][i] - value) < 1e-12

    saved = json.loads((impulse.HERE / "impulse.json").read_bytes())["cases"][KEY]
    assert saved["n"] == len(t) == 403
    assert saved["plus"] == np.count_nonzero(s > 0)
    assert np.isclose(saved["real"], data["real"].mean())
    for name, row in saved.items():
        if not isinstance(row, dict):
            continue
        y = data[name] * s
        assert np.isclose(row["mean"], y.mean())
        assert np.isclose(row["scatter"], y.std() / np.sqrt(len(t)))
        limit = {
            "triplet": 3 * np.sin(1 / 18),
            "doublet": 2 * np.sin(1 / 12),
        }.get(name, 6 * (np.sin(1 / 18) + np.sin(1 / 12)) / 5)
        residual = y - data["real"]
        tests = dict(
            arrival=y, reverse=-y, unit=limit - y, above=residual, below=-residual
        )
        for label in row.keys() & tests.keys():
            u = np.outer(tests[label], impulse.STAKE)
            factors = np.log1p(np.tanh(u)).sum(axis=0)
            score = logsumexp(factors) - np.log(len(factors))
            np.testing.assert_allclose(row[label], score, atol=1e-10, rtol=0)


def test_conditional_rotation_and_force():
    """Only an algebraic check of two assignments. No altered record is scored."""
    info, tape, _ = archive()
    D, C, log, current = layout(info)
    native = connection.Mesh(info)
    mesh = reader.layout(info)
    pulse = (tape["lo"][0] - tape["hi"][0]) / np.sqrt(12)
    start = reader.pulses(ports.H[mesh.port], pulse)
    U, E = native.step(start, np.zeros_like(start), current[0])
    for step, edge, s in list(selection(info, C, log))[:3]:
        assert step == 1
        channels, forces = [], []
        for sign in (-1, 1):
            gain = current[step].copy()
            gain[edge] += (sign - s) // 2
            links, _ = native.step(U, E, gain)
            loops, gradient = native.evaluate(links)
            a, b, c, d = connection.channels(loops).T
            obs = np.array([a + 1j * b, c + 1j * d])
            channels.append(obs)
            forces.append(connection.central(gradient))
            z = (2 * b - 3 * d) / 5
            np.testing.assert_allclose(
                forces[-1], C @ (6 * z / abs(C).sum(0)), atol=1e-12, rtol=0
            )
        # A unit difference in the transfer rotates the two traces oppositely.
        angles = np.outer([1 / 18, -1 / 12], C[edge])
        np.testing.assert_allclose(
            channels[1], channels[0] * np.exp(2j * angles), atol=1e-12, rtol=0
        )
        midpoint = (channels[1].real + channels[0].real) / 2
        price = 0.4 * np.tan(1 / 18) * midpoint[0] + 0.6 * np.tan(1 / 12) * midpoint[1]
        effect = abs(C[edge]) @ price / 2
        assert abs(effect) > 1e-5
        for remote in (True, False):
            actual = project(D, C, edge, (forces[1] - forces[0]) / 2, remote)
            np.testing.assert_allclose(actual, effect, atol=1e-12, rtol=0)
