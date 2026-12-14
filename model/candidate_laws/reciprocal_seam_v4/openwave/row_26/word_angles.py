"""Two transverse rotations of a remote colour tag. Run the tests by module."""

from hashlib import sha256
import json
from math import log, pi
from pathlib import Path

import numpy as np

from . import word_survey as w

OUT = Path(__file__).with_suffix(".json")
E = np.eye(3)
P = w.P
pack = w.PACK
KA = log(2) / 12
EPS = 1 / 2000


def frame(phase=1j):
    k = np.arange(3)
    bases = [E] + [
        np.exp(2j * pi * (i * k**2 + np.outer(k, k)) / 3) / np.sqrt(3) for i in k
    ]
    for rays in bases:
        for i in k:
            yield rays[i], (rays[(i + 1) % 3], phase * rays[(i + 2) % 3])


def project(x):
    return np.outer(x, x.conj())


def effects(angle=pi / 12, phase=1j):
    """Pull the signed difference of the two extreme colour probabilities back."""
    gate = np.eye(9) - (1 + 1j) * P
    live = np.kron(E, gate) @ np.kron(gate, E)
    ops = []
    for x, axes in frame(phase):
        probes = [
            project(np.cos(angle) * x + np.sin(angle) * a)
            - project(np.cos(angle) * x - np.sin(angle) * a)
            for a in axes
        ]
        readers = [(project(x + b) - project(x - b)) / 2 for b in axes]
        back = [
            (live.conj().T @ np.kron(np.eye(9), y) @ live).reshape(3, 9, 3, 9)
            for y in readers
        ]
        ops.append(np.einsum("kab,lbiaj->lkij", probes, back))
    return np.array(ops) / (2 * np.sin(2 * angle))


def transfer(pair, ops):
    return np.einsum("klmij,ji->klm", ops, pair).real


def samples(rho):
    o = w.c.m.t.src.o
    flip = np.arange(9).reshape(3, 3).T.ravel()
    a = o.region(rho, 0, 2)
    b = o.region(rho, 2, 2)
    gate = np.eye(9) - (1 + 1j) * P
    a = gate @ a @ gate.conj().T
    b = gate @ b @ gate.conj().T
    return [a[np.ix_(flip, flip)], w.incident(b), w.incident(b[np.ix_(flip, flip)])]


def unseen():
    x = np.diag([1, 0, -1])
    y = np.array([[0, 1, 0], [1, 0, 0], [0, 0, 0]])
    return np.kron(x, y) + np.kron(y, x)


def read():
    ref, high, _, bound = w.clock.prepare()
    assert bound * 1000**5 < (989 * w.clock.DEN) ** 5
    perturb = EPS * np.kron(unseen(), np.eye(27) / 27)
    ops = effects()
    normal = effects(phase=1)
    source = json.loads(w.OUT.read_bytes())
    cases = {
        "reference": ref,
        "high": high,
        "one_in_24": (23 * ref + high) / 24,
        "one_in_7": (6 * ref + high) / 7,
        "up": ref + perturb,
        "down": ref - perturb,
    }
    for label, x in [
        ("equal_0", np.eye(9)[0]),
        ("equal_1", np.eye(9)[4]),
        ("held_odd", (np.eye(9)[1] - np.eye(9)[3]) / np.sqrt(2)),
    ]:
        cases[label] = np.kron(project(x), np.eye(27) / 27)
    rows = {}
    for name, rho in cases.items():
        pairs = samples(rho)
        js = np.array([transfer(pair, ops) for pair in pairs])
        other = np.array([transfer(pair, normal) for pair in pairs])
        det = np.linalg.det(js)
        # Slopes at reference per unit admixture. Area itself is local to
        # nonsingular frames, computed here only on positive determinants.
        slope = -4 * np.trace(js - np.eye(2) / 4, axis1=-2, axis2=-1).mean(axis=1)
        no_phase = -4 * np.trace(other - np.eye(2) / 4, axis1=-2, axis2=-1).mean(axis=1)
        bulk = 0
        for i in (0, 2):
            pair = w.c.m.t.src.o.region(rho, i, 2)
            tab = w.c.probabilities(pair[None], w.c.effects())
            bulk += log(2) * (w.c.readings(tab)[0, 0, 0] - 1 / 3)
        assert abs(KA * slope.sum() + bulk) < 1e-12
        rows[name] = dict(
            direction=pack(slope),
            real_only=pack(no_phase),
            bulk_slope=pack(bulk),
            minimum_determinant=pack(det.min()),
            excess=pack((1 / (16 * det) - 1).mean(axis=1))
            if det.min() > 1e-9
            else None,
            left_frame=pack(js[0, 3]),
        )
    return dict(
        chart=source["chart"],
        unit=w.c.UNIT,
        survey_sha256=sha256(w.OUT.read_bytes()).hexdigest(),
        instrument_order=["481 to 291", "290 to 483", "480 to 481"],
        calibration_nats=pack(KA),
        rows=rows,
        proper_area=None,
    )


def test_transfer():
    signed = effects()
    assert np.max(abs(signed - effects(pi / 24))) < 1e-13
    mean = np.trace(signed, axis1=1, axis2=2).mean(axis=0) / 2
    assert np.max(abs(mean - (np.eye(9) + 3 * P) / 8)) < 1e-13
    # Direct three-outcome comparison in a held complex frame.
    gate = np.eye(9) - (1 + 1j) * P
    live = np.kron(E, gate) @ np.kron(gate, E)
    x, (a, b) = list(frame())[3]
    pair = np.eye(9) / 9 + EPS * unseen()
    match = []
    for angle in (pi / 12, -pi / 12):
        start = np.kron(project(np.cos(angle) * x + np.sin(angle) * a), pair)
        final = live @ start @ live.conj().T
        raw = [
            np.vdot(np.kron(np.eye(9), z), final).real
            for z in (project(x + b) / 2, project(x - b) / 2, project(a))
        ]
        assert min(raw) > 0 and abs(sum(raw) - 1) < 1e-13
        match.append(raw[0] - raw[1])
    assert abs(match[0] - match[1] - transfer(pair, signed)[3, 1, 0]) < 1e-13


def test_replay():
    from .history_check import compare

    data = read()
    compare(
        data,
        json.loads(OUT.read_bytes()),
        (
            "direction",
            "real_only",
            "bulk_slope",
            "minimum_determinant",
            "excess",
            "left_frame",
        ),
    )
    rows = data["rows"]
    for name, t in [
        ("reference", 0),
        ("high", 1),
        ("one_in_24", 1 / 24),
        ("one_in_7", 1 / 7),
    ]:
        assert rows[name]["direction"] == pack([-t / 5, -t / 10, -t / 10])
        assert rows[name]["excess"] == pack(
            [(1 + t / k) ** -2 - 1 for k in (10, 20, 20)]
        )
    assert rows["held_odd"]["direction"] == pack([-2, 0, 0])
    assert rows["equal_0"]["direction"] == rows["equal_1"]["direction"]
    assert rows["equal_0"]["real_only"][0] - rows["equal_1"]["real_only"][0] == pack(
        -0.5
    )
    # All 243 words unchanged, even with common basis randomized.
    d = unseen()
    for basis in w.BASES:
        for x in basis:
            for y in basis:
                assert abs(np.vdot(np.kron(x, y), d)) < 1e-13
    response = transfer(d, effects())
    assert np.max(abs(response - response.transpose(0, 2, 1))) < 1e-13
    assert abs(response[3, 0, 0] + 1 / 12) < 1e-13
    for name in ("up", "down"):
        assert rows[name]["direction"] == [0, 0, 0]
        assert rows[name]["excess"][0] > 0


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
