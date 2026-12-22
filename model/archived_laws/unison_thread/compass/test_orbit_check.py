"""Direct pulse rotations and worst-case phase null. No release outcomes."""

import numpy as np
import pytest
from scipy.linalg import expm

from ...chime import ports, sphere
from ...unison_loom import connection
from ...unison_spindle.law import G, RATIO
from ...unison_weave.law import PLUS, TEST, setup
from ..clock_source import read as source
from ..passage import read
from ..turnaround import forecast
from . import archive, orbit


def _walk(info, tape, rows):
    """Track every discrepancy, even when its release is outside the window."""
    n = len(info["faces"])
    mesh = connection.Mesh(info)
    low, high = mesh.ends.T
    axes = setup(info)[-1]
    words = sphere._codes(info).astype(int).reshape(n, -1, 3)
    labels = np.where(np.array(info["initial_loads"]) != 1, np.arange(n), -1)
    tracks = {r["origin"]: [] for r in rows}
    path_links = []
    q = []
    for t, lab in enumerate(tape["lab"]):
        if not t:
            raw = (tape["lo"][0] - tape["hi"][0]) / np.sqrt(12)
            links = np.stack(
                [ports.pulse(a, b) for a, b in zip(axes, raw, strict=True)]
            )
            electric = np.zeros_like(links)
        path_links.append(links)
        cost = np.zeros(n)
        for endpoint in (low, high):
            np.add.at(cost, endpoint, connection.central(electric) ** 2 / 24)
        q.append(cost)
        left = (lab[low] == high[:, None]).argmax(1)
        right = (lab[high] == low[:, None]).argmax(1)
        u, v, x = (words[low, t, left] // k % 3 for k in (27, 9, 3))
        cursor = np.zeros(n, int)
        while np.any(cursor < 3):
            ready = np.flatnonzero((cursor[low] == left) & (cursor[high] == right))
            assert len(ready)
            for e in ready:
                i, j = int(low[e]), int(high[e])
                move = (u[e] + v[e]) % 2 and u[e] != x[e]
                for a, b, charge in ((i, j, u[e]), (j, i, v[e])):
                    if labels[a] in tracks:
                        # A cancelled token stays on its hand through the write.
                        # It can block a mark and receive transport but cannot mark.
                        mark = t > 0 and charge != 1 and labels[b] < 0
                        tracks[labels[a]].append((t, e, a, b, move, charge != 1, mark))
                if move:
                    labels[i], labels[j] = labels[j], labels[i]
                cursor[i] += 1
                cursor[j] += 1
        labels[words[:, t, -1] // 3 % 3 == 1] = -1
        links, electric = mesh.step(links, electric, x - u)
    for row in rows:
        events = tracks[row["origin"]]
        assert [[t + 1, e] for t, e, *_, mark in events if mark] == row["reply"]
        assert (
            sorted({t + 1 for t, _, _, _, moved, live, _ in events if moved and live})
            == row["movement"]
        )
        assert [[t + 1, e, i, j] for t, e, i, j, *_ in events] == [
            e[:4] for e in row["events"]
        ]
    return tracks, path_links, np.stack(q)


def _direct(row, tape, axes, track, links, costs):
    """Propagate all cyclic shifts in actual-first order through native gates."""
    raw = (tape["lo"] - tape["hi"]) / np.sqrt(12)
    marks = [abs(raw[t, e]) for t, e, *_, mark in track if mark]
    shifts = np.stack([np.roll(marks, k) for k in range(len(marks))])
    v = np.broadcast_to(PLUS, (4, len(marks), 5)).copy()
    doublet = RATIO * np.diag([0, 0, 0, 1, 1])
    index = 0
    for t in range(row["t"]):
        contacts = [r for r in track if r[0] == t]
        home = contacts[0][2]
        moving = any(swap and live for _, _, _, _, swap, live, _ in contacts)
        for j, speed in enumerate(
            (1, 0, int(not moving), 1 / (1 + 10 * costs[t, home]))
        ):
            tick = expm(-1j * np.pi / 6 * (speed * (G - doublet) + doublet))
            v[j] = v[j] @ tick.T
        for _, e, a, b, swap, _, mark in contacts:
            angle = raw[t, e] * (1 if a < b else -1)
            if mark:
                for k, magnitude in enumerate(shifts[:, index]):
                    v[:, k] = (
                        v[:, k] @ ports.pulse(axes[e], np.copysign(magnitude, angle)).T
                    )
                index += 1
            else:
                v = v @ ports.pulse(axes[e], angle).T
            if swap:
                link = links[t][e]
                v = v @ (link.T if a < b else link.conj())
    assert index == len(marks)
    return v


def _rotate(tape, rows):
    """Rotate all marked magnitudes by one preserving signs and write 1."""
    result = {k: value.copy() for k, value in tape.items()}
    used = set()
    for r in rows:
        for t, e in r["reply"]:
            assert t > 1 and (t, e) not in used
            used.add((t, e))
        t, e = np.array(r["reply"]).T
        ids = t - 1, e
        old = tape["lo"][ids] - tape["hi"][ids]
        # Zero means on synthetic probes make the rotated contrasts exact.
        new = np.copysign(np.roll(abs(old), 1), old)
        result["lo"][ids], result["hi"][ids] = new / 2, -new / 2
    np.testing.assert_array_equal(result["lo"] > result["hi"], tape["lo"] > tape["hi"])
    return result


@pytest.mark.parametrize("name", ["L2-1572001", "L3-1573001"])
def test_independent_rotation(name):
    info, tape = archive.inputs(name)
    assert set(tape) == {"lo", "hi", "lab"}
    rows = orbit.tag(info, tape, read.select(info, tape["lab"]))
    tracks, links, costs = _walk(info, tape, rows)
    axes = setup(info)[-1]
    alternative = _rotate(tape, rows)
    exposure = source.exposure(info, tape, rows)
    rotated = source.exposure(info, alternative, rows)
    before = forecast.transforms(info, tape, rows)
    after = forecast.transforms(info, alternative, rows)
    longest = max(len(r["reply"]) for r in rows)
    for r, seq, alt, q, other in zip(
        rows, before, after, exposure, rotated, strict=True
    ):
        np.testing.assert_array_equal(q, other)
        for (k, gate, par), (key, changed, param) in zip(seq, alt, strict=True):
            assert k == key and par == param
            if k != "reply":
                np.testing.assert_array_equal(gate, changed)
        table, ix = orbit.orbit(r, seq, tape, q)
        cycled, jx = orbit.orbit(r, alt, alternative, other)
        np.testing.assert_array_equal(table, cycled)
        assert jx == (ix + 1) % len(r["reply"])
        if len(r["reply"]) != longest and r["cancel"][2] == r["j"]:
            continue
        hand = _direct(r, tape, axes, tracks[r["origin"]], links, costs)
        canonical = np.roll(table, -ix, axis=1)
        for phi in (0, np.pi / 2, -np.pi / 2, 2.34):
            z = hand.copy()
            z[:, :, :3] *= np.exp(1j * phi)
            direct = abs(z @ TEST[r["j"] % 2].conj()) ** 2
            predicted = canonical @ [1, np.cos(phi), np.sin(phi)]
            np.testing.assert_allclose(direct, predicted, atol=1e-10, rtol=0)


def test_worst_phase_bound():
    info, tape = archive.inputs("L2-1572001")
    rows = orbit.tag(info, tape, read.select(info, tape["lab"]))
    row = max(rows, key=lambda r: len(r["reply"]))
    seq = forecast.transforms(info, tape, [row])[0]
    table, _ = orbit.orbit(row, seq, tape, source.exposure(info, tape, [row])[0])
    nominal = orbit.reference(table[0])
    assert np.ptp(nominal) > 0.05
    unrestricted = []
    for other in table[1:]:
        factors, _, _, _ = orbit.factors(nominal, other)
        # Direct expectation for a grid of common pure phases, with adverse
        # perturbations. Random mixtures preserve the bound by linearity.
        angles = np.linspace(0, 2 * np.pi, 4001)
        p = other @ np.stack([np.ones_like(angles), np.cos(angles), np.sin(angles)])
        delta = (factors[:, 1] - factors[:, 0])[:, None]
        values = factors[:, :1] + delta * p + 1e-7 * abs(delta)
        assert values.mean(axis=0).max() <= 1 + 1e-12
        unrestricted.append(values.max(axis=1).mean())
    # Adversarial phases allowed to depend on the actual rotation evade the bound.
    assert max(unrestricted) > 1.01
