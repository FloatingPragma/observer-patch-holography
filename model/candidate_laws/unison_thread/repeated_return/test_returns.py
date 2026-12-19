"""Reverse lookup, sign custody, the finite tail and incoming overlap controls."""

from copy import deepcopy
from itertools import product
import json
import numpy as np
import pytest

from ...chime import ports
from ...unison_weave.law import PLUS
from ..ranging import duration, packet
from . import control, extract, read, score


def reverse(words, peers):
    """Start from every M emission and seek three previous transfers."""
    n = len(words[0])
    c = words.transpose(1, 0, 2).reshape(n, -1)
    j = peers.transpose(1, 0, 2).reshape(n, -1)
    single = (c // 3 % 3) == 1

    def opposite(home, slot):
        h = int(j[home, slot])
        k = slot - slot % 3
        return h, k + j[h, k : k + 3].tolist().index(home)

    results = set()
    for q, give, hold, take in ((-1, 12, 10, 28), (1, 68, 70, 52)):

        def arrival(h, pos):
            pos -= 1
            while pos >= 0 and c[h, pos] == hold:
                pos -= 1
            if pos < 0 or c[h, pos] != take:
                return None
            return pos

        for m, i in np.argwhere(c == give).tolist():
            u = i // 3 + 1
            if u <= 23 or not np.all(single[m, i : 3 * u]):
                continue
            a, au = opposite(m, i)
            j1 = arrival(m, i)
            if j1 is None:
                continue
            s = j1 // 3 + 1
            b, bs = opposite(m, j1)
            if a == b or b in peers[0, a] or not np.all(single[b, bs : 3 * s]):
                continue
            j2 = arrival(b, bs)
            if j2 is None or j[b, j2] != m:
                continue
            r = j2 // 3 + 1
            if not np.all(single[m, 3 * r - 1 : j1]):
                continue
            _, mr = opposite(b, j2)
            j3 = arrival(m, mr)
            if j3 is None or j[m, j3] != a:
                continue
            d = j3 // 3 + 1
            _, ad = opposite(m, j3)
            if d <= 22 or r > d + 1 or not np.all(c[a, 3 * (d - 1) : ad] == hold):
                continue
            if not np.all(single[a, 3 * d - 1 : au]):
                continue
            results.add((a, m, b, q, d, r, s, u))
    return results


@pytest.mark.parametrize("key", packet.keys())
def test_material_reverse(key):
    rows, matched, (words, peers, _) = extract.selected(key)
    expected = {tag for tag, _ in rows}
    assert len(rows) == len(expected)
    assert reverse(words, peers) == expected
    report = json.loads(score.DATA.read_bytes())
    saved = report["starts"][key]["rows"]
    assert {tuple(r["tag"]) for r in saved} == expected
    assert {tuple(r["tag"]) for r in saved if "pulses" in r["A"]} == matched
    for row in saved:
        if tuple(row["tag"]) not in matched:
            continue
        for role in ("A", "M"):
            _, start, end = extract.timing(row["tag"], role)
            turns = end - start
            events = row[role]["pulses"]
            states = []
            for rate in [1.0, 0.8]:
                v = PLUS.copy()
                for index, (p, theta) in enumerate(events):
                    if not index % 3:
                        v = duration.step(rate, True) @ v
                    z = np.expm1(1j * theta)
                    v = (np.eye(5) + z * ports.P[p] + np.conj(z) * ports.Q[p]) @ v
                states.append(v)
            v, w = states
            c = np.vdot(v[:3], w[:3])
            d = np.vdot(v[3:], w[3:])
            best = abs(c + d * np.exp(1j * (np.angle(c) - np.angle(d)))) ** 2
            np.testing.assert_allclose(
                [abs(np.vdot(v, w)) ** 2, best],
                score.overlaps(turns, events),
                rtol=0,
                atol=1e-12,
            )
            with pytest.raises(ValueError):
                score.overlaps(turns + 1, events)


def test_selectivity():
    words, lab, _, _ = packet.read("L3-1573001")
    for t in (38, 70):
        assert lab[t - 1, 419].tolist() == [417, 416, 418]
        assert words[t - 1, 419].tolist() == [28, 10, 12]
        assert lab[t, 419].tolist() == [418, 417, 416]
    assert words[38, 419].tolist() == [28, 12, 40]
    assert words[70, 419].tolist() == [28, 10, 10]
    assert words[71, 419].tolist() == [12, 40, 40]
    assert words[38, 417, 2] == 28 and words[70, 417, 2] == 30


def test_held_out_count():
    old = json.loads((read.HERE / "control.json").read_bytes())
    assert old["source"] == extract.digest(score.DATA)
    assert old["plan"] == extract.digest(control.PLAN)
    group = {k: r["rows"] for k, r in old["records"].items()}
    assert control.group(group) == old["control"]
    for key, rows in group.items():
        i = int(key.split("-")[1][:3])
        folder = control.settle.HERE / ("view" if i == 155 else "phase_view")
        assert (
            extract.digest(folder / "manifest.json") == old["records"][key]["manifest"]
        )
        assert (
            control.settle.cases(folder, i == 156)[key]["seals"]
            == old["records"][key]["receipts"]
        )
        with pytest.raises(ValueError):
            control.trial([rows[0]] * 2)
        damaged = deepcopy(rows)
        damaged[0]["A"]["signs"][1] = 0
        with pytest.raises(ValueError):
            control.trial(damaged)
        y, p = control.trial(rows[:2])
        q = (p + np.array([-1, 1]) * duration.PAD).ravel()
        expected = sum(
            float(np.prod(np.where(pattern, q, 1 - q)))
            for pattern in product((0, 1), repeat=4)
            if sum(pattern[1::2]) - sum(pattern[::2]) >= sum(y[:, 1] - y[:, 0])
        )
        assert abs(expected - control.evaluate(y, p)["upper_tail"]) < 1e-12
