"""Structural attacks, detector controls and full signed twelve-site releases."""

from fractions import Fraction as F
from hashlib import sha256
import json
import subprocess
import sys
from unittest.mock import patch

import numpy as np
import pytest

from . import open_tail as tail
from . import packed_release as p
from . import verify_packed_release as audit

LAYERS = ((8, 4, 0), (9, 3, 7, 1), (6, 10, 2), (5,))


def test_release_only():
    with patch.object(p, "linprog", side_effect=AssertionError):
        p.check()
    chart, masks, initial, hits = audit.layout()
    assert initial == [0, 9, 54, 219]
    assert [sum(1 << k for k in range(12) if k not in v)
            for v in p.span.MASKS] == masks
    assert chart["layers"] == list(map(list, LAYERS))
    assert chart["holders"] == tail.m.route(13, False)["holders"][1:]
    for stops, reads in [([9], [25]), ([3, 5, 9], [10, 14, 25])]:
        cost, eq, ine, rhs, bounds = p.system(LAYERS, stops, "bounds")
        assert cost.shape == (26, 220)
        assert np.flatnonzero(cost.any(axis=1)).tolist() == reads
        assert np.array_equal(cost[reads], [hits] * len(stops))
        assert eq.shape == (4376, cost.size) and ine.shape == (4500, cost.size)
        assert rhs == [0] * 4375 + [1]
        assert [i for i, b in enumerate(bounds) if b == (0, 0)] == sorted(
            set(range(220)) - set(initial))
        _, extra, _, target, free = p.system(LAYERS, stops, "row")
        assert target == rhs + [0] and set(free) == {(0, None)}
        assert extra[-1].indices.tolist() == sorted(set(range(220)) - set(initial))
    # Wrong start at count 9. There are no gates and the whole unit mass
    # may sit in a compact non-hit. Applying compactness at every slice
    # would likewise force zero cost on every feasible trajectory.
    wrong = np.zeros(220)
    wrong[initial[0]] = 1
    assert wrong.sum() == 1 and cost[25] @ wrong == 0
    assert not cost[:, initial].any()
    assert p.INITIAL == initial
    for case in audit.read(p.OUT)["cases"]:
        assert case["numerator"] * 10**6 > case["floor_per_million"] * case["denominator"]


def test_changed_input(tmp_path):
    receipt = audit.read(p.OUT)
    changed = json.loads(tail.OUT.read_bytes())
    changed["layers"].reverse()
    raw = json.dumps(changed).encode()
    (tmp_path / "open_tail.json").write_bytes(raw)
    receipt["sha256"]["open_tail.json"] = sha256(raw).hexdigest()
    receipt["guide"]["layers"].reverse()
    with patch.object(audit, "HERE", tmp_path), pytest.raises(ValueError, match="open_tail"):
        audit.verify(receipt)


def test_mutations(tmp_path):
    def invalid(change):
        receipt = audit.read(p.OUT)
        change(receipt, receipt["cases"][0])
        with pytest.raises(ValueError):
            audit.verify(receipt)

    invalid(lambda r, c: c.update(w=[[0, 1]]))
    invalid(lambda r, c: c.update(y=c["y"][:1] + c["y"]))
    invalid(lambda r, c: c.update(y=[[4376, 1]]))
    invalid(lambda r, c: c.update(w=[[-1, -1]]))
    invalid(lambda r, c: c.update(y=[[0, True]]))
    invalid(lambda r, c: c.update(y=[[0, 1 << 46]]))
    invalid(lambda r, c: c.update(numerator=c["numerator"] + 1))
    invalid(lambda r, c: c.update(denominator=2 * p.SCALE))
    invalid(lambda r, c: c.update(stops=[8]))
    invalid(lambda r, c: c.update(stops=[0, 9]))
    invalid(lambda r, c: r.update(initial=[0]))
    invalid(lambda r, c: r.update(objective="product"))
    invalid(lambda r, c: r["guide"]["layers"].reverse())
    invalid(lambda r, c: r["guide"].update(companion=0))
    invalid(lambda r, c: r["cases"][1].update(denominator=p.SCALE))
    path = tmp_path / "forged.json"
    path.write_text('{"scale":1,"scale":1}')
    with pytest.raises(ValueError, match="duplicate key"):
        audit.read(path)
    # A sign-correct dual with a truthful numerator, but no positive floor.
    receipt = audit.read(p.OUT)
    receipt["cases"][0].update(y=[], w=[], numerator=0)
    path.write_text(json.dumps(receipt))
    run = subprocess.run([sys.executable, "-B", audit.__file__, path],
                         capture_output=True, text=True)
    assert run.returncode != 0 and "floor not proved" in run.stderr


def reachable():
    patterns = {frozenset(range(3, 12))}
    yield patterns
    for layer in LAYERS * 2 + LAYERS[:1]:
        for k in layer:
            edge = {k, k + 1}
            patterns = patterns | {s ^ edge for s in patterns if len(s & edge) == 1}
        yield patterns


def test_first_route():
    sets = list(reachable())
    assert [min(map(min, s)) for s in sets] == [3, 3, 3, 2, 2, 2, 1, 1, 1, 0]
    assert list(map(len, sets)) == [1, 1, 1, 2, 2, 2, 5, 6, 6, 14]
    assert any({0, 11} <= x for x in sets[-1])


def sector(side):
    g, _ = tail.f.panel(side)
    data, _ = tail.extension(g, side)
    words, stride, codes, cuts = data
    tail_labels = [4, 5, 5] if side == "N" else [5, 4, 4]
    body = sum(([1, 1, a] for a in tail_labels), [])
    assert len(words) == 220 * 252
    assert np.all(np.sort(words) == sorted(body + [0] * 3))
    charge = np.array([0, 1, 1, 1, 0, -3])[words]
    assert np.array_equal(cuts, charge.cumsum(axis=1) - 3 * (side == "P"))
    assert not cuts[:, -1].any()
    assert (cuts.min(), cuts.max()) == (-6, 6 if side == "N" else 3)
    assert tail.m.RATE == np.pi / 4
    for k in range(11):
        swap = codes.searchsorted(codes + (words[:, k + 1] - words[:, k])
                                  * (stride[k] - stride[k + 1]))
        assert np.array_equal(swap[swap], np.arange(len(words)))
        delta = charge[:, k + 1] - charge[:, k]
        assert np.array_equal(cuts[swap, k], cuts[:, k] + delta)
        mixed = (words[:, k] == 0) ^ (words[:, k + 1] == 0)
        assert abs(cuts[swap[mixed], k] ** 2 - cuts[mixed, k] ** 2).max() <= 27
    w2 = F(11, 14)**2 + F(27, 216)**2
    assert (F(157, 200) * (1 - w2 / 6))**2 > F(24, 49)
    for s in g.signs:
        np.testing.assert_allclose(s.T @ s, np.eye(5), atol=1e-13, rtol=0)
    x = np.zeros((len(words), 5, 4), complex)
    for i in range(4):
        word = [0] * i + body + [0] * (3 - i)
        row = codes.searchsorted(word @ stride)
        assert words[row].tolist() == word
        x[row, :, i] = g.det
    return data, g.signs, x


def reports(x, words):
    # Four sharp copies, a coherent copy and the outer-block mixture.
    coherent = (x @ np.array([1, -1, 1j, -1j]) / 2)[:, :, None]
    mass = (abs(np.concatenate([x, coherent], axis=2))**2).sum(axis=1)
    mass = np.column_stack((mass, (mass[:, 0] + mass[:, 3]) / 2))
    left, right = words[:, 0] != 0, words[:, -1] != 0
    np.testing.assert_allclose(mass.sum(0), 1, atol=2e-12, rtol=0)
    return np.array([mass[mask].sum(0) for mask in (left, right, left & right)])


def trajectory(data, signs, launch, rate):
    words, _, _, cuts = data
    x = launch.copy()
    phase = np.exp(-1j * (cuts[:, :-1]**2).sum(1) / 108)[:, None, None]
    turns = [(np.eye(5) + s + np.exp(-2j * rate) * (np.eye(5) - s)) / 2
             for s in signs]
    with patch.object(tail.m, "RATE", rate):
        gates = [tail.m.gate(k, data, turns) for k in range(11)]
    records = [reports(x, words)]
    for count in range(1, 11):
        x *= phase
        for k in LAYERS[(count - 1) % 4]:
            gates[k](x)
        if rate == 0:
            np.testing.assert_allclose(x, launch * phase**count, atol=1e-13, rtol=0)
        records.append(reports(x, words))
    return np.array(records)


@pytest.mark.parametrize("side", "NP")
def test_signed_release(side):
    data, signs, launch = sector(side)
    live = trajectory(data, signs, launch, np.pi / 4)
    paused = trajectory(data, signs, launch, 0)
    weak = trajectory(data, signs, launch, np.pi / 40)
    np.testing.assert_allclose(live[0, :, -1], [0.5, 0.5, 0], atol=1e-13, rtol=0)
    assert not paused[:, 2].any()
    # These coherent probabilities also detect a missing idle electric phase.
    expected = 0.47559188 if side == "N" else 0.45830213
    assert abs(live[9, 2, 4] - expected) < 1e-8
    assert not live[:9, 0, 3].any()
    assert live[9, 2, 3] > 0 and weak[9, 0, 3] > 0
    assert weak[9, 2, 3] < 195e-6
    assert live[9, 2].min() > 195e-6
    means = live[[3, 5, 9], 2].mean(0)
    assert means.min() > 7770e-6
    print(side, "left, right, joint at 9", live[9], "means", means,
          "joint at 10", live[10, 2], "weak right launch", weak[9, 2, 3])
