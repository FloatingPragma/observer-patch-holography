"""Check the archive input, sharp openings, joint fronts, nulls and all monitored copies."""

from fractions import Fraction
from itertools import combinations
import json
import os
from pathlib import Path

import numpy as np
import pytest

from .... import sharp
from . import independent, registration as reg, replay, visibility


@pytest.fixture(scope="module")
def result():
    return reg.experiment(), json.loads(replay.RECEIPT.read_bytes())


def test_complete_primary(result):
    data, r = result
    assert data["manifest"] == r["manifest"] == reg.PIN
    assert len(data["contacts"]) == 24
    assert data["attempts"] == r["attempts"] == 65536
    seen = set()
    for name in ("path", "fork"):
        case = data[name]
        assert len(case["layers"]) == 3
        assert any(data["terminal_loads"][data["names"].index(h)] == 2 for h in case["homes"])
        counts, total = reg.enumerate_openings(data, case)
        assert Fraction(sum(counts.values()), total) == Fraction(47 if name == "path" else 3, 32768)
        group = [p for p in r["output"] if p["name"] == name]
        assert len(counts) == len(group) == (6 if name == "path" else 1)
        assert set(counts) == {(tuple(p["word"]), tuple(p["fields"])) for p in group}
        assert len({reg.opened_charges(w) for w, _ in counts}) == len(counts)
        assert all(reg.opened_charges(w).count(-3) == 1 for w, _ in counts)
        shots = [shot for p in group for shot in p["shots"]]
        assert len(shots) == (87 if name == "path" else 6)
        assert len(shots) == len(set(shots)) and seen.isdisjoint(shots)
        assert min(shots) >= 1 and max(shots) <= data["attempts"]
        seen.update(shots)


def test_addressed_draws(result):
    """Audit the rejected indices by loads, then replay each accepted opening in full."""
    data, r = result
    names, seed = data["names"], data["seed"]
    keys = [reg.BASE + h for h in names]
    assert data["initial"] == [sharp.stock(n, seed, 0, k) for n, k in
                               zip(data["initial_loads"], keys, strict=True)]
    archive = reg.registrations()
    accepted = {s: row for row in r["output"] for s in row["shots"]}
    guards = {name: [(names.index(h), load) for key, load in (("homes", 1), ("walls", 2))
                     for h in data[name][key]] for name in ("path", "fork")}
    pairs = data["contacts"]
    assert all(keys[i] < keys[j] for i, j in pairs)
    for shot in range(data["attempts"] + 1):
        loads = data["initial_loads"].copy()
        for i, j in pairs:
            total = loads[i] + loads[j]
            coin = (sharp.digest(b"reciprocal-seam-v5-odd", seed, shot, keys[i], keys[j])[0] & 1
                    if total % 2 else 0)
            loads[i] = total // 2 + coin
            loads[j] = total - loads[i]
        found = [name for name, guard in guards.items() if all(loads[i] == n for i, n in guard)]
        assert found == ([accepted[shot]["name"]] if shot in accepted else [])
        if shot and not found:
            continue
        word = data["initial"].copy()
        fields = []
        for i, j in pairs:
            arm = sharp.draw(word[i], word[j], 0, keys[i], keys[j], seed, shot)
            word[i], word[j] = arm.left, arm.right
            fields.append(arm.flux)
            if shot == 0:
                a, b = archive[names[i]], archive[names[j]]
                assert a[5][a[2].index(names[j])] == arm.flux == -b[5][b[2].index(names[i])]
        if shot:
            case = data[found[0]]
            assert [word[names.index(h)] for h in case["homes"]] == accepted[shot]["word"]
            assert [fields[k] for k in case["inside"]] == accepted[shot]["fields"]
        else:
            for guard in guards.values():
                assert all(loads[i] == data["terminal_loads"][i] for i, _ in guard)


def test_unknown_free_start(result):
    data, _ = result
    for name in ("path", "fork"):
        case = data[name]
        openings, _ = reg.enumerate_openings(data, case)
        for word, fields in openings:
            visibility.certify(case, word, fields)


def test_joint_measurements_and_fronts(result):
    data, r = result
    histories = []
    for row in r["output"]:
        word = row["word"]
        model = independent.Release(data[row["name"]], word, row["fields"])
        model.check(row, r)
        assert model.bound <= 7
        p = np.array(row["rates"])
        if row["name"] == "path":
            histories.extend(row["histories"])
            if word.index(5) in (0, 4):
                first = ({3: 1, 5: 2, 7: 3, 8: 4} if word[0] == 5 else
                         {2: 3, 4: 2, 5: 1, 6: 0})
                t = max(first)
                assert not p[:t, first[t]].any()
                assert p[t, first[t]] > 0.061
                independent.compare(model.first_passage(first), p[t, first[t]])
        else:
            assert sum(set("01234").issubset(h) for h in row["histories"]) == 63
            assert sum(len(set(h)) == 6 for h in row["histories"]) == 62
        assert len(row["front"]) == len(word) - 1
        assert {k for _, k, _ in row["front"]} == set(range(len(word))) - {word.index(5)}
        for t, k, v in row["front"]:
            assert not p[:t, k].any() and p[t, k] > 0
            edges = data[row["name"]]["edges"]
            layer = data[row["name"]]["layers"][(t - 1) % 3]
            pair, = [edges[j] for j in layer if k in edges[j]]
            change = v - p[t + 3]
            assert abs(change[k]) > 0.005
            assert set(np.flatnonzero(abs(change) > 1e-8)) == set(pair)
    assert len(histories) == 384
    assert sum(len(set(h)) == 5 for h in histories) == 379
    assert sum("0" in h and "4" in h and "4" in h[h.index("0"):] and "0" in h[h.index("4"):]
               for h in histories) == 358


def test_controls(result):
    data, r = result
    for row in r["output"]:
        p = np.array(row["rates"])
        diff = abs(p - row["interrupted"]).sum(axis=1) / 2
        assert diff[3] < 1e-8 and diff[6] > 0.12
        assert min(diff[[12, 24]]) > 0.03
        for i, j in combinations(range(p.shape[1]), 2):
            assert abs(p[:, i] - p[:, j]).max() > 0.1
        neutral = [5 if x == 5 else 4 for x in row["word"]]
        other = independent.Release(data[row["name"]], neutral, row["fields"])
        assert (abs(p - other.series()).sum(axis=1) / 2).max() > 0.4
    fork, = [row for row in r["output"] if row["name"] == "fork"]
    path, = [row for row in r["output"] if row["word"] == fork["word"][:5]]
    assert not any(path["fields"] + fork["fields"])
    a, b = np.array(path["rates"]), np.array(fork["rates"])
    np.testing.assert_array_equal(a[:3], b[:3, :5])
    assert 0.125 < b[3, 5] < 0.126
    np.testing.assert_allclose(a[3] - b[3, :5], [0, 0, b[3, 5], 0, 0], atol=2e-10)


def test_collider_replay():
    root = os.environ.get("OPH_LDC_ROOT")
    if not root:
        pytest.skip("Set OPH_LDC_ROOT to the pinned Large Defect Collider checkout")
    observed = json.loads(replay.render(replay.run(Path(root))))
    assert observed == json.loads(replay.RECEIPT.read_bytes())
