"""Independent detector forecasts and coupled-draw accounting on the fixed panel."""

import json
from functools import lru_cache

import numpy as np
import pytest

from ...chime import ports
from ...unison_loom import connection
from ...unison_spindle.law import STEP
from ...unison_weave.law import PLUS, TEST, setup
from .. import trace
from . import order_clock as oc
from . import remote


@lru_cache(maxsize=1)
def results():
    return oc.report()


def test_report():
    r = results()
    saved = json.loads((remote.HERE / "order_clock.json").read_bytes())
    assert r["receipt"] == saved["receipt"] and r["executions"] == 384
    assert r["first_at_consent"] == 384
    settings = json.loads((remote.HERE / "remote_score.json").read_bytes())
    assert r["selected"] == [x[0] for x in settings["trials"]]
    for key in ("primary", "opposite", "neutral"):
        row = r[key]
        assert row["arms"] == row["read"] == 128
        assert row["changed"] == row["differing_forecasts"] == saved[key]["changed"]
        assert row["log_ratio"] == pytest.approx(saved[key]["log_ratio"], abs=1e-8)
        assert row["log_ratio"] < r["cutoff"]
    assert r["neutral"]["log_ratio"] == 0 and r["primary"]["changed"] == 82
    assert r["reversal"] == saved["reversal"]
    assert r["max_contrast_error"] < 1e-10 and r["max_held_replay_error"] < 1e-10
    for key, row in r["cases"].items():
        ref = saved["cases"][key]
        np.testing.assert_allclose(row["plus"], ref["plus"], atol=1e-9, rtol=0)
        assert dict(row, plus=None) == dict(ref, plus=None)


def opposite_reader(info, tape, baseline, read):
    """Use upper words, direct spectral links and the paired neutral order."""
    mesh = connection.Mesh(info)
    ports_at = setup(info)[-1]
    edges = {tuple(pair): e for e, pair in enumerate(mesh.ends)}
    lo, hi = mesh.ends.T
    words = oc.front._words(info)
    home, v = oc.SITE, PLUS.copy()
    for k, lab in enumerate(tape["lab"]):
        z = (tape["lo"][k] - tape["hi"][k]) / np.sqrt(12)
        u = np.expm1(1j * z[:, None, None])
        turns = np.eye(5) + u * ports.P[ports_at] + u.conj() * ports.Q[ports_at]
        if not k:
            links, electric = turns.copy(), np.zeros_like(turns)
        high = words[k, hi, (lab[hi] == lo[:, None]).argmax(1)]
        gain = high // 27 - high // 3 % 3
        v = STEP @ v
        if k < oc.WAIT:
            for peer in baseline["lab"][k, home]:
                e = edges[min(home, peer), max(home, peer)]
                v = (turns[e] if home < peer else turns[e].conj().T) @ v
        else:
            for a, b in oc.front._contacts(lab):
                if home not in (a, b):
                    continue
                e = edges[a, b]
                v = (turns[e] if home == a else turns[e].conj().T) @ v
                if gain[e]:
                    v = (links[e] if home == a else links[e].conj().T) @ v
                    home = a + b - home
        if k == read[0]:
            assert home == read[1]
            return abs(np.vdot(TEST[home % 2], v)) ** 2
        links, electric = mesh.step(links, electric, gain)
    raise AssertionError("read not reached")


def test_blind_replay_and_slots():
    rows = results()["cases"]
    checks = {}
    for key, (info, t, h) in remote.load():
        row = rows[key]
        k, j = row["write"] - 1, row["site"]
        assert row["draw"] == np.count_nonzero(h[:k]) + np.count_nonzero(h[k, :j])
        assert row["sign"] == h[k, j]
        n = int(key.split("-")[0])
        if n in (0, 1, 2, 9, 109, 127):
            checks[n, row["source"]] = (info, t, h)
    for (n, s), (info, t, h) in checks.items():
        row = rows[f"{n}-{s + 1}"]
        where = (row["write"] - 1, row["site"])
        # Only the opposite reader sees the neutral packet.
        tape = {x: t[x] for x in ("lab", "lo", "hi")}
        blank = (info, tape, np.zeros_like(h))
        actual = trace.probabilities(blank)[where]
        erased = opposite_reader(info, tape, checks[n, 0][1], where)
        np.testing.assert_allclose([actual, erased], row["plus"], atol=1e-10, rtol=0)


def test_paired_thresholds():
    r = results()
    ll = []
    for n in range(remote.N):
        a, b = (r["cases"][f"{n}-{j}"] for j in (0, 2))
        p, q = np.array(a["plus"]), np.array(b["plus"])
        if a["draw"] != b["draw"]:
            first = min((a, b), key=lambda x: x["draw"])
            value = np.array(first["plus"])
            if first["sign"] < 0:
                value = 1 - value
        elif a["sign"] == b["sign"]:
            value = np.minimum(p, q) if a["sign"] > 0 else 1 - np.maximum(p, q)
        else:
            value = a["sign"] * (p - q)
        ll.append(np.log(value))
    joint = r["paired_first_draw"]
    assert joint["by_size"] == [0, 68, 60]
    np.testing.assert_allclose(np.sum(ll, axis=0), joint["log_scores"])
    assert joint["log_ratio"] == pytest.approx(7.85234079)
    assert joint["smallest_leave_one_out"] > r["cutoff"]
    missing = {"draw": None}
    assert oc.first_draw(missing, missing)[0] == 0
    assert oc.first_draw(missing, a)[0] == 1
