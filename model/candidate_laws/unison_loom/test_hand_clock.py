"""Check timing of the alternative hand phases, exclusions and score units."""
from itertools import product
import json

import numpy as np
import pytest
from scipy.linalg import expm

from ..chime import ports, sphere
from ..unison_dwell.read import receive
from ..unison_weave import law as weave
from . import hand_clock as hc
from . import reader, tick


def test_serial_phase_before_crossing():
    info, tape, signs, _ = receive(hc.HERE/"records"/"L1-7092")
    diff = tape["lo"]-tape["hi"]
    corners = hc.addresses(info["faces"])
    ticks = hc.increments(tape["rate"], corners)
    forecast = hc.predict(info, diff, ticks)
    visits, pairs, indices, port = weave.setup(info)
    w = sphere._codes(info).reshape(len(visits), -1, 3).astype(int)
    ask = np.any(w//27 != w//3 % 3, axis=2).T
    np.testing.assert_array_equal(ask, signs != 0)
    links = reader.replay(info, tape, ask, report=True)["U"]
    h = forecast["height"]
    rates = dict(ordinary=np.ones_like(h), height=h, squared=h**2,
                 zero=np.zeros_like(h), equal_total=h/h.mean(), counted=ticks)
    states = {k: np.tile(weave.PLUS, (len(visits), 1)) for k in rates}
    for t, U in enumerate(links):
        # Apply each proposed turn directly, with the original ordered
        # appointments and matrix exponentials rather than the batch reader.
        for key, psi in states.items():
            psi[:, 3:] *= np.exp(-1j*np.pi/6*rates[key][t, :, None])
        stay = ask[t].copy()
        for (a, b), e in zip(pairs, indices, strict=True):
            turn = expm(1j*ports.H[port[e]]*diff[t, e]/np.sqrt(12))
            word = w[a, t, visits[a].index(b)]
            moved = abs(word//27-word//9 % 3) == 1 and word//27 != word//3 % 3
            if moved:
                stay[[a, b]] = False
            for psi in states.values():
                x, y = turn @ psi[a], turn.conj().T @ psi[b]
                if moved:
                    x, y = U[e].conj().T @ y, U[e] @ x
                psi[a], psi[b] = x, y
        np.testing.assert_array_equal(forecast["stay"][t], stay)
        for key, psi in states.items():
            p = np.zeros(len(visits))
            for a in np.flatnonzero(ask[t]):
                p[a] = abs(np.vdot(weave.TEST[a % 2], psi[a]))**2
                psi[a] = weave.PLUS
            np.testing.assert_allclose(p, forecast["prob"][key][t], rtol=0, atol=2e-13)


def test_clock_prefix_and_separate_detectors(monkeypatch):
    key = "L1-6092"
    args = info, tape, signs, _ = receive(hc.HERE/"records"/key)
    corners = hc.addresses(info["faces"])
    assert corners[0] == 13
    counted = hc.increments(tape["rate"], corners)
    np.testing.assert_array_equal(counted[:4], hc.increments(tape["rate"][:4], corners))
    local, _, _ = tick.trial(info, tape)
    assert (np.flatnonzero(counted[:, 0])+1).tolist() == local["tick_writes"]
    monkeypatch.setattr(hc, "receive", lambda _: args)
    y, p = hc.trial(key)["all"]
    signs *= -1
    tape["rate"][:] = 0
    tape["close"][:] = 0
    other, alt = hc.trial(key)["all"]
    np.testing.assert_array_equal(other, ~y)
    for k in p:
        if k != "counted":
            np.testing.assert_array_equal(alt[k], p[k])
    np.testing.assert_allclose(alt["counted"], alt["zero"], rtol=0, atol=1e-13)
    assert np.max(abs(p["counted"]-alt["counted"])) > .01


def test_exact_binary_contrast():
    p, q = np.array([.52, .03, .95]), np.array([.32, .45, .85])
    signs = np.asarray(list(product([False, True], repeat=3)))
    a, b = [np.prod(np.where(signs, v, 1-v), axis=1) for v in (p, q)]
    scores = np.log(a/b)
    result = hc.contrast(signs[2], p, q)
    assert result["nats"] == pytest.approx(scores[2])
    for key, weights in (("ordinary", a), ("alternative", b)):
        mean = weights @ scores
        sd = np.sqrt(weights @ (scores-mean)**2)
        assert result[key] == pytest.approx([mean, sd])
    assert np.exp(-result["neg_log_affinity"]) == pytest.approx(np.sqrt(a*b).sum())


def test_replay_all_deliveries():
    result = hc.run()
    saved = json.loads((hc.HERE/"hand_clock.json").read_text())
    assert result["omit"] == "L2-6093"
    for size, group in ((984, "L1"), (5272, "L2"), (3919, "shorter")):
        assert result[group]["all"]["n"] == size
        for subset, data in result[group].items():
            old = saved[group][subset]
            assert (data["n"], data["plus"]) == (old["n"], old["plus"])
            for name, row in data["controls"].items():
                for k, value in row.items():
                    assert value == pytest.approx(old["controls"][name][k], abs=1e-8)
    assert result["L2"]["stay"]["n"] == 176
    assert result["L2"]["stay"]["controls"]["height"]["nats"] < 0
