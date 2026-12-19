"""Check support against the matched interventions and a deliberately weaker input."""

from base64 import b64decode
import json
import numpy as np
import pytest

from . import packet as paired
from . import support as s


def test_replay():
    frozen = json.loads(s.FILE.read_bytes())
    assert s.report() == frozen
    assert (
        frozen["winner_sha256"]
        == "7f2a76b85b14e34deeecd2fa71f5ab91da605cfe2eb9e2e7352ba648704ed51d"
    )
    assert [r["history"][-1][1] for r in frozen["cases"].values()] == [
        17,
        18,
        6,
        15,
        6,
        14,
    ]
    for row in frozen["cases"].values():
        assert all(
            gap > 0 and vacancy and double
            for _, gap, _, _, vacancy, double in row["history"]
        )


@pytest.fixture(scope="module")
def inputs():
    info, data = s.packet.load()
    doc = json.loads(s.FILE.read_bytes())
    raw = np.frombuffer(b64decode(doc["lower_wins"]), dtype="u1")
    coins = np.unpackbits(raw).reshape(len(doc["writes"]), 1920).astype(bool)
    return info, data, dict(zip(doc["writes"], coins, strict=True))


def test_interventions(inputs):
    # These compact observations are the six separately settled spheres.
    view, _ = paired.load()
    for name, (first, h, _, last) in s.run.CASES.items():
        arm = view[name]
        for t, masks in s.support(*inputs, first, h, last):
            assert not masks["roots"][1279 - h]
            assert not arm["diff"][t - 1, ~masks["gain"]].any()
            assert not (arm["changed"][:3, ~masks["words"]] == t).any()
            assert not (arm["front"][0, ~masks["close"]] == t).any()
            if t == first:
                key = ("b" if h else "a") + "lo"
                assert np.any(arm[key][t - 1] != view["base"][key][t - 1])
                if name in ("b15", "b109"):
                    assert arm["diff"][t - 1].any()


def test_inconsistent_observed_winner(inputs):
    info, data, coins = inputs
    first, h, j, last = s.run.CASES["b15"]
    (e,) = np.flatnonzero((s.layout(info).pair == sorted((h, j))).all(axis=1))
    bad = coins[first].copy()
    bad[e] = ~bad[e]
    with pytest.raises(ValueError, match="opening disagrees with word"):
        next(s.support(info, data, {first: bad}, first, h, last))


def test_winner_information_matters(inputs, monkeypatch):
    # A loss-of-information control. No alternative readings are generated.
    exact = s.interval

    def unmeasured(peer, twin, code, wins, offered, *rest):
        even = (code // 27 + code // 9 % 3) % 2 == 0
        return exact(peer, twin, code, wins, offered | even, *rest)

    monkeypatch.setattr(s, "interval", unmeasured)
    first, h, _, last = s.run.CASES["b15"]
    assert any(m["roots"][0] for _, m in s.support(*inputs, first, h, last))


def test_reordering():
    fixed = np.array([[True, False, True], [True, True, True], [False, False, False]])
    ok = s.orders(fixed)
    assert ok.sum(axis=1).tolist() == [3, 1, 6]
    assert all(list(p).index(0) < list(p).index(2) for p in s.P[ok[0]])
