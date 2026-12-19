"""Independent audits of the assigned bit, observed response and matched controls."""

from collections import Counter
import json
import math

import numpy as np
import pytest

from . import feedback, reply, settle, twin, twin_run
from .test_reader import chart, compare, quadrature


def raw_order(seed):
    """Provenance only. Check the exchange mask against the unassigned error ranks."""
    rng = np.random.default_rng(seed)
    rng.integers(7, size=80)
    rng.permutation(80)
    rng.normal(size=(2, 120))
    rng.normal(size=(42, 4))
    rng.normal(size=120)
    lo, hi = rng.normal(size=(2, 120))
    return (hi > lo)[settle.rings(1)[1][:, 0]]


def independent_score(v):
    right = int((v > 0).sum())
    wrong = int((v < 0).sum())
    wealth = [
        math.exp(right * math.log1p(b) + wrong * math.log1p(-b))
        for b in (0.01, 0.025, 0.05, 0.1, 0.15, 0.2)
    ]
    z = v.sum(axis=1) / v.shape[1]
    mean = math.fsum(z) / len(z)
    se = math.sqrt(math.fsum((z - mean) ** 2) / (len(z) * (len(z) - 1)))
    return dict(
        guesses=right + wrong,
        right=right,
        log_e=math.log(math.fsum(wealth) / 6),
        mean=mean,
        se=se,
    )


def test_reply():
    doc = json.loads((settle.HERE / "reply.json").read_bytes())
    assert doc["source"] == settle.digest(feedback.VIEW / "manifest.json")
    homes, rev, ports = chart(1)
    counts = {tag: Counter() for tag in ("live", "control")}
    # Retain only the signed classifications, never whole histories.
    records = {tag: [] for tag in counts}
    trials = zip(feedback.BOOK.values(), reply.verified(feedback.VIEW), strict=True)
    for (tag, seed), (arm, info, p) in trials:
        assert tag == arm
        v = reply.station(arm, p)
        x, early, q, h, k, y, before, odd, direct, swapped = v
        n = info["writes"]
        counts[tag].update(
            spheres=1,
            writes=n,
            strict=info["strict"],
            no_source=int(n == 0),
            no_return=int(n < 2),
            swaps=int(swapped.sum()),
            opportunities=int(np.count_nonzero(y)),
            before=int(before.sum()),
            odd=int(odd.sum()),
            consecutive_odd=int(direct.sum()),
        )
        records[tag].append(v[:6].astype("i1"))
        if n < 2:
            assert not v[[2, 5, 6, 7, 8, 9]].any()
        if not n:
            continue
        local = p["offer"][0][:, [0, 4]]
        err = [
            np.linalg.norm(
                p["rate"][0] - quadrature(local[None], rev, ports, 2, sign)[0], axis=-1
            )
            for sign in (-1, 1)
        ]
        np.testing.assert_array_equal(h, np.where(err[1] <= err[0], 1, -1))
        np.testing.assert_array_equal(k, np.sign(local[:, 0].sum(axis=-1)))
        np.testing.assert_array_equal(feedback.decision(local, p["rate"][0]), k * h)
        np.testing.assert_array_equal(
            x, np.where(p["offer"][0, :, 2, 0] > p["offer"][0, :, 2, 1], 1, -1)
        )
        if n >= 2:
            assert tag == "live" or not swapped.any()
            np.testing.assert_array_equal(y > 0, raw_order(seed) ^ (swapped != 0))
            if tag == "live":
                np.testing.assert_array_equal(y, k * h)
        for i, (b, m, a, *_) in enumerate(homes):
            for t, pred in enumerate((early, q)[: min(n, 2)]):
                j = list(p["lab"][t, i, 1]).index(a)
                assert pred[i] == int(p["word"][t, i, 1, j]) // 27 - 1
            if n >= 2:
                slot = list(p["lab"][1, i, 0]).index(m)
                word = int(p["word"][1, i, 0, slot])
                total = word // 27 + word // 9 % 3
                seq = list(p["lab"][1, i, 1])
                gap = seq.index(a) - seq.index(b)
                assert (before[i], odd[i], direct[i]) == (
                    gap > 0,
                    total % 2,
                    gap == 1 and total % 2,
                )
    for tag, entries in records.items():
        ref = doc[tag]
        assert dict(counts[tag]) == {k: ref[k] for k in counts[tag]}
        x, early, q, h, k, y = np.stack(entries, axis=1)
        hit = k * x * q
        compare(sum(math.log1p(v / 12) for v in hit.sum(1)), ref["sphere_log_e"])
        for key, v in dict(
            reply=hit,
            early=k * x * early,
            blind=k * q,
            other=x * q * np.roll(k, -1, axis=1),
            first=h * x,
            second=y * q,
        ).items():
            compare(independent_score(v), ref[key])
            compare(reply.score(v), ref[key])
            if key in ref["corner0"]:
                compare(independent_score(v[:, :1]), ref["corner0"][key])
    assert doc["live"]["reply"]["log_e"] > math.log(1000)
    assert doc["live"]["sphere_log_e"] > math.log(1000)
    assert doc["control"]["reply"]["log_e"] < 0


def test_twins():
    doc = json.loads((settle.HERE / "twin.json").read_bytes())
    assert doc["source"] == settle.digest(twin_run.VIEW / "manifest.json")
    assert twin_run.ARMS == ("original", "reflected", "frozen")
    totals = Counter()
    witnesses = {}
    writes = Counter()
    peak = 0.0
    for key, info, arms in twin.load(twin_run.VIEW):
        orig, mirror, held = arms
        record = twin.check(info, arms)
        totals.update(starts=1)
        for arm in twin_run.ARMS:
            writes[arm] += info[arm]["writes"]
            assert len(info[arm]["full"]) == 64
        assert info["original"]["swapped"] == info["frozen"]["swapped"]
        assert (
            info["original"]["strict"]
            == info["reflected"]["strict"]
            == info["frozen"]["strict"]
        )
        if record is None:
            continue
        assert info["original"]["swapped"] != info["reflected"]["swapped"]
        assert (raw_order(int(key))[0] ^ info["original"]["swapped"]) == (
            record["original"]["y"] > 0
        )
        for column in ("lab", "word", "rate", "hand", "close"):
            np.testing.assert_array_equal(orig[column], held[column])
        np.testing.assert_array_equal(mirror["offer"][0, 0], -orig["offer"][0, 0, ::-1])
        np.testing.assert_array_equal(mirror["offer"][1, 0], orig["offer"][1, 0, ::-1])

        def at_m(row):
            slot = list(row["lab"][1, 1]).index(8)
            c = int(row["word"][1, 1, slot])
            return c // 27, c // 3 % 3 - c // 27

        lo, g = at_m(orig)
        hi, j = at_m(mirror)
        effect = (lo - hi) * record["K"] * record["H"]
        assert effect in (0, 1)
        assert record["delta"] == effect
        error = abs(orig["close"][1, 1] - mirror["close"][1, 1] - (g - j))
        peak = max(peak, error)
        assert error <= 1e-12
        changed = abs(orig["hand"][1, 2]) != abs(mirror["hand"][1, 2])
        direct = record["original"]["direct"]
        assert not direct or effect == 1
        totals.update(
            replies=1,
            direct=direct,
            response=effect,
            closing=g != j,
            both=bool(effect and g != j),
            mask=bool(changed),
        )
        if effect or g != j or changed:
            witnesses[key] = record
    assert totals == {k: doc[k] for k in totals}
    assert writes == doc["writes"]
    assert peak == pytest.approx(doc["max_error"], abs=1e-18)
    compare(witnesses, doc["witnesses"])
    assert totals["response"] > totals["both"] > 0


def test_reject_false_decision():
    _, _, p = next(reply.verified(feedback.VIEW))
    local = p["offer"][0][:, [0, 4]]
    local[0, 0, 0] = -local[0, 0, 1]
    with pytest.raises(ValueError, match="key tie"):
        feedback.decision(local, p["rate"][0])
    p["offer"][1, 0, 0] = p["offer"][1, 0, 0, ::-1]
    with pytest.raises(AssertionError):
        reply.station("live", p)
