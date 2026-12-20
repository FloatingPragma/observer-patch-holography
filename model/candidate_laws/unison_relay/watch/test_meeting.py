"""Backtrack each first read independently and audit its conditional odds."""

import json
from math import fsum, log, sqrt
from pathlib import Path

import numpy as np
import pytest

from ...unison_reply import front, packet
from .. import trace
from ..belt import interval_runs, mail_runs
from ..echo.test_echo import compare
from . import meeting


def backwards(words, lab, signs, site, load):
    """Walk backwards from the detector, following the last changed slot."""
    reverse = []
    for k in reversed(range(len(words))):
        last = k == len(words) - 1
        slots = words[k, site]
        changed = slots // 27 != slots // 3 % 3
        final = slots[-1] // 3 % 3
        assert final == (1 if last else load)
        assert bool(np.any(changed) and final == 1) == last
        assert bool(signs[k, site]) == last
        stop = 3
        while stop:
            local = words[k, site, :stop]
            hits = np.flatnonzero(local // 27 != local // 3 % 3)
            if not hits.size:
                break
            j = hits[-1]
            src = int(lab[k, site, j])
            (at,) = np.flatnonzero(lab[k, src] == site)
            own = words[k, site, j]
            other = words[k, src, at]
            assert (own // 27, own // 9 % 3, own // 3 % 3, own % 3) == (
                other // 9 % 3,
                other // 27,
                other % 3,
                other // 3 % 3,
            )
            assert other // 27 == load
            reverse.append([k + 1, src, site])
            site, stop = src, at
    return site, reverse[::-1]


def odds(observations):
    """Observed sign odds plus the Bernoulli mean and standard deviation."""
    p = [x["prob"]["nominal"] for x in observations]
    observed = [x["sign"] > 0 for x in observations]
    results = {}
    for key in meeting.TESTS[1:]:
        other = [x["prob"][key] for x in observations]
        plus = [log(a) - log(b) for a, b in zip(p, other, strict=True)]
        minus = [log(1 - a) - log(1 - b) for a, b in zip(p, other, strict=True)]
        results[key] = dict(
            gain=fsum(
                a if hit else b for a, b, hit in zip(plus, minus, observed, strict=True)
            ),
            expected=fsum(
                b + t * (a - b) for a, b, t in zip(plus, minus, p, strict=True)
            ),
            sd=sqrt(
                fsum(
                    t * (1 - t) * (a - b) ** 2
                    for a, b, t in zip(plus, minus, p, strict=True)
                )
            ),
        )
    return dict(
        count=len(p), positive=sum(observed), expected=fsum(p), comparisons=results
    )


@pytest.mark.parametrize(
    "source,name", [(interval_runs, "meeting"), (mail_runs, "second")]
)
def test_uninterrupted(source, name):
    rows = []
    for key, arm in source.load():
        i, t, h = arm
        w = front._words(i)
        probabilities = trace.probabilities(arm)
        trial = meeting.trial(*arm)
        assert trial["ledger"]["write"] == len(h)
        assert trial["D"]["home"] != trial["V"]["home"]
        for name_h, load, origin in (("D", 2, 11), ("V", 0, 1)):
            row = trial[name_h]
            site = row["home"]
            assert backwards(w, t["lab"], h, site, load) == (origin, row["legs"])
            assert row["sign"] == h[-1, site]
            assert row["prob"]["nominal"] == pytest.approx(
                probabilities[-1, site], abs=1e-10
            )
            if not trial["q"]:
                assert row["prob"]["nominal"] == row["prob"]["no_cut"]
        if not rows:
            no_exchange = trace.probabilities(arm, relay=False)
            for row in (trial["D"], trial["V"]):
                assert row["prob"]["no_exchange"] == pytest.approx(
                    no_exchange[-1, row["home"]], abs=1e-10
                )
        rows.append(dict(key=key, **trial))
    assert len(rows) == 48
    saved = json.loads(Path(__file__).with_name(name + ".json").read_bytes())
    assert saved["receipt"] == packet.digest(source.BOOK)
    compare(rows, saved["rows"])
    hands = ("D", "V")
    compare(odds([r[k] for r in rows for k in hands]), saved["joint"])
    for k in hands:
        compare(odds([r[k] for r in rows]), saved["by_hand"][k])
    for q in (-1, 0, 1):
        compare(
            odds([r[k] for r in rows if r["q"] == q for k in hands]),
            saved["by_q"][str(q)],
        )


def test_terminal_sign_is_a_withheld_outcome():
    _, (i, t, h) = next(interval_runs.load())
    trial = meeting.trial(i, t, h)
    detector = trial["D"]["home"]
    changed = h.copy()
    changed[-1, detector] *= -1
    altered = meeting.trial(i, t, changed)
    assert altered["V"] == trial["V"]
    assert altered["D"]["prob"] == trial["D"]["prob"]
    assert altered["D"]["sign"] == -trial["D"]["sign"]
    changed[-1, detector] = 0
    with pytest.raises(ValueError, match="no terminal read"):
        meeting.trial(i, t, changed)
    corrupted = {**t, "lo": t["lo"].copy()}
    corrupted["lo"][0, 0] = t["hi"][0, 0]
    with pytest.raises(AssertionError):
        meeting.forecast(i, corrupted)
