"""Check the first broken transfer and all later transfers from agreed deliveries."""

import json
import numpy as np

from ...unison_reply import front, packet
from . import hand_runs as driver
from .runs import PAIRS


def appointments(info, loads, close, signs):
    """Local priority forecast. Inputs end on B−1."""
    scores = {}
    for e, (a, b) in enumerate(PAIRS):
        d = loads[a] - loads[b]
        debit = (1 + signs[a] + signs[b]) / 2
        scores[a, b] = scores[b, a] = d * close[e] - abs(d) * debit
    return np.array(
        [
            sorted(peers, key=lambda x: -scores[m, x])
            for m, peers in enumerate(info["partners"])
        ]
    )


def check_prefix(intent, b, c):
    """Input mirror b, treated mirror c. j is the zero-based test write."""
    j = intent["write"]
    i, t, h = b
    k, u, p = c
    for field in (
        "level",
        "faces",
        "neighbors",
        "ballots",
        "partners",
        "initial_loads",
    ):
        if i[field] != k[field]:
            raise ValueError("opening")
    if i["stop_flags"][: j + 1] != k["stop_flags"][: j + 1]:
        raise ValueError("consent")
    np.testing.assert_array_equal(front._words(i)[:j], front._words(k)[:j])
    # On the test write itself the offers and pre-update loop readings
    # also have the same inputs. Only later readings can depend on movement.
    for channel in t:
        stop = j + int(channel in ("lo", "hi", "rate"))
        np.testing.assert_array_equal(t[channel][:stop], u[channel][:stop], strict=True)
    np.testing.assert_array_equal(h[: j - 1], p[: j - 1], strict=True)
    homes = intent["homes"]
    changed = np.flatnonzero(h[j - 1] != p[j - 1]).tolist()
    if (
        not set(changed) <= set(homes)
        or np.flatnonzero(p[j - 1]).tolist() != intent["active"]
    ):
        raise ValueError("untargeted sign change")
    return p[j - 1, homes].tolist()


def score(name, intent, a, b, c):
    signs = check_prefix(intent, b, c)
    j = intent["write"]
    i, t, h = a
    k, u, p = c
    if h[j - 1, intent["homes"]].tolist() != intent["signs"]:
        raise ValueError("wrong target")
    loads = front._words(k)[j - 1, :, -1] // 3 % 3
    adjacent = sorted(
        {n for x in intent["homes"] for n in k["neighbors"][x] if loads[n] != 1}
    )
    # Same mirror prefix except for the last signs. Check both forecasts.
    for _, tape, hand in (b, c):
        forecast = appointments(k, loads, u["close"][j - 1], hand[j - 1])
        np.testing.assert_array_equal(forecast, tape["lab"][j])
    changed = np.flatnonzero(np.any(b[1]["lab"][j] != u["lab"][j], axis=1)).tolist()
    f, g = map(driver.movement, (a, c))
    next_break = driver.breach(f, g)
    if next_break is not None and next_break <= j:
        raise ValueError("earlier movement")
    orders = bool(np.array_equal(t["lab"][j], u["lab"][j]))
    words = bool(np.all(front._words(i)[j] + front._words(k)[j] == 80))
    motion = bool(np.array_equal(f[j], -g[j]))
    if orders and not (words and motion):
        raise ValueError("matched order failed to reverse movement")
    return dict(
        name=name,
        homes=intent["homes"],
        targets=intent["signs"],
        observed=signs,
        adjacent=adjacent,
        changed_lists=changed,
        write=j + 1,
        target_met=signs == intent["signs"],
        prior_all=bool(np.array_equal(h[j - 1], p[j - 1])),
        orders=orders,
        complemented_words=words,
        movement=motion,
        same_duration=len(f) == len(g),
        through_consent=next_break is None,
        next_break=next_break,
        original=len(f),
        mirror=len(b[2]),
        treated=len(g),
    )


def summarize(rows):
    return dict(
        attempts=len(rows),
        draws=sum(len(r["homes"]) for r in rows),
        **{
            key: sum(r[key] for r in rows)
            for key in (
                "target_met",
                "prior_all",
                "orders",
                "complemented_words",
                "movement",
                "same_duration",
                "through_consent",
            )
        },
    )


def report():
    data = [score(*row) for row in driver.load()]
    joint = [r for r in data if r["name"].endswith("-all")]
    single = [r for r in data if not r["name"].endswith("-all")]
    isolated = [r for r in data if len(r["homes"]) == 1]
    return dict(
        receipt=packet.digest(driver.BOOK),
        settled=len(data),
        seals=len(data) * 20,
        writes=sum(r["treated"] for r in data),
        joint=summarize(joint),
        single=summarize(single),
        isolated=dict(
            attempts=len(isolated),
            adjacent=sum(bool(r["adjacent"]) for r in isolated),
            reranked=sum(bool(r["changed_lists"]) for r in isolated),
            movement=sum(r["movement"] for r in isolated),
        ),
        rows=data,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1, allow_nan=False))
