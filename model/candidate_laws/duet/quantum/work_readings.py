"""Replay the eight controlled L0 transfers in WORK_CLOCK.md."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

from .. import candidate as d
from .instrument import event
from .work_clock import QUESTIONS, forecast

RECEIPT = Path(__file__).with_suffix(".json")
PANEL = dict(enumerate(product((-1, 1), (False, True), (8, 9)), start=21372000))


def opening(seed):
    sign, stop, price2 = PANEL[seed]
    loads = np.ones(20, int)
    loads[4 if stop else 0] += sign
    loads[1] -= sign
    sim = d.ExponentialRepair(loads, *d.graph())
    sim.reserve2[:] = d.MINIMUM2
    sim.reserve2[[0, 1, 4]] = (7, 7, price2)
    sim.reserve2[13] += 20 * d.INITIAL2 - sim.reserve2.sum()
    sim.energy2 = sim.total()
    sim.check()
    return sim


def admit(sim, rng, pair, bit, kind="load"):
    op = event(sim, pair, bit, kind)
    for _ in range(512):
        row, replies = sim.compare(op, rng)
        if row["outcome"] != "waiting":
            return row, replies
    raise RuntimeError("no joint response within the replay budget")


def window(sim, rng, home, donor, n=QUESTIONS):
    """The first bit is the reader's. Keep both answers for the replay digest."""
    op = event(sim, (home, donor), 1, "reserve")
    answers = bytearray()
    for _ in range(n):
        row, (a, b) = sim.compare(op, rng)
        assert row["outcome"] in ("waiting", "empty_reserve")
        assert (a["home"], b["home"]) == (home, donor)
        answers.append((a["answer"] == "ready") + 2 * (b["answer"] == "ready"))
    return sum(bit & 1 for bit in answers), sha256(answers).hexdigest()


def payouts(sim, rng, sender, receiver):
    count = 0
    while True:
        row, _ = admit(sim, rng, (sender, receiver), 0, "reserve")
        if row["outcome"] == "empty_reserve":
            return count
        assert row["outcome"] == "transferred"
        assert row["after"]["reserve2"][1] - row["before"]["reserve2"][1] == 1
        count += 1


def trial(seed, n=QUESTIONS):
    sign, stop, _ = PANEL[seed]
    sim = opening(seed)
    rng = np.random.default_rng(seed)
    launch, _ = admit(sim, rng, (0, 4), int((sign > 0) == stop))
    assert launch["outcome"] == "odd" and launch["before"]["load"] != launch["after"]["load"]
    left, first = window(sim, rng, 0, 6, n)
    row, replies = admit(sim, rng, (0, 1), int(sign < 0))
    assert replies[-1]["kind"] == "phase" and replies[-1]["home"] == 1
    middle = replies[-1]["answer"] in (1, 2)
    right, second = window(sim, rng, 1, 2, n)
    return dict(
        seed=seed,
        left=left,
        right=right,
        middle=middle,
        left_sha256=first,
        right_sha256=second,
        before2=row["before"]["reserve2"][0],
        after2=row["after"]["reserve2"][1],
        crossing=row["outcome"],
        edge=row["after"]["electric"][0],
        received2=payouts(sim, rng, 1, 2),
        received6=payouts(sim, rng, 0, 6),
    )


def check(row):
    """Compare two forecasts with the withheld record and the recipients' counts."""
    before, after, middle = row["left"], row["right"], row["middle"]
    change = forecast(before, after)
    prices = forecast(before, after, middle)
    sign, stop, initial = PANEL[row["seed"]]
    assert row["edge"] == -sign
    assert row["crossing"] == ("strict" if stop else "odd")
    x, y = row["before2"], row["after2"]
    assert x == initial - 1 and y - x == 2 * stop - 1
    assert row["received2"] == y - d.MINIMUM2 and row["received6"] == 2 * stop
    assert change == dict(change2=y - x)
    assert prices == dict(change2=y - x, before2=x, after2=y, payments=row["received2"])


def verify(replay=False):
    if not __debug__:
        raise RuntimeError("run with assertions enabled")
    rows = json.loads(RECEIPT.read_text(encoding="utf-8"))
    assert [r["seed"] for r in rows] == list(PANEL)
    for row in rows:
        check(row)
        if replay:
            assert trial(row["seed"]) == row, row["seed"]
    return rows


if __name__ == "__main__":
    print(f"Replayed {len(verify(replay=True))} transfers.")
