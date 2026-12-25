"""An observer comparison at 23 and a separate paired audit of signed turns."""

import json
from pathlib import Path

from ..janus_carry.law import field
from . import trial

RECORD = Path(__file__).with_name("turns.json")


def local(received):
    words = dict(received)
    return "".join("1" if field(words[h]) < 0 else "0" for h in (20, 21, 22))


def directions(books):
    return [(p.q, p.w) for book in books for entry in book if entry.reply for p in entry.reply]


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    batches = {arm: trial.Batch(14716000) for arm in ("A", "B")}
    products = {arm: [] for arm in batches}
    for i in range(8):
        launch = sum((i >> k & 1) << h for k, h in enumerate((28, 36, 37)))
        requests = {}
        for arm, batch in batches.items():
            books, _ = batch.settle(trial.ARMS[arm], launch)
            # Entry zero is the opening, entry one is the launch.
            products[arm].append(local(books[23][3].received))
            requests[arm] = directions(books)
        assert requests["A"] == requests["B"]
        assert len(requests["A"]) == 80 * 12 * 3
    return {arm: batch.receipt(products[arm]) for arm, batch in batches.items()}


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
