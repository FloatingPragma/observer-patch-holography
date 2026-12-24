"""Two blind Janus Crossing receivers and one comparison at three resolutions."""

from hashlib import sha256
import json
from pathlib import Path

from . import contrast as c, law, trial

RECORD = Path(__file__).with_name("region.json")
HOMES = (43, 51)
POSITION = 3


def calibrate(singles):
    return [list(c.shares(singles, POSITION, HOMES, q)) for q in c.TESTS]


def launch(i):
    raw = sha256(f"Crossing region {i}".encode("ascii")).digest()
    a = int.from_bytes(raw[-10:], "big") & ~c.BOTH
    return a | ((i & 1) << 74) | ((i >> 1 & 1) << 76)


def label(opening):
    """Two free first signs per triple, in channel order."""
    return tuple(int(opening[i].x < 0) for i in (1, 2, 4, 5))


def report(log, questions):
    assert len(log) == POSITION + 2
    return label(log[0].reply), tuple(c.answer(log, q) for q in questions)


def run(masks):
    batch = trial.Batch(1, 14628000)
    matches = [0, 0, 0]
    correct = 0
    for i in range(64):
        books = c.release(batch, launch(i), c.BASE)
        (left, u), (right, v) = [
            report(books[h][: POSITION + 2], questions)
            for h, questions in zip(HOMES, zip(*masks, strict=True), strict=True)
        ]
        predicted = tuple(a ^ b for a, b in zip(u, v, strict=True))
        actual = tuple(law.products(books[h][1].reply)[0] for h in c.SENDERS)
        assert predicted == actual
        correct += 1
        for k in range(3):
            matches[k] += int(left[: 2 * k] == right[: 2 * k])
    return batch.receipt(dict(masks=masks, correct=correct, matches=matches))


if __name__ == "__main__":
    receipt, singles, _ = c.measure(0)
    assert receipt == json.loads(c.RECORD.read_text(encoding="utf-8"))[0]
    RECORD.write_text(
        json.dumps(run(calibrate(singles)), indent=2) + "\n", encoding="utf-8"
    )
