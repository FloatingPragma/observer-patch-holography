"""Two blind Janus Crossing receivers and one comparison at three resolutions."""

from hashlib import sha256
import json
from pathlib import Path

from . import contrast as c, law, trial

RECORD = Path(__file__).with_name("region.json")
MATCHED = RECORD.with_name("matched.json")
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


def matched(arm, singles):
    """Change either or both authors while keeping the observed books identical."""
    near = trial.neighbours(1)
    seed = 14628047
    original = launch(47)
    d = c.BASE ^ (c.SWITCH if arm else 0)
    pages = sha256()
    journals = sha256()
    masks = []

    def settle(flip):
        a = original ^ flip
        books = law.settle(1, seed, opening=0, launch=(a, a ^ d), order=len(masks) % 3)
        trial.check(books, near)
        pages.update(trial.encoded(books))
        journals.update(sha256(repr(books).encode("ascii")).digest())
        masks.append(hex(a))
        return books

    baseline = settle(0)
    views = [((h,), 3) for h in HOMES] + [(HOMES, 2)]
    if arm:
        views.append((HOMES, 3))
    for homes, t in views:
        _, hidden = c.calibrate(singles, homes, t)
        # One representative for each of the four possible changes at the authors.
        flips = {0: 0}
        for v in hidden:
            for x in tuple(flips.values()):
                flips.setdefault((v ^ x) & c.BOTH, v ^ x)
        for target in (*c.TESTS, c.BOTH):
            changed = settle(flips[target])
            assert all(changed[h][: t + 2] == baseline[h][: t + 2] for h in homes)
            for h in c.SENDERS:
                before = law.products(baseline[h][1].reply)[0]
                after = law.products(changed[h][1].reply)[0]
                assert before ^ after == ((target >> h) & 1)
    return dict(
        first=seed,
        count=len(masks),
        launches=masks,
        pages=pages.hexdigest(),
        journals=journals.hexdigest(),
    )


if __name__ == "__main__":
    checks = []
    for arm, ref in enumerate(json.loads(c.RECORD.read_text(encoding="utf-8"))):
        receipt, singles, _ = c.measure(arm)
        assert receipt == ref
        if not arm:
            fresh = run(calibrate(singles))
        checks.append(matched(arm, singles))
    for path, results in ((RECORD, fresh), (MATCHED, checks)):
        path.write_text(json.dumps(results, indent=2) + "\n", encoding="utf-8")
