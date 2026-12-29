"""An exchange can mix two different request signs in the split control."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
import json

from ..janus import network
from ..janus_exchange.audit import check, digest
from . import audit, law, reader


def forecast(current, old, partner, h):
    """Use only the two preceding pages, including the second request signs."""
    if partner.peer != h or partner.right.x != old.right.x:
        return current
    return current * old.left.y * old.right.y * partner.left.y * partner.right.y


def score(books, tally):
    choices = reader.panels(1, books, reader.visible, range(11))
    path = reader.trace(choices, 0)
    moves = sum(i != j for i, j in zip(path[1:], path[2:]))
    # Forecast first. Neither of the request signs enters this probability.
    tally[f"paths_{moves}"] += 1
    tally["hit"] += reader.sign(books[path[-1]][11].reply) < 0
    counts = Counter()
    for h, book in enumerate(books):
        for r in range(1, 12):
            old = book[r - 1].reply
            other = dict(book[r].received)[old.peer]
            original = reader.local(book, r, h, True)
            new = forecast(original, old, other, h)
            # Directly multiply the next two signed input directions.
            joined = other.peer == h and old.right.x == other.right.x
            x = other.left.x if joined else old.left.x
            check(new == x * old.left.y * old.right.w)
            measured = reader.sign(book[r].reply)
            group = "launch" if r == 1 else "exchange" if joined else "stay"
            counts[group] += 1
            counts[group + "_raw"] += measured != original
            counts[group + "_corrected"] += measured != new
            counts["fixed"] += measured == new != original
            counts["lost"] += measured == original != new
            counts["raw"] += measured != original
            counts["corrected"] += measured != new
    check(counts["raw"] - counts["fixed"] + counts["lost"] == counts["corrected"])
    tally.update(counts)
    for name in ("raw", "corrected"):
        tally[name + "_squares"] += counts[name] ** 2


def arm(start):
    sha = sha256()
    tally = Counter()
    for seed in range(start, start + 128):
        initial = law.opening(1, seed, (0,))
        books = law.settle(1, seed, initial, order=seed % 3, split=1)
        score(books, tally)
        audit.independent(1, seed, initial, books, split=1)
        sha.update(bytes.fromhex(digest(books)))
    hist = [tally.pop(f"paths_{m}", 0) for m in range(11)]
    rho = Fraction(11, 12)
    factor = Fraction(7, 8) ** 2
    expected = sum(
        n * (1 + rho ** (11 - m) * factor**m) / 2 for m, n in enumerate(hist)
    )
    return dict(
        seed=start,
        count=128,
        sha256=sha.hexdigest(),
        moves=hist,
        predicted_hits=str(expected),
        **dict(sorted(tally.items())),
    )


def survey():
    return dict(
        atlas=network.levels()[1][1].mesh[0]["native_sha256"],
        runs=[arm(14185300), arm(14185600)],
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
