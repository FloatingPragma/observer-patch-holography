"""Forecast the first catcher before launch, then reconstruct all exits from entries."""

from collections import Counter, deque
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
READER = runpy.run_path(str(HERE / "read.py"))
load = READER["load"]


def first_exit(doors, hand, source):
    """Advance just the surplus inside the ring, stopping at its first exit."""
    site = source
    seen = set()
    while site < 6:
        state = (site, tuple(hand))
        if state in seen:
            raise ValueError("Supplied chamber has a closed cycle without an exit")
        seen.add(state)
        door = hand[site]
        hand[site] = (door + 1) % 3
        site = doors[site][door]
    return site - 6


def flight(frame, roster, source, collectors):
    """Join the two observer entries of each successive one-surplus payment."""
    words = {int(k): deque(bytes.fromhex(v)) for k, v in frame.items()}
    site = source
    path = [site]
    while words[site]:
        door = words[site].popleft()
        assert door < 3
        payee = roster[str(site)][0][door]
        path.append(payee)
        if payee in collectors:
            break
        slot = words[payee].popleft()
        assert slot >= 3 and roster[str(payee)][1][slot - 3] == site
        site = payee
    assert not any(words.values())
    return path


def main():
    books = load(HERE / "books.json.gz")
    tasks = load(HERE / "tasks.json.gz")
    ring, rim, roster = books["ring"], books["rim"], books["roster"]
    doors = [[(ring + rim).index(v) for v in roster[str(u)][0]] for u in ring]
    hand = books["initial"].copy()
    frozen, outcomes, no_return = [], [], []
    for k, (source, frame) in enumerate(
        zip(books["sources"], books["frames"], strict=True)
    ):
        # Only the source and doors carried forward from EARLIER grants are known.
        prediction = first_exit(doors, hand, source)
        stale_prediction = first_exit(doors, books["initial"].copy(), source)
        path = flight(frame, roster, ring[source], set(tasks["collectors"]))
        actual = [
            rim.index(v) for u, v in zip(path, path[1:]) if u in ring and v in rim
        ]
        inward = [
            ring.index(v) for u, v in zip(path, path[1:]) if u in rim and v in ring
        ]
        assert actual[0] == prediction
        # Resetting the ring after an outward crossing would discard these
        # re-entries. Advance the retained doors only on independently read inputs.
        predicted = [prediction] + [first_exit(doors, hand, i) for i in inward]
        assert actual == predicted
        if k >= 48:
            outcomes.append((source, prediction))
            frozen.append(stale_prediction == actual[0])
            no_return.append(actual == [prediction])
    assert len(outcomes) == 24 and sum(frozen) == 8 and sum(no_return) == 15
    print("Held first catchers predicted at launch:", len(outcomes), "of 24.")
    print("Always restoring the original doors gives", sum(frozen), "of 24.")
    print("Ignoring later inward tickets gives all exits on", sum(no_return), "of 24.")
    print("Outcomes by source:", sorted(Counter(outcomes).items()))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
