"""Two funded paths with a common clock receiver, on a complete Level 3 sphere."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parents[1] / "acquire.py"))
LEFT = (273, 520, 609, 560, 567)
RIGHT = (275, 524, 537, 542, 541)
BRANCHES = ((537, 514), (541, 516))
READERS = (527, 520, 524)


def prepare(reverse, straight):
    a = A["prepare"](level=3, placement=1, seed=61081, stock=20, reverse_priority=reverse)
    assert A["VERSION"] == "level_indexed_repair/0.1"
    edges = [*zip(LEFT, LEFT[1:]), *zip(RIGHT, RIGHT[1:]), *BRANCHES]
    inside = set(LEFT+RIGHT+(514, 516))
    outside = {522}
    for u in inside:
        expected = {v for x, y in edges for v in (x, y) if u in (x, y) and v != u}
        actual = set(map(int, a.near[u]))
        assert actual & inside == expected
        assert (a.sink in actual) == (u in (273, 275))
        outside.update(actual-inside-{a.sink})
    if straight:
        outside.update((514, 516))
    assert 527 in outside and 0 not in outside | inside
    stock = a.active.astype(A["np"].int32)
    stock[sorted(outside)] += 3000
    stock[0] += int(a.stock.sum()-stock.sum())
    assert stock[0] >= 1 and stock.sum() == a.stock.sum() == 51000
    return replace(a, stock=stock)


def capture(readers=READERS):
    for straight in (False, True):
        for reverse in (False, True):
            a = prepare(reverse, straight)
            bank = A["Settlement"](a).advance()
            assert bank.settled
            digest = bank.fingerprint()
            contacts = {u: [a.near[u].tolist(), a.priority[u].tolist()] for u in readers}
            words = {u: bank.words(u)[:6000].tobytes().hex() for u in readers}
            del bank
            other = A["Settlement"](a).advance(reverse=True)
            assert other.settled and other.fingerprint() == digest
            del other
            print(straight, reverse, digest, flush=True)
            yield dict(straight=straight, reverse=reverse, digest=digest,
                       contacts=contacts, words=words)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    A["save"](HERE / "branches.json.gz", list(capture()), bool(sys.argv[1:]))
