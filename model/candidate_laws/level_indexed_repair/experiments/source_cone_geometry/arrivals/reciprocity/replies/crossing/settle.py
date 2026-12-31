"""Full settlements. Preserve all tickets near the five-register path."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
PATH = (275, 524, 537, 542, 541)


def capture():
    assert A["VERSION"] == "level_indexed_repair/0.1"
    for seed in (41113, 42049, 43517, 44087):
        for flip in (False, True):
            a = A["prepare"](level=3, placement=1, seed=seed, stock=4, reverse_priority=flip)
            sites = set(PATH)
            for _ in range(6):
                sites.update({int(v) for h in sites for v in a.near[h] if v != a.sink})
            bank = A["Settlement"](a).advance()
            other = A["Settlement"](a).advance(reverse=True)
            assert bank.settled and other.settled
            assert bank.fingerprint() == other.fingerprint()
            books = {h: [a.near[h].tolist(), a.priority[h].tolist(), bytes(bank.words(h)).hex()]
                     for h in sorted(sites)}
            print(seed, flip, len(books), flush=True)
            yield dict(seed=seed, reverse=flip, books=books, digest=bank.fingerprint())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    A["save"](HERE / "crossing.json.gz", list(capture()), bool(sys.argv[1:]))
