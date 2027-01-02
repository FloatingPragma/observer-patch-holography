"""Record openings, competing bids and single-flight tests with ordinary service."""

from gzip import compress, decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
SITES = range(38)
PLAN = "c14454076b062180c621c2f96df18f7aeeb1156e1be2c1ac0210c5f6bd702b72"


def pairs(doors, hand):
    ready = [u for u in SITES if doors[u][hand[u]] == 38]
    for a, b in combinations(ready, 2):
        if (
            a // 2 != b // 2
            and a not in doors[b]
            and set(doors[a]).intersection(doors[b]) == {38}
        ):
            yield a, b


def programs(a, b):
    # A singleton batch clears before the next admission. A double
    # batch at the probe admits the two test units together.
    for prep in ((), (a,), (b,), (a, b), (b, a), (a, a), (b, b)):
        prefix = tuple((u,) for u in prep)
        for u in SITES:
            yield prefix + ((u,),)
        yield prefix + ((a, b),)
        yield prefix + ((a,), (b,))
    for u in SITES:
        yield ((u,), (a, b))


def collect():
    assert sha256((HERE / "PLAN.md").read_bytes()).hexdigest() == PLAN
    lib = run_path(str(HERE.parent / "acquire.py"))
    rows = []
    for flip in range(2):
        for seed in range(128):
            opening = lib["prepare"](
                0, placement=1, seed=seed, stock=4, reverse_priority=bool(flip)
            )
            doors = [[min(int(v), 38) for v in opening.near[u]] for u in SITES]
            parent = lib["Settlement"](opening).advance()
            assert parent.settled and all(parent.stock[u] == 1 for u in SITES)

            def take(copy, before):
                return {
                    u: copy.words(u)[before[u] :].tobytes().hex()
                    for u in SITES
                    if copy.credit[u] + copy.debit[u] > before[u]
                }

            books = take(parent, [0] * 38)
            tests = []
            for a, b in pairs(doors, parent.hand):
                calls = sorted(set(programs(a, b)))

                def run(command, reverse):
                    bank = lib["reserve"](parent, [u for step in command for u in step])
                    bursts = []
                    for step in command:
                        before = bank.credit + bank.debit
                        lib["advance_reserved"](bank, list(step), reverse=reverse)
                        assert bank.settled
                        bursts.append(take(bank, before))
                    return bursts

                results = []
                for command in calls:
                    response = run(command, False)
                    assert run(command, True) == response
                    results.append(response)
                tests.append([a, b, results])
            rows.append([flip, seed, books, tests])
    return rows


def main():
    archive = HERE / "books.json.gz"
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(compress(raw, compresslevel=6, mtime=0))
    assert decompress(archive.read_bytes()) == raw
    print(sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a new archive.")
    main()
