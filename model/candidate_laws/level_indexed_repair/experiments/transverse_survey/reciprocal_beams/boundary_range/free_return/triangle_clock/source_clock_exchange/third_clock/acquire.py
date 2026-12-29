"""Move the native secondary reader while preserving the original paid clearing and flights."""

from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
FREE = HERE.parents[2]
lab = run_path(str(FREE / "acquire.py"))


def collect(opening, mask, home, words, flights):
    cold = lab["Settlement"](replace(opening, bea=home)).advance()
    base = lab["settle"](cold, lab["grants"](mask, lab["PAIRS"], "location"))
    assert lab["since"](base, lab["checkpoint"](cold)) == words
    bank = lab["reserve"](base, {47: len(flights)})
    starts = [int(bank.credit[h]) for h in (0, home)]
    for flight in flights:
        start = lab["checkpoint"](bank)
        lab["advance_reserved"](bank, [47])
        assert bank.settled and lab["since"](bank, start) == flight
    return dict(start=starts, fronts=[
        bank.front[i, starts[i]:int(bank.credit[h])].tolist()
        for i, h in enumerate((0, home))
    ])


def run(seed, mask, homes, workers):
    opening = lab["prepare"](202, seed=seed, stock=4, reverse_priority=True)
    source = lab["source_archive"](seed)["modes"]["location"]["runs"][str(mask)]["words"]
    file = "held-books.json.gz" if seed == 1503 else "books.json.gz"
    archive = json.loads(gzip.decompress((FREE / file).read_bytes()))
    flights = archive[f"{seed}/{mask}"]["flights"]
    def measure(home):
        return home, collect(opening, mask, home, source, flights)

    with ThreadPoolExecutor(max_workers=workers) as pool:
        return dict(pool.map(measure, sorted(homes)))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    if args.workers < 1:
        parser.error("Provide at least one worker")
    survey = run_path(str(HERE / "survey.py"))["survey"]
    _, bounds, *_ = survey(1503, 11, (1922, 1923))
    homes = [k for k, row in bounds.items() if k % 2 and (
        row["outer"] == 1 or (row["inner"] or 0) >= 11
    )]
    cases = {
        "1503/11": run(1503, 11, homes, args.workers),
        "1502/11": run(1502, 11, (15, 25, 47), args.workers),
    }
    data = json.dumps(cases, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "fronts.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
    print(f"Native bilateral fronts checked on {sum(map(len, cases.values())) * 64} matched flights.")
