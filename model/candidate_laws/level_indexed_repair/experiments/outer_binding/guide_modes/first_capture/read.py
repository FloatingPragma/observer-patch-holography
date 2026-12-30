"""Bound all one-surplus flights and check the attaining tickets on each guide."""
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
GUIDE = HERE.parent
read_flight = run_path(str(GUIDE / "read.py"))["read_flight"]


def source_data(level):
    with gzip.open(GUIDE / f"level{level}.json.gz") as stream:
        return json.load(stream)


def working(data, spacing):
    workers = set(range(31))
    if spacing:
        workers.update(data["sides"][15 + j][0] for j in (-spacing, spacing))
    return workers


def longest(doors, workers):
    # A first payment reveals a site's opening. Later payments must advance it.
    pointer = {}
    word = []
    best = ()
    leaves = 0

    def continue_from(u):
        nonlocal best, leaves
        if u not in workers:
            leaves += 1
            if len(word) > len(best):
                best = tuple(word)
            return
        old = pointer.get(u)
        for k in range(3) if old is None else (old,):
            pointer[u] = (k + 1) % 3
            word.append((u, k))
            continue_from(doors[u][k])
            word.pop()
        if old is None:
            del pointer[u]
        else:
            pointer[u] = old

    for start in range(31):
        continue_from(start)
    return leaves, best


def verify():
    shots = json.loads((HERE / "tickets.json").read_text())
    print("level  spacing  words  maximum  prior launches  prior maximum  control")
    for level in (3, 202):
        data = source_data(level)
        chart = data["chart"]
        doors = [pair[0] for pair in chart]
        native = [read_flight(b, chart) for b in data["books"]]
        for r in (0, 3, 4, 6):
            workers = working(data, r)
            # Every payer on either mounting can reach a vacant catcher in
            # at most two contacts. This also proves that the search terminates.
            direct = {u for u in workers if set(doors[u]) - workers}
            assert all(set(doors[u]) & direct for u in workers - direct)
            leaves, best = longest(doors, workers)
            start = best[0][0]
            blank = next(k for k, v in enumerate(doors[start]) if v not in workers)
            for label, word in (("longest", best), ("outward", [(start, blank)])):
                book = shots[f"{level}/{r}/{label}"]
                src, dest, visits = read_flight(book, chart)
                assert src == start and dest not in workers
                # The first door and number of payments at each site fix the
                # entire walk from the known start, since only one unit moves.
                expected = {}
                u = src
                for payer, k in word:
                    assert u == payer and u in workers
                    first, n = expected.get(u, (k, 0))
                    assert k == (first + n) % 3
                    expected[u] = first, n + 1
                    u = doors[u][k]
                assert u == dest and visits == expected
            lengths = []
            for key, case in data["cases"].items():
                if int(key.split("/")[0]) == r:
                    for i in case["flights"]:
                        src, dest, visits = native[i]
                        assert src in range(31) and dest not in workers
                        lengths.append(sum(n for _, n in visits.values()))
            assert max(lengths) <= len(best)
            print(f"{level:5} {r:8} {leaves:6} {len(best):8} {len(lengths):15} {max(lengths):13} {1:8}")


if __name__ == "__main__":
    verify()
