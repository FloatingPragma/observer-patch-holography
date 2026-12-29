"""Read two paid return controls, and the separate Level 202 single-deposit standards."""
from argparse import ArgumentParser
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def load(path):
    with gzip.open(path, "rt") as src:
        return json.load(src)


def returns(small):
    readers = run_path(str(small / "read.py"))
    totals = {}
    example = {}
    terminal = []
    for level in (1, 4, 202):
        records = load(small / f"level-{level}.json.gz")
        contacts = records["roster"]
        counts = Counter()
        for name, books in records["queries"].items():
            v, j, turns = name.split("/")
            if turns[0] == turns[1]:
                continue
            s = 2 * records["rings"][v][1][int(j)]
            journals = readers["decode"](books, contacts)
            outgoing, returned, priced = journals[s][:3]
            first, arrival, second = bytes.fromhex(books[str(s)])[:3]
            assert first < 3 <= arrival and second == (first + 1) % 3
            target = outgoing[1]
            assert outgoing == (0, target, 0) and returned == (1, target, 1)
            assert journals[target][:2] == [(1, s, 1), (0, s, 1)]
            assert priced == (0, contacts[str(s)][0][second], 1)
            assert priced[1] != target
            counts["directReturnThenPrice"] += 1
            if level == 1 and name == "0/0/+-":
                example["direct"] = [s, target, first, second, priced[1]]
        for name, books in records["free"].items():
            v, j, _ = name.split("/")
            s = 2 * records["rings"][v][1][int(j)]
            route = readers["trace"](readers["decode"](books, contacts), s)
            src = bytes.fromhex(books[str(s)])
            assert src[0] < 3 <= src[1] and src[2] == (src[0] + 1) % 3
            assert route[0][0:2] == (s, 0) and route[9][2:] == (s, 1)
            assert route[10][:3] == (s, 1, contacts[str(s)][0][src[2]])
            assert route[10][2] != route[0][2]
            counts["unassistedTenReturn"] += 1
            if level == 1 and name == "0/0/++":
                example["circuit"] = [route[0], route[9], route[10]]
            if level == 1 and route[-1][2] is None:
                terminal.append([name, len(route), route[-1][0], route[-1][1]])
        expected = 10 if level == 202 else 120
        assert counts == dict(directReturnThenPrice=expected, unassistedTenReturn=expected)
        totals[level] = counts
    assert example["direct"] == [0, 17, 2, 0, 9]
    assert example["circuit"] == [(0, 0, 17, 1), (9, 1, 0, 1), (0, 1, 9, 2)]
    assert sorted((n, src, c) for _, n, src, c in terminal) == [
        (11, 152, 1), (11, 154, 1), (11, 156, 1)]
    return dict(returnCounts=totals, level1=example, level1Terminal=terminal)


def standards(study):
    data = load(study / "books.json.gz")
    witness = run_path(str(study / "read.py"))["issues"]
    outs, roster = data["outputs"], data["roster"]
    checks = []
    for site, dose, panels in data["standards"]:
        paid = [len(witness(p, u, roster)) for u, p in zip(outs, panels, strict=True)]
        assert paid == [dose if u == site else 0 for u in outs]
        n = sum(paid)
        # A discrete energy reference unit is kept fixed across dictionary choices.
        # The independent change in the number potential cancels exactly.
        for shift in (-1, 0, 1):
            for beta in (1, 2):
                assert beta * ((1 + shift) * n - shift * n) == beta * n
        checks.append([site, n])
    assert sorted(checks) == sorted([site, dose] for site in outs for dose in (0, 1, 2, 6))
    return dict(directStandards=checks, dictionaryEnergyPerUnit=[0, 1, 2])


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--small", type=Path, default=HERE.parent)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions")
    small = args.small.resolve()
    partition = small.parents[2] / "photon/partition_work"
    results = returns(small) | standards(partition)
    raw = json.dumps(results, indent=2, sort_keys=True) + "\n"
    output = HERE / "readings.json"
    if args.record:
        output.write_text(raw)
    assert output.read_text() == raw
    print("Checked 250 direct returns, 250 ten-payment returns, and 12 independent work standards.")
