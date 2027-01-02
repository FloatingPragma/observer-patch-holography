"""Retrospective reader of three completion counts using only local incoming contacts."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
load = R["load"]
TABLE = HERE / "codebook.json"


def panels():
    geo = load(R["CUT"] / "books-202-1500.json.gz")
    sites = {int(k): v for k, v in geo["sites"].items()}
    archive = load(R["FRESH"] / "books.json.gz")
    traces = defaultdict(list)
    truth = []
    deadlines = []
    for seed in R["PRE"]["SEEDS"]:
        src = archive[str(seed)]["arms"]
        counts = R["interior"](seed, src, sites, geo["sink"])
        truth.extend(zip(*counts, strict=True))
        b = load(HERE / f"{seed}.json.gz")
        for key in R["KEYS"]:
            train = b["panels"][key]
            for shell in R["MARKERS"]:
                for u in shell:
                    digits = []
                    for n, pick in enumerate(train[str(u)], 1):
                        data = bytes.fromhex(b["books"][pick][str(u)])
                        for w in data:
                            slot = w & 7
                            if slot >= 3:
                                assert slot < 6
                                digits.append(str(slot - 3))
                                if u == 1 and len(digits) == 28:
                                    deadlines.append(n)
                    traces[u].append("".join(digits))
    assert len(deadlines) == 64 and max(deadlines) == 17
    return truth, traces


def distance(left, right):
    return sum(a != b for a, b in zip(left, right, strict=True))


def threshold(words, pairs):
    # Every cross-class pair must have differed by the end of the prefix.
    limit = min(map(len, words))
    last = 0
    for i, j in pairs:
        for n in range(limit):
            if words[i][n] != words[j][n]:
                last = max(last, n + 1)
                break
        else:
            return None
    return last


def variants(word):
    yield word
    for i, old in enumerate(word):
        for x in "012":
            if x != old:
                yield word[:i] + x + word[i + 1 :]


def decode(word, table):
    """Return a triple only if a registered word is within one substitution."""
    choices = {tuple(table[x]) for x in variants(word) if x in table}
    if len(choices) == 1:
        return choices.pop()
    return None


def check(record=False):
    if not __debug__:
        raise RuntimeError("Enable assertions")
    truth, traces = panels()
    assert Counter(truth) == {(1, 1, 1): 45, (2, 1, 1): 12, (2, 2, 1): 4, (3, 1, 1): 3}
    pairs = [(i, j) for i, j in combinations(range(64), 2) if truth[i] != truth[j]]
    lengths = {u: threshold(rows, pairs) for u, rows in traces.items()}
    assert lengths == {
        1: 25,
        6: None,
        19: None,
        25: 47,
        29: 44,
        42: None,
        48: 46,
        65: None,
        73: None,
    }
    words = traces[1]
    assert min(map(len, words)) == 42
    assert [(i, j) for i, j in pairs if words[i][:24] == words[j][:24]] == [
        (16, 17),
        (20, 21),
    ]
    assert truth[16] == truth[20] == (2, 2, 1) and truth[17] == truth[21] == (1, 1, 1)
    minima = [
        min(distance(words[i][:n], words[j][:n]) for i, j in pairs)
        for n in range(24, 29)
    ]
    assert minima == [0, 1, 2, 2, 3]
    assert len({w[:25] for w in words}) == 57
    table = {w[:28]: d for w, d in zip(words, truth, strict=True)}
    assert len(table) == 59
    raw = json.dumps(table, sort_keys=True, indent=2) + "\n"
    if record:
        TABLE.write_text(raw)
    assert TABLE.read_text() == raw
    saved = json.loads(TABLE.read_text())
    tested = 0
    for w, d in zip(words, truth, strict=True):
        for reading in variants(w[:28]):
            assert decode(reading, saved) == d
            tested += 1
    assert tested == 3648
    print(lengths, minima, tested, flush=True)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    check(parser.parse_args().record)
