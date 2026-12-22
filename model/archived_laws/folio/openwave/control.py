"""Locate the memory of a visit and add a vacant target on the same streams."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from math import log10
from pathlib import Path
import sys

from . import release as r

FILE = Path(__file__).with_suffix(".json")
EXAMPLE = FILE.with_name("contact.json.gz")


def first_answers(pages):
    """Accept both possible outcomes of a first attempt, independently of the replay validator."""
    observed = Counter()
    for page in pages:
        for words in page["names"]:
            k = 0
            new_visit = True
            for mask, _, _, _, target in words:
                if new_visit:
                    observed[k, mask == 15] += 1
                new_visit = target >= 0
                if new_visit:
                    k += 1
    return observed


def read_contact(example):
    answers = []
    for arm, prior in zip(example, (-1, 0, 1), strict=True):
        sink = arm[0]
        incoming = next(e for e in sink["received"] if e[4:6] == [r.TARGET, 1])
        assert incoming[-1] == prior
        assert incoming in arm[incoming[0] // 12]["sent"]
        later = [e for e in sink["sent"] if e[0] == r.TARGET]
        if prior == -1:
            assert not later
        else:
            assert later[0][1:4] == [2, prior + 1, 15]
        answers.append(prior + 1)
    return answers


def run():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    board = r.federation(0)
    report = json.loads(r.FILE.read_text())
    count = Counter()
    vacant = []
    first = None
    for trial in report["rows"]:
        seed = trial["seed"]
        q = r.opening(board, False)
        opposite = r.law.settle(board, q, seed=seed)
        counts = first_answers(opposite)
        assert r.readings.digest(opposite) == trial["opposite"]
        assert counts[0, True] + counts[0, False] == trial["fresh"]
        assert counts[1, True] + counts[1, False] == trial["returned"]
        count.update(counts)
        q[r.TARGET], q[r.COMPENSATOR] = 0, -1
        empty = r.law.settle(board, q, seed=seed)
        # Follow both paths to the first marked arrival from delivered copies.
        # This second arm has a different debt, so use the sender visits directly.
        original, _ = r.path_and_clocks(board, opposite, False)
        visits, _, _ = r.readings.visits_from_pages(board, empty)
        offsets = Counter()
        for i, j, k, mask, y, w, words in original:
            assert visits[i][k] == (j, mask, y, w)
            start = offsets[i]
            assert empty[i // 12]["names"][i % 12][start : start + w] == words
            offsets[i] += w
        vacant.append(r.readings.digest(empty))
        if trial["exit"] == r.TARGET:
            like = r.law.settle(board, r.opening(board, True), seed=seed)
            assert r.readings.digest(like) == trial["like"]
            sample = [opposite, empty, like]
            assert read_contact(sample) == [0, 1, 2]
            if first is None:
                first = seed, sample
    assert not count[0, False] and count[1, False] > 0
    # Conditional on the routes, the jth newly visited sender has already
    # travelled at least j payments under the portable-age hypothesis (j from zero).
    bound = sum(
        4 * log10(r.law.B / (r.law.B + j))
        for trial in report["rows"]
        for j in range(trial["fresh"])
    )
    returned = count[1, True] + count[1, False]
    predicted = returned * (1 - Fraction(r.law.B, r.law.B + 1) ** 4)
    example = json.dumps(first[1], separators=(",", ":"), sort_keys=True).encode()
    result = dict(
        vacant=vacant,
        hit=first[0],
        fresh=count[0, True],
        fresh_wait=count[0, False],
        second=returned,
        second_wait=count[1, False],
        expected=round(float(predicted), 6),
        log10_upper=int(bound) + 1,
    )
    return result, example


if __name__ == "__main__":
    result, example = run()
    body = json.dumps(result, indent=1, sort_keys=True) + "\n"
    if sys.argv[1:] == ["--record"]:
        with FILE.open("x") as output:
            output.write(body)
        with EXAMPLE.open("xb") as output:
            output.write(gzip.compress(example, mtime=0))
    assert FILE.read_text() == body and gzip.decompress(EXAMPLE.read_bytes()) == example
    print({k: v for k, v in result.items() if k != "vacant"})
