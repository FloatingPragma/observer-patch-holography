"""Cross-check angular readings against shared arrivals, then score the reconstruction."""

from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ...janus_carry.trial import check, encoded, neighbours
from .. import stationary
from . import reading, rule, trial

RECORD = Path(__file__).with_name("transfer.json")
OPENINGS = (0x1E242E4E24EE2EB4ED2B, 0x563CB2EC49ADA29D4363, 0x1B272EB427B42DE42DD1)
CASES = (*OPENINGS, OPENINGS[-1] ^ (1 << 32))
REGIONS = ((1, 4), (5, 8), (9, 10), (11, 11))


def observe(log):
    """Give the reader only signed directions at the three requested places."""
    signed = rule.signed
    return tuple((signed(a.reply[1]), signed(a.reply[2]), signed(b.reply[0]))
                 for a, b in zip(log[:-2], log[1:-1], strict=True))


def classify(samples):
    compatible = []
    for lo, hi in REGIONS:
        possible = set(range(5))
        for angles in samples:
            for shot in angles[lo-1:hi]:
                possible.intersection_update(reading.possible(*shot))
        compatible.append(sorted(possible))
    return compatible


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions for settlement checks")
    near = neighbours(1)
    pages, journals = sha256(), sha256()
    trials = {(i, h): [] for i in range(len(CASES)) for h in (43, 45)}
    actual = {}
    for seed in range(14883000, 14883072):
        reference = None
        for i, x in enumerate(CASES):
            books = rule.settle(1, seed, x)
            check(books, near)
            requests = [p.q for log in books for entry in log[:-1] for p in entry.reply]
            if reference is None:
                reference = requests
            assert requests == reference
            common = stationary.arrivals(books[43], 42)
            assert len(common) == 12 and common == stationary.arrivals(books[45], 42)
            for h in (43, 45):
                key = i, h
                trials[key].append(observe(books[h]))
                actions = trial.actions(books[h])
                assert actual.setdefault(key, actions) == actions
            pages.update(encoded(books))
            journals.update(sha256(repr(books).encode("ascii")).digest())

    findings = []
    for key, samples in trials.items():
        answers = classify(samples)
        records = actual[key]
        for (lo, hi), values in zip(REGIONS, answers, strict=True):
            block = set(records[lo-1:hi])
            assert len(block) == 1 and block.issubset(values)
        misses = Counter()
        for candidate in range(5):
            for angles in samples:
                for t in (9, 10, 11):
                    misses[f"{t}_{candidate}"] += candidate not in reading.possible(*angles[t-1])
        findings.append(dict(case=key[0], home=key[1], possible=answers,
                             counted=records, misses=misses))
    return dict(first=14883000, repetitions=72, findings=findings,
                pages=pages.hexdigest(), journals=journals.hexdigest())


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
