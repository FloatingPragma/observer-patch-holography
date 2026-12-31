"""Recover the time-independent class of two matched payment cuts."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "cut_clock.py"))
PIN = "479a8baac2768145fa2c92f2ea72948d197c1547961659d5429785802c17010d"
W = {273: 3, 520: 0, 609: 6, 560: 0, 567: 3,
     275: 6, 524: 0, 537: 3, 542: 8, 541: 3, 514: 1, 516: 1}


def rows():
    raw = (HERE / "memory.json.gz").read_bytes()
    assert sha256(raw).hexdigest() == PIN
    yield from json.loads(gzip.decompress(raw))


def integer_charge(near, report):
    """Use the unused doors instead of the prefix ending at the last issue."""
    return sum(sum(W.get(v, 0)-W[u] for v in near[u][last+1:]) +
               sum(W[v] for v in outward)
               for u, (last, outward) in report.items()) % 9


def messages(contacts, words):
    data = dict(contacts=contacts, words=words)
    arms = C["devices"](dict(straight=False))
    sent, calls = C["match"](data, arms[520] | arms[524])
    probes = []
    for root, target, factor in ((520, 567, 48), (524, 516, -107)):
        near, children = C["tree"](data, root, arms[root])
        x = C["weights"](children, target)
        assert all((9*factor*x[u]-W[u]) % 9 == 0 for u in x)
        probes.append((root, near, children, x, factor))
    for call in calls[99:990]:
        value = bare = check = 0
        for root, near, children, x, factor in probes:
            report = C["take"](root, children, sent, call)
            if report is None:
                yield None
                break
            value += factor*C["phase"](near, x, report, True)
            bare += factor*C["phase"](near, x, report, False)
            check += integer_charge(near, report)
        else:
            assert 9*value % 9 == check % 9
            yield check % 9, 9*bare % 9


def score():
    reference = None
    results = {}
    confusion = Counter()
    control = None
    for row in rows():
        key = row["reverse"], row["message"], row["second"]
        assert key not in results
        counts = Counter(messages(row["contacts"], row["words"]))
        missing = counts.pop(None, 0)
        if reference is None:
            assert key == (False, 0, False)
            reference, control = next(iter(counts))
        errors = sum(n for (v, _), n in counts.items() if (v-reference) % 9 != key[1])
        changed = sum(n for (v, b), n in counts.items() if v != b)
        results[key] = 891-missing, missing, errors, changed
        for (_, bare), count in counts.items():
            confusion[key[1], bare] += count
    wrong = sum(n for (q, v), n in confusion.items() if (v-control) % 9 != q)
    ceiling = sum(max(confusion[q, v] for q in range(9)) for v in range(9))
    return reference, results, (control, wrong, ceiling)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    origin, results, recalibrated = score()
    print("Bare origin, errors and best lookup", recalibrated)
    print("Origin", origin)
    for k, v in results.items():
        print(k, v)
    print("Totals", tuple(map(sum, zip(*results.values()))))
