"""Blind work detector and verification of the 154 completed preparations."""

from collections import Counter
from hashlib import sha256
import gzip
import json
import sys

from . import paths, survey, packing


def decode(readings):
    """Input is an unordered collection of probe bills with the winning settings."""
    field = {}
    for edge, setting, bill in readings:
        assert edge not in field and setting in (0, 1) and bill in (-2, 2, 6)
        # On a successful odd move the lower home gains one iff it wins.
        g = 2 * setting - 1
        field[edge] = (bill - 2) * g // 4
    assert len(field) == 30
    signed = Counter()
    for (i, j), e in field.items():
        signed[i] += e
        signed[j] -= e
    signs = {i: x for i, x in signed.items() if x}
    if not signs:
        assert not any(field.values())
        return field, ()
    assert sorted(signs.values()) == [-1, 1]
    return field, tuple(sorted(signs, key=signs.get))


def read(trial):
    counts = Counter()
    tapes = [[] for _ in range(20)]
    bills = []
    backs = {}
    stable = set()
    for (
        stage,
        kind,
        index,
        setting,
        homes,
        versions,
        ticks,
        replies,
        result,
        bill,
    ) in reversed(trial):
        assert len(homes) == len(versions) == len(ticks)
        ready = replies[: len(homes)]
        assert len(ready) == len(homes) and set(ready) <= {"ready", "wait"}
        for h, v, t, q in zip(homes, versions, ticks, ready, strict=True):
            tapes[h].append((v, t, int(q == "ready")))
        counts["questions"] += 1
        counts["ready_ticks"] += ready.count("ready")
        assert ("wait" in ready) == (result == "waiting")
        if result == "waiting":
            counts["waits"] += 1
            assert bill == 0
            continue
        if stage in ("probe", "undo"):
            assert kind == "load" and result == "odd"
            if stage == "probe":
                bills.append((tuple(homes), setting, bill))
            else:
                assert tuple(homes) not in backs
                backs[tuple(homes)] = (setting, bill)
        elif stage == "settle":
            if result == "stable":
                stable.add(index)
            elif not counts["releases"]:
                assert len(stable) == 12
            counts["releases"] += int(result == "released")
        elif stage == "writer":
            counts["cancellations"] += int(result == "strict")
        elif stage == "ack":
            assert result == "transferred"
        elif stage == "close":
            counts["probe_closures"] += int(result == "strict")
    assert len(stable) == 12 and counts["probe_closures"] == 1
    for tape in tapes:
        tick = 0
        for k, (v, t, bit) in enumerate(sorted(tape), 1):
            tick += bit
            assert (k, tick) == (v, t)
    assert len(backs) == 30 and all(backs[e] == (1 - s, -b) for e, s, b in bills)
    data, ends = decode(bills)
    assert counts["cancellations"] == int(bool(ends))
    return counts, data, ends, {e: (s, b) for e, s, b in bills}


def collect():
    raw = packing.expand(gzip.decompress(survey.ARCHIVE.read_bytes()))
    # Split only between histories to bound memory. Pin the uncompressed bytes.
    batches = iter(raw[1:-1].replace(b"]],[[", b"]]\n[[").splitlines())
    total = Counter()
    samples = []
    charges = Counter()
    openings = survey.openings()
    for label, path in openings:
        expected = paths.field(path) if label != "blank" else {}
        want = (path[0], path[-1]) if expected else ()
        for sign in (1, -1):
            stats, field, ends, bills = read(json.loads(next(batches)))
            total.update(stats)
            assert ends == want
            assert {e: v for e, v in field.items() if v} == expected
            charges.update(field.values())
            if sign == 1:
                first = bills
            else:
                assert all(first[e] == (1 - s, 4 - b) for e, (s, b) in bills.items())
        samples.append(dict(kind=label, ends=list(ends), length=len(expected)))
    assert next(batches, None) is None and len(openings) == 77
    assert set(charges) == {-1, 0, 1}
    return dict(
        seed=survey.SEED,
        raw_sha256=sha256(raw).hexdigest(),
        runs=len(openings) * 2,
        counts=dict(total),
        readings={str(k): charges[k] for k in sorted(charges)},
        settings=samples,
    )


if __name__ == "__main__":
    assert __debug__
    x = collect()
    if not survey.RECEIPT.exists() and "--write" in sys.argv:
        survey.RECEIPT.write_text(json.dumps(x, indent=2) + "\n")
    assert x == json.loads(survey.RECEIPT.read_text())
    print(x["counts"], x["readings"], x["settings"][-2:])
