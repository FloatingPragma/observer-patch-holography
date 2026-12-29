"""An out-and-back clock at S. O contributes no entry to this clock."""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PLAN = runpy.run_path(str(HERE / "silence_mount.py"))


def entries(u, near, priority, word):
    """Match an issue and receipt by directed contact and local ordinal."""
    counts = Counter()
    log = []
    for byte in word:
        slot = byte % 8
        assert slot < 6
        edge = (u, near[slot]) if slot < 3 else (priority[slot-3], u)
        counts[edge] += 1
        log.append((*edge, counts[edge], byte >> 3))
    return log


def return_clock(centre, payer, side, at_payer, at_side):
    """Two O tickets at P locate two S issues. Read intervening replies at S."""
    anchors = []
    last = None
    for a, b, j, _ in at_payer:
        if (a, b) == (side, payer):
            last = j
        if (a, b) == (payer, centre):
            assert last is not None
            anchors.append(last)
            if len(anchors) == 2:
                break
    start, stop = anchors
    band = [(a, b, j) for a, b, j, _ in at_side if payer in (a, b)]
    left, right = (band.index((side, payer, n)) for n in (start, stop))
    assert left < right
    section = band[left:right]
    assert len(section) % 2 == 0
    assert all(a == (side if i % 2 == 0 else payer) for i, (a, _, _) in enumerate(section))
    return len(section)//2


def local(centre, book):
    """Keep local ordinal, block and payload for each received ticket."""
    block = credit = 0
    new = True
    result = {}
    for i, (u, v, j, bits) in enumerate(book):
        if v != centre:
            new = True
            continue
        block += new
        new = False
        credit += 1
        result[u, j] = (i, credit, block, bits)
    return result


def compare_issue(logs, sender, target, n):
    def counterpart(u):
        word, = [bits for a, b, i, bits in logs[u] if (a, b, i) == (sender, target, n)]
        return word

    assert counterpart(sender) == counterpart(target)


def words_at(base, data, raw):
    return {u: entries(u, base["books"][str(u)][0], order, bytes.fromhex(word))
            for u, order, word in zip(data["roster"], data["priority"], raw, strict=True)}


def trials():
    with gzip.open(HERE / "silence.json.gz") as f:
        cases = json.load(f)
    for data, (key, seed) in zip(cases, PLAN["settings"](), strict=True):
        motion, base, _ = PLAN["M"]["read"](key)
        assert data["options"] == dict(base["options"], seed=seed, reverse_priority=seed == 2411)
        assert data["law"] == base["law"] and data["origin"] == base["origin"]
        assert data["roster"] == motion["near"] and data["arms"] == PLAN["mount"](base)
        assert len(data["rows"]) == 14
        yield base, data


def check():
    counts = Counter()
    for base, data in trials():
        o = data["origin"]
        plain = {}
        probes = {}
        for subset, probe, _, digest, raw in data["rows"]:
            logs = words_at(base, data, raw)
            if probe < 0:
                assert subset not in plain
                plain[subset] = digest, raw
                # Make the forecast without the centre's book or any mark.
                replies = [return_clock(o, p, s, logs[p], logs[s])
                           for (p, s, *_) in (pair[1] for pair in data["arms"])]
                received = local(o, logs[o])
                for i, (_, (p, s, *_)) in enumerate(data["arms"]):
                    for j in (1, 2):
                        compare_issue(logs, p, o, j)
                    for j in range(1, replies[i]+1):
                        compare_issue(logs, p, s, j)
                        compare_issue(logs, s, p, j)
                    compare_issue(logs, s, p, replies[i]+1)
                    ticks = received[p, 2][2]-received[p, 1][2]
                    assert replies[i] == 1+((subset >> i) & 1)
                    assert ticks == (1 if subset == 7 else replies[i])
                    counts[replies[i], ticks] += 1
                if subset in (0, 7):
                    k, = [idx for idx, cr, _, _ in received.values() if cr == 6]
                    prefix = logs[o][:k+1]
                    if not subset:
                        original = prefix
                    else:
                        assert original == prefix
                        counts["twin"] += 1
            else:
                parent, old = plain[subset]
                assert digest == parent
                for a, b in zip(raw, old, strict=True):
                    assert bytes(v & 63 for v in bytes.fromhex(a)) == bytes.fromhex(b)
                assert (subset, probe) not in probes
                probes[subset, probe] = True
                p = data["arms"][probe][0][0]
                seen = local(o, logs[o])
                first = next(t for t in seen.values() if t[3] & 8)
                on_arm = next(j for (v, j), t in seen.items() if v == p and t[3] & 8)
                compare_issue(logs, p, o, on_arm)
                assert first[2] == seen[p, on_arm][2] == (3 if subset == 0 else 2)
                counts["prediction"] += 1
        assert set(plain) == set(range(8))
        assert set(probes) == {(s, j) for s in (0, 7) for j in range(3)}
    return counts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
