"""Use two ordinary books to predict the response to two advance payments."""

from collections import Counter
import gzip
from hashlib import sha256
import json
from pathlib import Path


FILE = Path(__file__).with_name("stock.json.gz")
DIGEST = "445ed516723f8a8999cc0431dc2017d6a62cadc083d60bd49e1e54fbd20979ac"


def reserve(word):
    """The ordinary odd register sends three until the start of the final triple."""
    paid = received = 0
    for op in word:
        k = op & 7
        assert k < 6
        if k >= 3:
            received += 1
        else:
            if paid % 3 == 0 and received <= paid:
                return paid // 3
            paid += 1
    raise AssertionError("missing final visit")


def intake(word, limit=None):
    """Even book only. A positive issue after zero receipts closes an empty group."""
    if limit == 0:
        return None
    triplet = tuple(v & 7 for v in word[:3])
    assert len(triplet) == 3 and triplet == tuple((triplet[0] + i) % 3 for i in range(3))
    pos = 3
    n = 1
    while limit is None or n <= limit:
        slots = []
        while pos < len(word) and (word[pos] & 7) >= 3:
            k = (word[pos] & 7) - 3
            assert k < 3 and k not in slots
            slots.append(k)
            pos += 1
        assert pos < len(word)
        if len(slots) < 3:
            return n, slots, pos
        assert tuple(v & 7 for v in word[pos:pos + 3]) == triplet
        pos += 3
        n += 1
    return None


def forecast(y, x, slot):
    j = reserve(y)
    event = intake(x, j)
    if event is None:
        return j, None
    n, slots, _ = event
    assert slot in slots
    return j, (n, ((x[0] & 7) + len(slots)) % 3)


def report(word, slot):
    """Read the changed X alone. The extra payment must actually be booked."""
    n, slots, pos = intake(word)
    paid = [v & 7 for v in word[pos:pos + len(slots) + 1]]
    assert paid == [v & 7 for v in word[:len(slots) + 1]]
    return (n, paid[-1]) if slot in slots else None


def verify(raw):
    assert sha256(raw).hexdigest() == DIGEST
    stats = Counter()
    for level, fingerprint, counts, checks in json.loads(raw):
        assert len(bytes.fromhex(fingerprint)) == 32
        assert level in (*range(6), 202)
        stats["census"] += sum(counts.values())
        stats["escape"] += sum(n for kind, n in counts.items() if kind != "stop")
        for design, result, y, x, changed, ticket in checks:
            r, via, end, slot, kind, preset = design
            assert len({tuple(addr) for addr in [r, via, end]}) == 3
            expected = forecast(bytes.fromhex(y), bytes.fromhex(x), slot)[1]
            observed = report(bytes.fromhex(changed), slot)
            assert observed == expected
            digest, off, labels = result
            assert len(bytes.fromhex(digest)) == 32
            assert (kind == "stop") == (expected is None)
            assert kind in counts
            stats["checked " + kind] += 1
            if preset:
                stats["preset " + kind] += 1
            stats["changed outside"] += bool(off)
            stats["different payload"] += bool(labels)
            if kind == "stop":
                assert off == 0
            if kind in ("back", "onward"):
                n, k = expected
                address, rank, prefix, altered = ticket
                assert (address == via) == (kind == "back")
                op = bytes.fromhex(prefix)
                assert (op[-1] & 7) == rank + 3
                assert sum((b & 7) == rank + 3 for b in op) == n + 1
                issue = [b for b in bytes.fromhex(changed) if (b & 7) == k][n]
                assert issue >> 3 == op[-1] >> 3
                if kind == "onward":
                    stats["new reader changed"] += altered
            else:
                assert ticket is None
    return stats


if __name__ == "__main__":
    raw = gzip.decompress(FILE.read_bytes())
    print(sha256(raw).hexdigest())
    print(verify(raw))
