"""Count missed detections separately from indistinguishable records."""

from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
run = run_path(str(HERE / "traffic_run.py"))
read = run_path(str(HERE / "read.py"))
DIGEST = "3b798dd0397335cc855fe106f0cc1b5473928ac2e1c5a2356c25bb91c4f97ca7"
SECOND = "902c886cb745b413e7cca4d460d8e420cd1eed05c9ce7111409e78739e8cb79b"
EARLY = (-3, -2)
EXIT = ((0, 0), (3, 0))


def records(paired=False):
    raw = gzip.decompress(run["SECOND" if paired else "FILE"].read_bytes())
    assert sha256(raw).hexdigest() == (SECOND if paired else DIGEST)
    panel = run["probe"]["rim"](202, 0, 5)
    _, _, offset = run["moving"]["lab"]["chart"](202, 0)
    for (design, inner, outer, words), (x, sign, launch) in zip(
            json.loads(raw), run["trials"](paired), strict=True):
        expected = [list(map(list, x)), list(sign), launch] if paired else [list(x), sign, launch]
        assert design == expected
        assert len(bytes.fromhex(inner)) == len(bytes.fromhex(outer)) == 32
        books = {z: tuple(read["decode"](u // 2, offset[u // 2], False, w))
                 for (z, u), w in zip(panel.items(), words, strict=True)}
        yield (x, sign), launch, books


def original(word, j):
    groups = list(read["groups"](word))
    k = 4 * j - 1
    if len(groups) <= k or 1 + sum(map(len, groups[:k])) != 6 * j:
        return None
    return {"0": 0, "01": 1, "012": 2}.get(groups[k])


def detect(early, later):
    """Read only closed groups, including the fallback at the second station."""
    groups = list(read["groups"](early))
    if len(groups) < 3:
        return None
    if groups[2] != "012":
        return "0" in groups[1]
    groups = list(read["groups"](later))
    return groups[5] == "01" if len(groups) >= 6 else None


def ambiguity(rows, sites, calibrated=False):
    """Group complete retained books. Only one answer is possible per key."""
    data = defaultdict(Counter)
    for setting, launch, words in rows:
        key = tuple(words[x] for x in sites)
        if calibrated:
            key = (setting, key)
        data[key][launch == 3] += 1
    tied = [counts for counts in data.values() if len(counts) > 1]
    return (len(tied), sum(c.total() for c in tied), sum(c[True] for c in tied),
            sum(min(c.values()) for c in tied))


def first_payment(books):
    """Match the first extra arm to its recipient. Require closed groups."""
    def first(x):
        return next(read["groups"](books[x]))

    source = first((-4, -1))
    assert source in ("01", "1", "12")
    # The other arm supplies a receipt even if the extra arm is absent.
    assert first((-5, -3)) == "01"
    destination = first((-4, -2))
    assert "2" in destination
    assert ("2" in source) == ("1" in destination)
    return "1" in destination


def audit(paired=False):
    rows = list(records(paired))
    stats = Counter()
    missed = set()
    for setting, launch, words in rows:
        assert first_payment(words) == (launch == 3)
        expected = (0, 1, 1, 2)[launch]
        for j, site in enumerate(EXIT, 1):
            result = original(words[site], j)
            verdict = "correct" if result == expected else "unknown" if result is None else "wrong"
            stats[j, verdict] += 1
            if result != expected:
                missed.add(setting)
        decision = detect(words[EARLY], words[EXIT[0]])
        stats["double" if launch == 3 else "other", decision] += 1
        if paired and decision != (launch == 3):
            assert setting[0] == ((-2, -1), EARLY)
    stats["all four"] = len(rows) // 4 - len(missed)
    forward = [z for z in rows[0][2] if z[0] >= 0]
    assert len(forward) == 26
    cameras = {"returns": EXIT, "forward": forward, "earlier": (EARLY, EXIT[0])}
    ties = {(tag, known): ambiguity(rows, sites, known)
            for tag, sites in cameras.items() for known in (False, True)}
    return stats, ties


if __name__ == "__main__":
    print(audit())
    print(audit(True))
