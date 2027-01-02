"""Replay the 162 grants on every arm and read worker 1's payers from its own book."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "read.py"))
SCAN = (0,) * 162


def programs():
    for prefix in ((), (2,), (34,), (2, 34)):
        for bid in range(3):
            yield prefix, bid
    yield (25,), 0
    for x in range(38):
        yield (25, x), 0


def comparison(panel, original, doors, slots, hands, credits):
    """Remove the exact scan interval and compare every other entry to the old trial."""
    baseline = {tuple(sources): records for sources, records in original}
    assert [(tuple(p), n) for p, n, _ in panel] == list(programs())
    retained = {}
    for prep, bid, sample in panel:
        assert isinstance(sample, list), (prep, bid, sample)
        prefix = tuple(prep)
        deltas, records = sample
        before, after = len(prefix), len(prefix) + len(SCAN)
        assert len(records) == after + bid + 1
        outside = records[:before] + records[after:]
        assert outside == baseline[prefix + (13,) * bid], (
            prep,
            bid,
            "purchase changed",
        )

        # Independently replay the opening's cyclic doors through every launch.
        first, prior, _ = BASE["run"](doors, slots, hands, prefix)
        assert prior == records[:before]
        last, insertion, _ = BASE["run"](doors, slots, first, SCAN)
        window = records[before:after]
        assert insertion == window and last == first, (prep, bid, "scan")
        _, later, _ = BASE["run"](doors, slots, last, (13,) * bid + (18,))
        assert later == records[after:]

        # Check all native clock deltas against receipts, and their propagation
        # through the rest of the books. Issues never advance these clocks.
        counts = BASE["credits_at_cut"]
        assert deltas == counts(window, [0] * 38)
        assert counts(records, credits) == [
            t + dt for t, dt in zip(counts(outside, credits), deltas, strict=True)
        ]
        assert [deltas[u] for u in (1, 22, 35)] == [147, 117, 78]
        payers = tuple(
            slots[1][op - 251]
            for _, books in window
            for op in bytes.fromhex(books.get("1", ""))
            if op >= 251
        )
        assert Counter(payers) == {2: 49, 4: 49, 10: 49}
        if bid == 0:
            assert prefix not in retained
            retained[prefix] = payers
        else:
            assert payers == retained[prefix]
    assert len(retained) == 43
    return retained


def audit():
    """Return worker 1's ordered scan payers, indexed by the pre-scan grants."""
    raw = decompress((HERE / "scan.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "c6b80dc126781f012c0842e2527d6f50ee84b145fd29a3b85c5dd3e1fad1d910"
    )
    first, second = json.loads(raw)
    original = decompress((HERE / "books.json.gz").read_bytes())
    assert (
        sha256(original).hexdigest()
        == "ccbe58a9be84d475c5973b82036fd3a2c79b627da81d2fae1655237f0a2e743b"
    )
    a, b = json.loads(original)
    doors, slots, hands, credits = BASE["opening"]()
    result = comparison(first, a, doors, slots, hands, credits)
    assert result == comparison(
        second, b, doors, [s[::-1] for s in slots], hands, credits
    )
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    table = audit()
    print(
        f"{len(table)} preparations, {len(list(programs()))} programmes per priority."
    )
    print("All 38 books, scan credits, post-scan bids and probes agree.")
