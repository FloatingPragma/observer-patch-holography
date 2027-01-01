"""Check that four additional turns postpone each tested operation equally."""

from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "blind.py"))
Q = run_path(str(HERE.parent / "repeat.py"))
D, IDS = R["D"], R["IDS"]


def check(path=R["OUT"], digest=R["SHA"], rules="ABC"):
    data = decompress(path.read_bytes())
    assert sha256(data).hexdigest() == digest
    cases = {}
    seen = set()
    for priority, pair, hand, first, src, rule, m, _, raw, marks, _ in json.loads(data):
        if m != 23:
            continue
        pair = tuple(pair)
        key = priority, pair, tuple(hand), first
        _, near, relay, _, side, _ = D["outside"](pair)
        if (key, src) not in cases:
            cases[key, src] = Q["quiet"](key, src)
        prefix, reports, counts = cases[key, src]
        # Verify the complete prefix on which the 24 to 28 recurrence is based.
        for v, record in zip(IDS, raw, strict=True):
            assert bytes.fromhex(record).startswith(prefix[v])
        for v, values in zip((40, 19), marks, strict=True):
            assert reports[v] == values[: counts[v]]
        # First issues are already known. No extra grant has fallen due.
        doors = {u: next(c for c in prefix[u] if c < 3) for u in (near, side)}
        a = R["grants"](pair, rule, m, doors)
        b = R["grants"](pair, rule, m + 3, doors)
        assert all(counts[u] < t for u, (t, g) in a.items())
        assert b == {
            u: (t + (6 if u in (near, relay) else 3), g) for u, (t, g) in a.items()
        }
        seen.add((key, src, rule))
    assert seen == {
        (key, src, rule) for key in D["singles"]() for src in key[1] for rule in rules
    }
    print(
        f"All {len(seen)} prefixes repeat the preparation before grants. Raising m by three inserts four turns."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
