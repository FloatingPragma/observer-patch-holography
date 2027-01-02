"""Check issues at the two listeners and their ordered intervals."""

from bz2 import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path


def check():
    source = run_path(str(Path(__file__).with_name("listener.py")))
    raw = decompress(source["A"]["FILE"].read_bytes())
    assert sha256(raw).hexdigest() == source["DIGEST"]
    expected = {
        (4224, False): (26, 41),
        (4224, True): (23, 41),
        (4228, False): (24, 48),
        (4228, True): (29, 41),
    }
    words = {}
    for row, (mute, reverse) in zip(
        json.loads(raw), product((False, True), repeat=2), strict=True
    ):
        assert row[:3] == [474962, mute, reverse]
        for budget, arm, posts in row[5]:
            if arm not in ([], [4650]):
                continue
            for u in (4224, 4228):
                key = (mute, reverse, budget, u, bool(arm))
                assert key not in words
                words[key] = bytes.fromhex(dict(posts)[u])
    assert len(words) == 32
    for reverse, budget in product((False, True), (60, 72)):
        intervals = {}
        for (u, loaded), cut in expected.items():
            w = words[False, reverse, budget, u, loaded]
            assert bytes(x & 127 for x in w) == words[True, reverse, budget, u, loaded]
            i, j = (
                next(t for t, x in enumerate(w, 1) if x % 8 < 3 and x & bit)
                for bit in (64, 128)
            )
            assert (i, j) == cut
            part = w[i:j]
            assert part.count(194) == int(u == 4228 and loaded)
            assert (
                len(part) + 13 * part.count(194)
                == {
                    (4224, False): 15,
                    (4224, True): 18,
                    (4228, False): 24,
                    (4228, True): 25,
                }[u, loaded]
            )
            intervals[u, loaded] = bytes(x & 127 for x in part)
        assert intervals[4224, True][3:] == intervals[4224, False]
        longer = iter(intervals[4228, False])
        assert all(x in longer for x in intervals[4228, True])
    print(
        "Both priorities and budgets, matched muted words. 15 within 18, 12 within 24."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
