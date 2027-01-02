"""Test every arrival, absence and phase in the published prediction."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))
X = R["X"]
OFFSETS = {
    "A": (18, None, 14, 12, 10, None),
    "B": (6, 4, None, 12, None, 8),
    "AB": (14, 12, 22, 20, None, 16),
    "BA": (14, None, 10, 8, 6, None),
    "BB": (14, 12, 22, 20, None, 16),
}


def first(x, y):
    assert min(len(x), len(y)) >= 288
    return next(
        (
            j + 1
            for j, (a, b) in enumerate(zip(x[:288], y[:288], strict=True))
            if a != b
        ),
        None,
    )


def forecast(label, q):
    if label == "AA":
        return (None, None)
    offset = OFFSETS[label][q % 6]
    assert offset is not None
    i = 2 * q + offset
    return (None, i) if label == "BB" else (i, None)


def check():
    raw = decompress((HERE / "arrivals.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "d9f7f659e235ac9439826d438cdf6e37ce44acacdb2eec95c1a8d35df031e5e1"
    )
    book = R["archive"]()
    summary = Counter()
    results = {}
    for (flip, cold, runs), order in zip(json.loads(raw), (False, True), strict=True):
        assert flip == order and cold == book[int(order)][2]
        slots, h0, start = X["initial"](1744, flip, cold)
        prices = R["prices"](h0, slots)
        expected = [
            (p, a, t)
            for p in ("", "A", "B")
            for a in ("", "A", "B")
            for t in (range(73, 79) if a else (0,))
        ]
        for row, (p, a, t) in zip(runs, expected, strict=True):
            job, (setup, log, pages, probe) = row
            assert job == [96, 2, p, [t if a == "A" else 0, t if a == "B" else 0]]
            h, lane = h0, start
            src = {"A": 34, "B": 37}
            assert len(setup) == len(p)
            if p:
                h, lane, saved = X["replay"](h, slots, [src[p]], lane)
                assert saved == setup[0]
            events = {0: 2}
            if a:
                events[src[a]] = t
            end, lane = R["replay"](slots, h, lane, 96, events, log, pages)
            assert log["0"][0] == 2
            z = p + a
            assert end == X["RUN"](R["D"], slots, h0, [src[c] for c in z])[0]
            assert probe == X["replay"](end, slots, [26], lane)[2]
            assert R["window"](pages, 32, 240) == ("DSS", "DDS", "SDS")[prices[z]]
            signs = tuple(R["signs"](pages, v) for v in (32, 33))
            if not a:
                base = signs
                summary["references"] += 1
                continue
            q, _, u, v = log[str(src[a])]
            prediction = forecast(z, q)
            obs = tuple(first(x, y) for x, y in zip(base, signs, strict=True))
            results[flip, z, t] = (q, *obs)
            if obs != prediction:
                print("mismatch", flip, z, t, q, obs, prediction)
            assert (obs[0] is None or obs[0] > u) and (obs[1] is None or obs[1] > v)
            summary["matched"] += obs == prediction
            summary["overrun"] += q != t
            summary["32"] += obs[0] is not None
            summary["33"] += obs[1] is not None
    print(summary)
    for z in ("A", "B", "AB", "BA", "AA", "BB"):
        print(z, [results[False, z, t] for t in range(73, 79)])
    assert summary == {
        "matched": 72,
        "overrun": 18,
        "32": 48,
        "33": 12,
        "references": 6,
    }
    for z in ("A", "B", "AB", "BA", "AA", "BB"):
        for t in range(73, 79):
            assert results[False, z, t] == results[True, z, t]
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
