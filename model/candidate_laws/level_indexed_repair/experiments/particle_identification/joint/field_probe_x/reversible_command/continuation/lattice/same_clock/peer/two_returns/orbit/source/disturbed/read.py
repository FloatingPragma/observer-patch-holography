"""Recover a slow shift on paired copies and check withheld reports."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "protocol.py"))
V = run_path(str(HERE / "verify.py"))
F = run_path(str(HERE.parent / "forecast.py"))
DIGEST = "a2f2b34108bf5702161d1b1212e28b4acd290c56cc5f15db2255119f08fa8f2c"


def prices(run):
    return tuple(run["bills"][str(j)]["requests"][0].count("1") for j in R["STOPS"])


def signal(bills, other):
    gap = tuple(b - a for a, b in zip(bills, other, strict=True))
    return tuple(b - a for a, b in zip(gap, gap[1:]))


def decoder(early):
    """No names after calibration, no grant labels, no H readings."""
    assert len(early) == 8
    words = {
        tuple(
            int(early[(j + a) % 8]) - int(early[(j + a + 4) % 8]) for j in range(36, 39)
        ): a
        for a in range(8)
    }
    assert len(words) == 8 and len({w[:2] for w in words}) < 8
    return words


def dates(q, phase):
    return tuple(t for t in range(41, 57) if (t + phase - q) % 8 == 0)


def readout(run, p, h, s, chart, other):
    book = bytes.fromhex(run["words"][str(p)])
    early = F["stream"](book, chart[p][1], s)[:16]
    index = decoder(early[8:16])
    phase = index[signal(prices(run), prices(other))]
    (q,) = F["learned"](run, p, h, chart, 9, 16)
    return phase, dates(q, phase), F["shifted"](F["slow_signs"](early), phase)


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    stats = Counter()
    panels = json.loads(raw)
    assert [l["sites"][0] for l in panels] == [662994, 1728332]
    for lab in panels:
        p, h, d, s, x, f, y = lab["sites"]
        chart = {int(k): v for k, v in lab["chart"].items()}
        runs = lab["runs"]
        assert set(runs) == set(R["KEYS"])
        outcomes = defaultdict(set)
        phases = Counter()
        altered = 0
        for key, run in runs.items():
            stats["payments"] += V["replay"](lab, chart, key)
            stats["bills"] += len(run["bills"])
            companion = key[:2] + str(int(key[2]) ^ 2)
            other = runs[companion]
            a, predicted, signs = readout(run, p, h, s, chart, other)
            phases[a] += 1
            actual = F["learned"](run, p, h, chart)
            assert predicted == actual and len(actual) == 2
            assert set(predicted).isdisjoint(F["learned"](other, p, h, chart))
            outcomes[prices(run)].add(actual)
            stats["dates"] += len(actual)
            assert a == (3 * int(key[1]) - 2 * int(key[2])) % 8

            def stream(v, history=run):
                return F["stream"](
                    bytes.fromhex(history["words"][str(p)]), chart[p][1], v
                )

            fast = stream(f)
            assert fast[:56] == stream(f, other)[:56]
            altered += int(fast[12:15] != fast[36:39])
            slow = stream(s)
            baseline = F["cycle"](slow, 8)
            assert slow[32:56] == F["shifted"](baseline, a) * 3
            j = 32 + slow[:16].index(True)
            assert signs == tuple(int(slow[t] == slow[t + 3]) for t in range(j, j + 8))
            stats["signs"] += len(signs)
            costs = prices(run)
            assert all(
                costs[j + 1] - costs[j] == 2 - slow[36 + j] - fast[36 + j]
                for j in range(3)
            )
            for change in R["SCHEDULES"]:
                if change == key[0]:
                    continue
                wrong = runs[change + companion[1:]]
                candidate = decoder(baseline).get(signal(costs, prices(wrong)))
                stats[
                    (
                        "rejected"
                        if candidate is None
                        else "same" if candidate == a else "false"
                    )
                ] += 1
        assert phases == {i: 4 for i in range(8)} and altered
        assert max(map(len, outcomes.values())) >= 3
        stats["changed"] += altered
    return dict(stats)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    print(check())
