"""Predict the next P-to-H report before reading any return mark or F entry."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def forecast(sites, chart, words, out):
    p, h, _, _, _, f, y = sites
    incoming = [chart[h][1][c - 3] for c in bytes.fromhex(words[h]) if c >= 3]
    direct = [0]
    counts = [0]
    for i, v in enumerate(incoming, 1):
        counts.append(counts[-1] + (v == p))
        if v == p:
            direct.append(i)
    heard = [False]
    for inc, g in groupby(bytes.fromhex(words[p]), lambda c: c >= 3):
        if inc:
            received = [chart[p][1][c - 3] for c in g]
            assert received.count(h) == 1
            heard.append(f in received)
            if len(heard) > 90:
                break
    k = 0
    rows = []
    for c in bytes.fromhex(words[y]):
        if c >= 3:
            assert chart[y][1][c - 3] == f
            k += 1
        elif chart[y][0][c] == f:
            t = counts[out[k - 1]]
            if 24 <= t <= 82:
                rows.append((k, t, 3 if heard[t + 2] else 4, int(heard[t + 1])))
    assert len(out) == k and len(rows) > 1
    return direct, rows


def check():
    raw = decompress((HERE / "reserve.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "1cc4a65af375ef3383d790b3bf7cf60237afe7cde651b701d6a20df4be54375b"
    )
    data = json.loads(raw)
    originals = json.loads(decompress((R["LAB"] / "books.json.gz").read_bytes()))
    ages, errors, spans = Counter(), Counter(), Counter()
    receipts = 0
    for lab, ref in zip(data, originals, strict=True):
        sites = lab["sites"]
        p, h, d, _, _, f, y = sites
        chart = {int(k): v for k, v in lab["chart"].items()}
        assert sites == ref["sites"] and all(
            v == ref["chart"][str(u)] for u, v in chart.items()
        )
        second = chart[f][0][(chart[f][0].index(y) + 1) % 3] == p
        assert second == (p == 1728332)
        assert set(lab["runs"]) == {
            f"{n}/{r}/{leaf}" for n in (17, 83) for r in range(3) for leaf in (1, 2)
        }
        for label, run in lab["runs"].items():
            funds, r, leaf = map(int, label.split("/"))
            direct, rows = forecast(
                sites,
                chart,
                {v: run["words"][str(v)] for v in (p, h, y)},
                run["marks"][0],
            )
            # Score only now. Compare the full P stream and the hidden intake.
            count, carried = R["audit"](sites, chart, funds, r, run, leaf)
            receipts += count
            tails, sealed = R["bursts"](sites, chart, run)
            back = run["marks"][1]
            for k, t, age, b in rows:
                ages[p, age] += 1
                ix = direct[t + age]
                assert carried[t + age - 1] < k == carried[t + age]
                assert back[ix - 1] == k and back[direct[t + age - 1] - 1] < k
                assert tails[k][0] == t + 1 and (not second or tails[k][1] == b)

            def score(a, z):
                k, t, _, b = a
                j, u, _, c = z
                turns, remainder = divmod(j - k, 3)
                assert turns > 0 and not remainder
                estimate = 8 * turns - (u - t) + (c - b if second else 0)
                actual = sum(d in group for group in sealed[t + 2 : u + 2])
                assert abs(actual - estimate) <= int(not second)
                return p, actual - estimate

            for a, z in zip(rows, rows[1:]):
                assert z[0] - a[0] == 3
                errors[score(a, z)] += 1
            spans[score(rows[0], rows[-1])] += 1
    print(
        receipts, "receipts", dict(ages), "errors", dict(errors), "whole", dict(spans)
    )
    assert ages == {(662994, 3): 145, (1728332, 3): 112, (1728332, 4): 33}
    assert errors == {
        (662994, -1): 13,
        (662994, 0): 112,
        (662994, 1): 8,
        (1728332, 0): 133,
    }
    assert spans == {(662994, -1): 5, (662994, 0): 7, (1728332, 0): 12}


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
