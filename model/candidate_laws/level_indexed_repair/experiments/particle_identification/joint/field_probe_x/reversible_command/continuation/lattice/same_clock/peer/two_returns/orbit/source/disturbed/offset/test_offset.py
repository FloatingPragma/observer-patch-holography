"""Predict the phase *difference* from local receipts and the paid doors."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import groupby
import json
from pathlib import Path
from runpy import run_path
import unittest

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE.parent / "single.py"))
F = S["F"]
V = run_path(str(HERE / "verify.py"))
DIGEST = "ecbd40623051b1f9eec2d3f279e1f60f7ad880f829058b046c7b1749503ef320"


def archive(path, digest):
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == digest
    return json.loads(raw)


def dated(q0, shift):
    return tuple(q for q in range(81, 97) if (q + shift - q0) % 8 == 0)


def observe(run, chart, sites, size):
    p, h, d, s, x, f, y = sites
    book = bytes.fromhex(run["words"][str(p)])
    blocks = [tuple(g) for _, g in groupby(book, lambda op: op >= 3)]
    # The mounted command joins the ordinary issues before P intake 49.
    assert all(len(blocks[2 * j]) == 3 + size * (j == 48) for j in range(104))
    assert tuple(blocks[96][:size]) == tuple(range(size))
    extra = [chart[p][0][op] for op in blocks[96][:size]]
    groups = blocks[1:208:2]
    assert len(groups) == 104 and all(3 + chart[p][1].index(h) in g for g in groups)

    def paid(j):
        return 3 + chart[p][1].index(s) in groups[j]

    early = tuple(map(paid, range(16)))
    data = S["table"](early[8:16])

    def infer(start):
        return S["identify"](
            data,
            (len(g) - 1 for g in groups[start : start + 10]),
            lambda j: paid(start + j),
        )

    a = infer(30)
    (q0,) = F["learned"](run, p, h, chart, 9, 16)
    advance = (a + extra.count(s)) % 8
    shift = (advance - extra.count(h)) % 8
    predicted = dated(q0, shift)
    agreement = F["shifted"](F["slow_signs"](early), advance)
    # Check the independent late measurements only after forecasting.
    assert advance == infer(62)
    assert all(paid(j) == early[(j + advance) % 8 + 8] for j in range(62, 104))
    first = 80 + early.index(True)
    assert agreement == tuple(
        int(paid(j) == paid(j + 3)) for j in range(first, first + 8)
    )
    actual = F["learned"](run, p, h, chart, 81, 96)
    assert len(actual) == 2 and predicted == actual
    assert set(actual).isdisjoint(dated(q0, advance)) == (h in extra)
    assert set(actual).isdisjoint(dated(q0, a - extra.count(h))) == (s in extra)
    return a, advance, shift, actual


def audit():
    controls = archive(HERE.parent / "single.json.gz", S["DIGEST"])
    labs = archive(HERE / "books.json.gz", DIGEST)
    stats = Counter()
    assert len(labs) == len(controls) == 2
    for lab, base in zip(labs, controls, strict=True):
        sites = lab["sites"]
        p, h, d, s, x, f, y = sites
        assert sites == base["sites"]
        chart = {int(k): v for k, v in lab["chart"].items()}
        expected = {662994: (f, h, s), 1728332: (f, s, h)}
        assert tuple(chart[p][0]) == expected[p]
        assert len(lab["runs"]) == 9
        for key in ("E30", "G43", "J33"):
            control = base["runs"][key]
            a0, _, _, ref = observe(control, chart, sites, 0)
            assert a0 == (3 * int(key[1]) - 2 * int(key[2])) % 8
            for size in (1, 2, 3):
                name = key + str(size)
                run = lab["runs"][name]
                stats["payments"] += V["replay"](lab, chart, name)
                before, after = (
                    run["bills"][t]["requests"][0].count("1")
                    for t in ("before", "after")
                )
                assert after - before == size
                a, advance, shift, actual = observe(run, chart, sites, size)
                assert a == a0
                change = (1 if p == 662994 else -1) if size == 2 else 0
                assert all(
                    (t - r) % 8 == change % 8 for t, r in zip(actual, ref, strict=True)
                )
                stats[change] += 2
                if key == "E30" and size == 2:
                    print(p, ref, actual, after - before)
    return dict(stats)


class Offset(unittest.TestCase):
    def test_all(self):
        result = audit()
        print(result)
        self.assertEqual(result["payments"], 348228)
        self.assertEqual([result[j] for j in (-1, 0, 1)], [6, 24, 6])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    unittest.main()
