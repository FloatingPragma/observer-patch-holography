"""Use only the extra receipt at 19 to distinguish two source readings."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE / "cancel.py"))
E = C["E"]
DIGEST = "f89de85537c9811f1e48c1935b02171b01284c0d5c0d5da012ac020156c8c977"


def check():
    cases = E["R"]["read"](HERE / "hidden.json.gz", DIGEST)
    old = {tuple(k): rows[5][2] for k, *rows in E["F"]["read"]() if not k[3]}
    assert len(cases) == 2
    for rev, (key, *rows) in zip((False, True), cases, strict=True):
        assert key == [rev, 0, 0, 0, 113, 118]
        assert [r[:3] for r in rows] == [
            [x, y, z] for x in (520, 521) for y, z in ((1, 1), (0, 1), (3, 3))
        ]
        first = {}
        for x, y, total, initial, probe in rows:
            assert first.setdefault(x, initial) == initial
            words, raw, end = initial
            assert (
                E["F"]["H"]["regenerate"](True, rev, 0, (x, 1040 - x, 0, 0, -1))[1]
                == words
            )
            count, h = C["check_turn"](x, words, C["START"])
            assert h == end
            assert tuple(count.values()) == (156, 468, 234, 234, 468, 494, 494, 156)
            book = E["P"]["decode"](words, rev)
            debit = sum(v <= 0 for v in book[3])
            assert (debit - count[3], debit) == (x, 1014 + x - 520)
            # Carry the initial histories into the second clearance.
            w, m, finish = probe
            assert finish == [
                (k + sum(d < 3 for d in bytes.fromhex(v))) % 3
                for k, v in zip(end, w, strict=True)
            ]
            joined = E["P"]["decode"](
                [a + b for a, b in zip(words, w, strict=True)], rev
            )
            news = E["B"]["propagate"](joined, E["B"]["payments"](joined))
            assert [news[19], news[40]] == E["F"]["clip"](
                [a + b for a, b in zip(raw, m, strict=True)], [121, 122]
            )
            events = {u: b for u, b in E["P"]["decode"](w, rev).items() if b}
            if total == 3:
                assert events[19] == [8, 0] and m == [[276], []]
                assert set(events) == {3, 10, 8, 19}
            elif y == 0:
                assert events == ({10: [-3], 3: [10, 0]} if x == 520 else {10: [0]})
                assert m == [[], []]
            else:
                assert events == (
                    {3: [0]} if x == 520 else {3: [-8], 8: [3, -19], 19: [8, 0]}
                )
                # The observer uses no donor book in this decision.
                observed = sum(d >= 3 for d in bytes.fromhex(w[0]))
                assert observed in (0, 1) and 520 + observed == x
                assert m == [[276] * observed, []]
        a, b = first[520], first[521]
        assert a[:2] == old[tuple(key)]
        assert [u for u, v, w in zip(C["D"], a[0], b[0], strict=True) if v != w] == [
            10,
            3,
        ]
        assert a[1] == b[1]
        assert a[2] == list(C["START"]) and b[2] == [1, 0, 0, 2, 0, 1, 0, 2]
        assert rows[2][-1][0][0] == rows[5][-1][0][0]
        assert rows[1][-1][0][0] == rows[4][-1][0][0] == ""

    # Two rival extensions of the same positive source on the coarse panel.
    def calibrated(x):
        return x / (C["target"](x)[3] + x)

    raw = Q(521, 1015) / Q(520, 1014) - 1
    corrected = calibrated(521) / calibrated(520) - 1
    assert raw == Q(19, 20300) and corrected == Q(193, 175905)
    assert min(raw, corrected - raw) > Q(16, 100000)
    print(
        "19 reads 0/1, controls 0/0 and 1/1. Relative tide changes 0,", raw, corrected
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check()
