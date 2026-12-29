"""Read the native third-mark race and compare it to the first and fourth marks."""

from collections import Counter
from fractions import Fraction
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read_interval.py"))
S, C, H, OUT = 1357, 1712, 1719, 1714
G = 1765


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def decode(row):
    paid, heard = [], []
    at = []
    for s, blocks in row["books"].items():
        u = int(s)
        out, ins = row["chart"][s]
        for visit, tape in blocks:
            for w in bytes.fromhex(tape):
                assert w < 6
                side = w < 3
                edge = (u, out[w]) if side else (ins[w - 3], u)
                (paid if side else heard).append((visit, *edge))
                if u == H and not side:
                    at.append(edge[0])
    assert Counter(paid) == Counter(heard)
    assert len(row["reports"]) == len(at)
    return paid, at


def check(raw, packet, held):
    pilot = (*packet["pilot"][:-1], 1791, 1784, 1763, 1716, H)
    assert len(set(pilot)) == len(pilot)
    fits = {}
    for side in (0, 1):
        route = OLD["follow"](OLD["events"](packet, held[f"fourth/{side}/0/0"]), S)
        marks = [j for j, u in enumerate(route) if u == C]
        assert len(marks) == 4
        third = marks[2] + 1
        assert route[third - 1 : third + 2] == [C, H, OUT]
        assert set(route[:53]) & set(pilot) == {H}
        assert third == (18, 48)[side]
        for signal in (0, 1):
            for length in (
                (0, 16, 18, 20, 24, 40, 46, 48, 50, 52) if signal else (0, 24, 40, 52)
            ):
                order = []
                for reverse in (0, 1):
                    row = raw[f"{side}/{length}/{reverse}/{signal}"]
                    paid, arr = decode(row)
                    # Infer the science prefix and the completed pilot independently
                    # from their single launches. No post-pilot science step enters.
                    science = route if not length else route[: length + 1]
                    expected = (
                        Counter(
                            (i, u, v)
                            for i, (u, v) in enumerate(zip(science, science[1:]), 1)
                        )
                        if signal
                        else Counter()
                    )
                    if length:
                        p = pilot[-length - 1 :]
                        expected.update(
                            (i, u, v) for i, (u, v) in enumerate(zip(p, p[1:]), 1)
                        )
                    assert Counter(paid) == expected
                    if length and signal and length == third:
                        assert set(arr[-2:]) == {C, 1716}
                        assert arr[-2:] == [
                            u for u in row["chart"][str(H)][1] if u in (C, 1716)
                        ]
                        order.append(arr[-2:])
                    if length and signal and length != third:
                        assert 1716 in arr
                        assert (C in arr) == (length > third)
                    # When the science and reference are simultaneous the label
                    # copied to the second receipt may already include the first.
                    if length in (24, 40) and signal:
                        assert (max(row["reports"]) == 3) == (side == 0)
                        assert (C in arr) == (side == 0)
                    if signal and length in (0, 52):
                        pre = row["bids"]["before"]
                        post = row["bids"]["after"]
                        assert pre[0] is None and pre[1] == post[0] == post[1]
                        assert pre[1][:3] == [H, OUT, 0] and pre[1][-2:] == [2, 2]
                        assert C in arr
                        assert row["reports"][arr.index(C)] == 3
                        assert (third + 1, H, OUT) in paid
                    if not signal and length:
                        assert arr == [1716] and row["reports"] == [0]
                        assert row["bids"]["pilot"][0][:2] == [H, C]
                    if length and signal and side == 0 and length == 16:
                        assert arr == [1714, 1716] and row["reports"] == [0, 0]
                        same_source = raw[f"{side}/52/{reverse}/1"]["bids"]["after"][0]
                        assert row["bids"]["pilot"][0] == same_source

                if order:
                    assert order[0] == order[1][::-1]
        # Decode the first tie and fourth relative to the same fixed reference.
        gorders = []
        for rev in (0, 1):
            first = held[f"first/{side}/6/{rev}"]
            fourth = held[f"fourth/{side}/58/{rev}"]
            a = OLD["decode"](packet, first)[G]
            b = OLD["decode"](packet, fourth)[G]
            assert [v for t, v in a if t == "in"] in ([1766, 1788], [1788, 1766])
            gorders.append(a)
            assert [v for t, v in b if t == "in"] == (
                [1788, 1766] if side == 0 else [1766, 1788]
            )
            assert a[-1] == b[-1] == ("out", 1674)
            assert (
                max(first["clockReports"][str(G)]) == 1
                and max(fourth["clockReports"][str(G)]) == 4
            )
        assert gorders[0][:2] == gorders[1][:2][::-1]
        fits[side] = (marks[0], third, marks[3])
    assert len(raw) == 56
    # A minimax fit on the contact-timing example, not a physical rate.
    d = [Fraction(fits[0][i] - fits[1][i]) for i in range(3)]
    defect = d[0] - 3 * d[1] + 2 * d[2]
    assert d == [0, -30, 4] and defect == 98
    e = defect / 6
    best = [d[0] - e, d[1] + e, d[2] - e]
    assert best[2] - best[1] == (best[1] - best[0]) / 2
    print(
        "56 native comparisons: the third mark on door 0 arrives before door 1; the fourth arrives after."
    )
    print(
        "Both third-mark arrivals save one grant on the same H→1714 job. An early pilot duplicates that job with report 0."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    check(
        load(HERE / "books.json.gz"),
        load(HERE.parent / "books.json.gz"),
        load(HERE.parent / "held.json.gz"),
    )
