"""Read the issued and received cross-reports and compare the original science books."""

import gzip
import json
import sys
from fractions import Fraction
from math import inf
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
A, B = 417, 160
PAYER = {A: 422, B: 1601}
OPENINGS = ("-1/4/1/1603", "-1/4/2/189")


def project(row):
    """Remove only the three paired transfers paid by each reporter."""
    result = {}
    for u, word in row["raw"].items():
        drops = row["added"].get(u, [])
        assert sorted(set(drops)) == drops
        book = bytes.fromhex(word)
        assert all(0 <= i < len(book) for i in drops)
        kept = bytes(x for i, x in enumerate(book) if i not in drops)
        if kept:
            result[u] = kept.hex()
    return result


def directions(pages):
    return {u: [v % 8 for v in bytes.fromhex(s)] for u, s in pages.items()}


def dates(g, ext, row):
    books, payments = g["RELAY"]["L"]["signed"](row["raw"], False)
    marks = {
        u: [i for i, (sense, v, _) in enumerate(books[u]) if (sense, v) == ("in", p)]
        for u, p in PAYER.items()
    }
    assert all(len(x) == 36 for x in marks.values())
    words = {
        u: [v if sense == "out" else -v for sense, v, _ in book]
        for u, book in books.items()
    }
    seq, pred = g["CLOCK"]["order"](words)
    order, _, _ = ext(seq, pred, marks, "order")
    interval, _, witness = ext(seq, pred, marks, "pair")
    return seq, pred, marks, books, payments, order, interval, witness


def paired_turns(row, links):
    adds = {(int(u), i) for u, stamps in row["added"].items() for i in stamps}
    sent = {src for recv, src in links.items() if recv in adds}
    received = {recv for recv, src in links.items() if src in adds}
    assert adds == sent | received and len(sent) == len(received) == 3 * len(
        row["started"]
    )
    assert all(sum(u == int(caller) for u, i in sent) == 3 for caller in row["started"])
    return {(src, dst) for dst, src in links.items() if dst in received}


def check(guide, mark14):
    g = run_path(str(guide))
    ext = run_path(str(mark14))["extremal"]
    data = json.loads(gzip.decompress((HERE / "mark_reports.json.gz").read_bytes()))
    published = g["SOURCE"]["load"](guide.parent.parent / "labels.json.gz")
    legs = {k: legs for k, _, _, _, legs in g["archive"]() if k in data}
    assert set(data) == set(OPENINGS) == set(legs)
    for guide_index, name in enumerate(OPENINGS):
        rows = data[name]
        assert len(rows) == 72
        desired = (-guide_index, 1 - guide_index)
        original_lower = desired[0]
        for key, row in rows.items():
            ink, live, call, reply, caller, mode = key.split("/")
            caller = int(caller)
            blank = rows[f"{ink}/{live}/{call}/{reply}/{caller}/blank"]["raw"]
            if live == "1" or ink == "3":
                assert blank == published[name][ink if live == "1" else "quiet"]
            clean = project(row)
            assert len(row["started"]) == {"blank": 0, "one": 1, "reply": 2}[mode]
            _, links = g["RELAY"]["L"]["signed"](row["raw"], False)
            turns = paired_turns(row, links)
            disrupted = (
                live == "1"
                and call == "14"
                and mode != "blank"
                and (not guide_index or caller == B)
            )
            assert (directions(clean) != directions(blank)) == disrupted
            if not disrupted and live == "1":
                for send, receive, _ in legs[name]:
                    for u, i in (send, receive):
                        assert (
                            bytes.fromhex(clean[str(u)])[i]
                            == bytes.fromhex(blank[str(u)])[i]
                        )
            if call == "12" and mode == "one":
                assert clean == blank
            if ink != "3":
                continue
            seq, pred, marks, books, payment, order, interval, witness = dates(
                g, ext, row
            )
            if call == "12" and caller == B and mode == "one" and live == "1":
                assert witness[A, B] == (14 - guide_index, 14)
                assert witness[B, A] == (12, 13 - guide_index)
                (ticket,) = [
                    (src, dst) for src, dst in turns if (src[0], dst[0]) == (B, A)
                ]
                (src, dst) = ticket
                assert marks[B][11] < src[1] and dst[1] < marks[A][12 - guide_index]
                ((rx, tx),) = [
                    (r, s) for r, s in payment.items() if (s[0], r[0]) == (A, B)
                ]
                assert marks[A][13 - guide_index] < tx[1] and rx[1] < marks[B][13]
                assert books[A][tx[1]] == ("out", B, 3) and books[B][rx[1]] == (
                    "in",
                    A,
                    3,
                )
                # Under a one-percent relative change in pilot rate, the same
                # positive phase difference satisfies every order on both guides.
                anchors = {}
                for u, indices in marks.items():
                    for n, i in enumerate(indices, 1):
                        t = Fraction(n) if u == A else Fraction(101 * n - 13, 100)
                        anchors[u, i] = (t, t)
                g["verify_order"](seq, pred, anchors)
                assert anchors[B, marks[B][13]][0] - anchors[A, marks[A][13]][
                    0
                ] == Fraction(1, 100)
            if call in ("12", "20") and live == "1":
                expected = (
                    desired
                    if mode == "reply" or (mode == "one" and caller == B)
                    else (original_lower, inf)
                )
                assert interval == expected and order == (
                    (-inf, inf) if guide_index else (0, inf)
                )
            if call == "12" and mode == "one" and caller == B and live == "0":
                assert interval == (-inf, desired[1])
            if call == "12" and mode == "reply":
                other = B if caller == A else A
                (out,), (back,) = (
                    [(s, d) for s, d in turns if (s[0], d[0]) == (a, b)]
                    for a, b in ((caller, other), (other, caller))
                )
                assert out[0][1] < marks[caller][13] < back[1][1]
                assert out[1][1] < marks[other][13] < back[0][1]
            if (
                call == "14"
                and caller == B
                and mode == "one"
                and live == "1"
                and guide_index
            ):
                assert disrupted and order == (-inf, 0)
        print(
            f"{name}    equal uniform pilot interval {desired}    unequal-rate common difference 1/100"
        )
    print(
        "144 exposures checked, including report pairing, quiet controls, science labels and held twentieth marks."
    )


if __name__ == "__main__":
    if not __debug__ or len(sys.argv) not in (1, 3):
        raise SystemExit(
            "Use assertions; optional arguments are the guide.py and mark14.py files."
        )
    files = (
        [Path(x).resolve() for x in sys.argv[1:]]
        if len(sys.argv) == 3
        else [HERE / "guide.py", HERE / "mark14.py"]
    )
    check(*files)
