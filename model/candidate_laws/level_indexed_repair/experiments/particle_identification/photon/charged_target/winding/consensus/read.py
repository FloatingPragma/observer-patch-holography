"""Verify the native acknowledgement, both scientists' clocks and matched work bills."""

from collections import namedtuple
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PI = HERE.parents[3]
CASH = run_path(str(PI / "matter/signed/catch_return/read.py"))
X, L, D, R = CASH["X"], CASH["L"], CASH["OLD"]["D"], CASH["R"]
peers, slot = CASH["peers"], CASH["slot"]
Site = namedtuple("Site", "value holding first")


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def discharge(u, row, h):
    def inspect(ticket):
        out, inc = ticket
        k = out & 7
        v = peers(u)[k]
        assert out >> 3 == inc >> 3 and (inc & 7) == slot(u, v)
        return k, h[v]

    paid = [inspect(t) for t in row["jobs"]]
    confirm = [inspect(t)[0] for t in row["confirm"]]
    assert confirm == [0, 1, 2]
    first = paid[0][0]
    assert [k for k, _ in paid] == [(first + j) % 3 for j in range(len(paid))]
    assert (first + len(paid)) % 3 == 0
    # A refused issue then one grant and a success certifies final stock one.
    # All three confirmations repeat that operation on a disposable copy.
    n = 1 + len(paid) - row["grants"]
    return Site(sum(w for _, w in paid) - row["grants"] * h[u], n, first)


def settlement(row, ref, case, sense, tags, opening):
    observed = row["cuts"]
    assert len(observed) == 5 and len(row["tickets"]) == 4
    captured = case == "flight"
    incoming = opening != "off"
    science = captured and incoming
    page = (
        [32674305 if sense == "1" else 32670721, 1]
        if tags == "ordered" and incoming
        else None
    )
    assert ref["pair"][str(X)] == page and ref["pair"][str(L)] == (
        page if science else None
    )
    assert row["capture"] == ref["capture"]
    credits = []
    for u in (L, X):
        c, _, w = ref["events"][str(u)]
        credits.append(c + sum((v & 7) >= 3 for v in bytes.fromhex(w)))
    assert credits == [int(science), int(captured) + int(incoming)]
    kept = [page if science else None, page]
    offer, ack = None, 0

    def predicted():
        return dict(credit=list(credits), retained=list(kept), offer=offer, ack=ack)

    assert observed[0] == predicted()
    expected = [X, D, R, L] if science else [X, L, D, R]
    masks = {
        L: (7 if science and tags != "quiet" else 0),
        X: (7 if incoming and tags != "quiet" else 0),
    }
    for i, (u, v, out, inc) in enumerate(row["tickets"], 1):
        assert u == (L if i == 1 else X) and v == expected[i - 1]
        assert peers(u)[out & 7] == v and (inc & 7) == slot(u, v)
        assert out >> 3 == inc >> 3 == masks[u]
        if v in (L, X):
            dest = int(v == X)
            masks[v] |= masks[u]
            assert masks[v] in (0, 7)
            credits[dest] += 1
            kept[dest] = kept[dest] or kept[1 - dest]
            if v == X:
                offer = kept[0]
            elif offer and offer == kept[0] and not ack:
                ack = credits[0]
        assert observed[i] == predicted()
    assert ack == (2 if science and page else 0)
    if ack:
        writer, stamp = page
        assert row["witnessed"] == [
            [
                2,
                7,
                [
                    dict(
                        sources=[0, 1],
                        writer=[str(writer // 2), writer % 2],
                        writerCredit=stamp,
                        AdaAcknowledgementCredit=2,
                    )
                ],
            ]
        ]
        assert kept == [page, page] and credits == [2, 3]
    else:
        assert row["witnessed"] == []
    return ack


def main():
    rows = load(HERE / "books.json.gz")
    parent = load(HERE.parent / "books.json.gz")
    h = CASH["calibrate"](load(CASH["HERE"] / "books.json.gz")["standards"])
    arms = [("ordered", w) for w in ("source", "short", "off")] + [
        ("quiet", "source"),
        ("joined", "source"),
    ]
    assert set(rows) == {
        f"{a}/{b}/{s}/{t}/{w}"
        for a in ("-1", "1")
        for b in ("blank", "flight")
        for s in ("-1", "1")
        for t, w in arms
    }
    n = 0
    panels = {}
    for key, row in rows.items():
        optical, case, sense, tags, opening = key.split("/")
        ref = parent[optical]["/".join(key.split("/")[1:])]
        n += bool(settlement(row, ref, case, sense, tags, opening))
        for cut in ("before", "after"):
            panels[key, cut] = [discharge(u, row[cut][str(u)], h) for u in (X, L)]
    assert n == 8
    for optical in ("-1", "1"):
        for sense in ("-1", "1"):
            for tags, opening in arms:
                for cut in ("before", "after"):
                    a, b = (
                        panels[f"{optical}/{case}/{sense}/{tags}/{opening}", cut]
                        for case in ("flight", "blank")
                    )
                    paid = cut == "after" and opening != "off"
                    assert [f.value - z.value for f, z in zip(a, b)] == (
                        [1, -4] if paid else [-3, 0]
                    )
                    assert [f.holding - z.holding for f, z in zip(a, b)] == (
                        [0, 1] if paid else [1, 0]
                    )
                    assert [f.first for f in a] == [
                        peers(X).index(D if paid else L),
                        peers(L).index(X),
                    ]
                    assert [f.first for f in b] == [
                        peers(X).index(L),
                        peers(L).index(X),
                    ]
    print(
        "Eight acknowledged writer pages at L credit 2 and X credit 3; 32 controls/comparisons without an acknowledgement."
    )
    print(
        "Matched charge at X,L: (−3,0) before, (+1,−4) after the scientific payment, including quiet and prejoined probes."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
