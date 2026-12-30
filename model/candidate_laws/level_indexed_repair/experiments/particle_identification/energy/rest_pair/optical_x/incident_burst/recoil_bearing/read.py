"""Compare the commissioned work bearings and reconstruct the common bids."""

from collections import defaultdict
from fractions import Fraction as Q
import gzip
import json
from math import sqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BURST = run_path(str(HERE.parent / "read.py"))
RULER = run_path(
    str(HERE.parents[3] / "recoil/equal_impulse/incoming/common_ruler/read.py")
)
X, R, L, D = (BURST[k] for k in ("X", "R", "L", "D"))


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def bearings(row):
    finite, exact = RULER["responses"](row)

    def geometry(h):
        def squared(u, v):
            return h[u, u] + h[v, v] - h[u, v] - h[v, u]

        outward = squared(X, R)
        side = squared(X, L)
        return outward, side, (outward + side - squared(R, L)) / 2

    # Independently pair every native receipt, including its original tag, in
    # each work column. Issuing is confined to the predeclared interior.
    for pages in [row["commissioning"], *row["rows"].values()]:
        sent, got = defaultdict(list), defaultdict(list)
        for site, page in pages.items():
            u = int(site)
            for raw in bytes.fromhex(page):
                label, k = divmod(raw, 8)
                if k < 3:
                    sent[u, row["near"][site][k]].append(label)
                else:
                    got[row["priority"][site][k - 3], u].append(label)
        assert sent == got
    return geometry(finite), geometry(exact)


def work():
    z = load(HERE / "calorimeter.json.gz")
    archive = load(HERE.parent / "books.json.gz")["rows"]
    for sense, rec in z.items():
        assert rec["paid"] == archive[f"{sense}/optical/two"]["steps"][:-1]
        ref = rec["rows"]["-/-"]["jobs"]
        common = [
            (R, 32676871),
            (R, 32670725),
            (R, X),
            (L, 32670739),
            (L, 32676879),
            (L, X),
            (X, D),
            (X, R),
        ]
        assert [BURST["wire"](t) for t in ref] == common

        def check_credit(custody, u, credits, sink):
            home, credit, debit, stock, collector = custody
            assert (
                home == u
                and (credit, debit) == credits
                and stock >= 2
                and collector == sink
            )

        def restored(row):
            return [BURST["wire"](e) for e in row["jobs"]] == common

        assert len(rec["rows"]) == 16 and len(rec["inputs"]) == 12
        for key, row in rec["rows"].items():
            parks, bid = key.split("/")
            h = [] if parks == "-" else [R if k == "R" else L for k in parks]
            give = [] if bid == "-" else [R if k == "R" else L for k in bid]
            assert len(h) == len(row["custody"])
            for j, (u, v) in enumerate(zip(h, row["custody"])):
                check_credit(v, u, (1, 4) if u == R else (1, 0), j)
            assert restored(row) == (set(h) <= set(give))
            assert row["restored"] == (set(h) == set(give))
            if row["restored"]:
                assert row["jobs"] == ref
        for key, row in rec["inputs"].items():
            park, pay = key.split("/")
            held = [] if park == "-" else list(map(int, park))
            for j, (k, v) in enumerate(zip(held, row["custody"], strict=True)):
                check_credit(v, X, (k + 1, 0), j)
                assert v[3] == 1 + k - j
            assert row["paid"][:4] == rec["paid"][:4]
            assert row["restored"] == (len(held) == int(pay))
            assert restored(row) == (len(held) <= int(pay))
            if row["restored"]:
                assert (row["paid"], row["jobs"]) == (rec["paid"], ref)


def main():
    z = load(HERE / "books.json.gz")
    archive = load(HERE.parent / "books.json.gz")["rows"]
    exacts = {}
    extrema = {j: [] for j in (1, 2)}
    assert set(z) == {"3", "4"} and z["3"].keys() == z["4"].keys()
    for key, a in z["3"].items():
        b = z["4"][key]
        assert (a["steps"], a["past"]) == (b["steps"], b["past"])
        for stage, panels in a["charts"].items():
            for rad, u in panels.items():
                v = b["charts"][stage][rad]
                assert all(u[f] == v[f] for f in u if f != "priority")
    for width, panel in z.items():
        for key, row in panel.items():
            s, aperture, mode = key.split("/")
            if int(aperture) == R:
                orig = archive[f"{s}/{mode}/two"]
                assert row["past"] == orig["start"]
                assert row["steps"] == orig["steps"][:6]
            events = [BURST["wire"](t) for t in row["steps"]]
            assert events[:4] == [(R, X), (R, 32676871), (R, 32670725), (R, X)]
            k = BURST["peers"](X).index(int(aperture))
            assert events[4:] == [
                (X, int(aperture)),
                None if mode == "vacant" else (X, BURST["peers"](X)[(k + 1) % 3]),
            ]
            for tag, panels in row["charts"].items():
                for radius, measure in panels.items():
                    m = int(radius)
                    raw, exact = bearings(measure)
                    ref = (
                        (Q(5, 9), Q(5, 9), Q(2, 9))
                        if m == 1
                        else (Q(13, 21), Q(13, 21), Q(4, 21))
                    )
                    assert exact == ref
                    assert raw[0] > 0 and raw[1] > 0 and raw[2] > 0
                    val = float(raw[2]) / sqrt(float(raw[0] * raw[1]))
                    extrema[m].append(val)
                    exacts[m] = exact[2] / exact[0]
    print("Exact outward side cosines", exacts)
    print(
        "Finite dose cosine ranges", {r: (min(v), max(v)) for r, v in extrema.items()}
    )
    work()
    print(
        "All original branch and inlet deposits save one grant on the same restored two-job receiver."
    )


if __name__ == "__main__":
    assert __debug__
    main()
