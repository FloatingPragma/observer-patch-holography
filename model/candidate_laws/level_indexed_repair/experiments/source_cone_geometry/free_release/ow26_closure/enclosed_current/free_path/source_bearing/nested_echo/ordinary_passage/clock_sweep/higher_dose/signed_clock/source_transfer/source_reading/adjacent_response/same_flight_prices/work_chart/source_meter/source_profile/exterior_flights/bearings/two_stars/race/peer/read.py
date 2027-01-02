"""All ordinary prefixes, matched causal paths and peer reports on opening B."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
Z = run_path(str(HERE.parent / "curvature.py"))
C, F = Z["C"], Z["F"]
DIGEST = "aa4d0e54d598b6bc2a3e3d94f671135fc21bdf89fe2201bf4a2064cf29a4450f"
CUTS = {7: (101, 201, "5142303"), 18: (60, 120, "415240315")}
PATHS = ((7, 16, 33, 52, 35, 18), (18, 9, 20, 37, 56, 35, 52, 33, 16, 29, 14, 5, 0, 7))


def route(back, homes):
    # Walk back through the latest available issue at each named predecessor.
    event = (homes[-1], CUTS[homes[-1]][1])
    for u in reversed(homes[:-1]):
        h, i = event
        while back.get((h, i), (None,))[0] != u:
            i -= 1
            assert i > 0
        event = back[h, i]
    assert event[1] > CUTS[homes[0]][1]


def trials():
    archive = Z["load"]("peer/books.json.gz", DIGEST)
    label = archive["label"]
    assert label == F["LONG"] == "4,1,1,0,0"
    panel = F["PRIOR"]["load"]("books.json.gz", F["PRIOR"]["DIGEST"])[label]
    roster = {int(k): v for k, v in panel["roster"].items()}
    start = archive["start"]
    assert (
        start
        == Z["load"](
            "gateway_prefix.json.gz",
            "f55636e5dae5a9c1e484e27cc1f25e041381d1658ec7cd4703c91b793488bdd9",
        )[label]
    )
    common = {}
    for q, (row, grants) in enumerate(
        zip(archive["rows"], ((9, 9, 0), (20, 9, 33, 0)), strict=True)
    ):
        shots = []
        for u, (grant, word) in zip(grants, row["shots"], strict=True):
            cut = sum(len(page.get(str(u), "")) // 2 for page in [start, *shots])
            assert grant == [u, cut, 1]
            F["R"]["route"](u, word, roster, panel["sink"])
            shots.append(word)
        books = C["joined"](start, shots)
        gaps, back, counts = C["past"](books, roster, panel["sink"])
        sign = 1 - 2 * q
        assert (sign, 101, 60) in gaps and (-sign, 101, 60) not in gaps
        route(back, PATHS[q])
        marks = {}
        for h, (tick, cut, suffix) in CUTS.items():
            key = str(h)
            assert sum(counts[h][tick]) == cut
            assert books[h][:cut] == bytes.fromhex(start[key]) + bytes(map(int, suffix))
            plain = row["ordinary"][key]
            peer = row["registered"][key]
            assert plain[0] == peer[0] and plain[0]["kind"] == "opening"
            for kind, data in (
                ("ordinary", plain[: cut + 1]),
                ("registered", peer[:cut]),
            ):
                assert common.setdefault((h, kind), data) == data
            assert set(peer[cut]) - set(plain[cut]) == {"latestForeignCredit"}
            marks[h] = []
            for i, (op, e, p) in enumerate(
                zip(books[h], plain[1:], peer[1:], strict=True), 1
            ):
                assert e == {
                    k: v
                    for k, v in p.items()
                    if k not in ("latestForeignCredit", "peerFirstGateway")
                }
                assert e["kind"] == ("credit" if op >= 3 else "debit")
                v = roster[h][op >= 3][op % 3]
                assert e["gateway"] == (0, 1, 7)[roster[h][0].index(v)]
                if op >= 3:
                    k = len(marks[h]) + 1
                    reported = p["latestForeignCredit"]
                    s = 1 if h == 18 else -1
                    a, b = (reported, k) if h == 18 else (k, reported)
                    assert (
                        ((s, a, b) in gaps)
                        if reported
                        else not any(
                            t == s and (y if h == 18 else x) == k for t, x, y in gaps
                        )
                    )
                    marks[h].append(reported)
                assert (e["version"], e["previous"], e["clock"]["credit"]) == (
                    i,
                    i - 1,
                    len(marks[h]),
                )
        assert (marks[7][100], marks[18][59]) == ((58, 101), (60, 99))[q]
        yield grants, books, gaps, back, counts, marks


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for gs, _, _, _, _, m in trials():
        print(gs, "reports at X101 and Y60", m[7][100], m[18][59])
