"""Read the X receipts and both outgoing labels without assigning either job to a donor."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
INKS = {"plain": (0, 0, 0), "red": (1, 2, 4), "swap": (4, 1, 2)}
MODES = (
    "first-A",
    "first-hit",
    "together",
    "early-exit",
    "local-hit",
    "seeded-local-hit",
    "local-carrier",
)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def plain(book):
    return {h: bytes(w % 8 for w in bytes.fromhex(v)).hex() for h, v in book.items()}


def words(book, station, chart):
    output = []
    for event in bytes.fromhex(book.get(str(station), "")):
        side = event % 8
        assert 0 <= side < 6
        output.append(
            (side < 3, chart[str(station)][int(side >= 3)][side % 3], event // 8)
        )
    return output


def bilateral(book, chart):
    sent, got = Counter(), Counter()
    for label in book:
        u = int(label)
        for issued, v, tag in words(book, u, chart):
            if issued:
                sent[u, v, tag] += 1
            else:
                got[v, u, tag] += 1
    assert sent == got


def merge(*books):
    return {
        h: "".join(b.get(h, "") for b in books) for h in set.union(*map(set, books))
    }


def check():
    data = load(HERE / "books.json.gz")
    parent = load(HERE.parent / "books.json.gz")
    sites = data["sites"]
    s, a, x, y, r = sites[5], sites[0], sites[1], sites[2], sites[7]
    old = parent["rows"]["5/2/both"]
    assert sites == parent["sites"] and len(data["rows"]) == 168
    for pr in (0, 1):
        chart = data["charts"][str(pr)]
        for h, (d, p) in chart.items():
            assert d == parent["chart"][h][0]
            assert p == (parent["chart"][h][1][::-1] if pr else parent["chart"][h][1])
        for guide in (0, 1):
            outlets = (y, r) if guide == 0 else (r, a)
            for side in ("ring", "rim"):
                h = y if side == "ring" else r

                def shot(mode, ink):
                    return data["rows"][f"{pr}/{guide}/{side}/{mode}/{ink}"]

                for ink, marks in INKS.items():
                    red = marks[0]
                    hit = marks[1 if side == "ring" else 2]
                    union = red | hit
                    for mode in MODES:
                        row = shot(mode, ink)
                        for k in ("prep", "approach", "intake", "out", "clear"):
                            bilateral(row[k], chart)
                            assert plain(row[k]) == shot(mode, "plain")[k]
                        local = mode in ("local-hit", "seeded-local-hit")
                        substitute = mode == "local-carrier"
                        early = mode == "early-exit"
                        credit = 1 if local or substitute else 2
                        assert row["clock"] == [credit, int(early)]
                        assert words(row["approach"], a, chart) == (
                            [] if substitute else [(False, s, red)]
                        )
                        at_x = words(row["intake"], x, chart)
                        src = (False, a, red)
                        strike = (False, h, hit)
                        if local:
                            expected = [src]
                        elif substitute:
                            expected = [strike]
                        elif early:
                            back = hit | red if h == outlets[0] else hit
                            expected = [src, (True, outlets[0], red), (False, h, back)]
                        elif mode == "first-A":
                            expected = [src, strike]
                        elif mode == "first-hit":
                            expected = [strike, src]
                        else:
                            expected = sorted(
                                [src, strike],
                                key=lambda t: chart[str(x)][1].index(t[1]),
                            )
                        assert at_x == expected
                        emitted = words(row["out"], x, chart)
                        tag = (
                            red if mode == "local-hit" else hit if substitute else union
                        )
                        assert emitted == [
                            (True, v, tag) for v in outlets[int(early) :]
                        ]
                        for v in outlets[int(early) :]:
                            assert (False, x, tag) in words(row["out"], v, chart)

                        def author(stage, v):
                            return row[stage][str(v)].get(str(union))

                        origin = (
                            [x, credit]
                            if not (substitute or mode == "local-hit" or not union)
                            else None
                        )
                        assert author("early_pages", x) == author("pages", x) == origin
                        if origin:
                            for v in outlets:
                                if early and v == outlets[0]:
                                    continue
                                # A recipient already carrying exactly one member of the pair
                                # may write its own page on meeting the second mark.
                                page = author("pages", v)
                                assert page == origin or (page and page[0] == v)
                        if not pr and not guide and mode == "first-A":
                            ref = old["impact"]
                            trial = ref["arms"][side]
                            assert plain(row["out"]) == trial["outputs"]
                            assert plain(row["clear"]) == merge(
                                ref["prefix"], trial["incident"], trial["complete"]
                            )
                    books = []
                    for mode in ("first-A", "first-hit", "together"):
                        rd = shot(mode, ink)
                        books.append(
                            {z: v for z, v in rd["clear"].items() if z != str(x)}
                        )
                        assert rd["pages"] == shot("first-A", ink)["pages"]
                    assert books[0] == books[1] == books[2]
    print("168 exposures. Both unassisted outputs carry both incident marks at X[2].")
    print(
        "Input order is recorded at X. All other fresh paid books through clearance are identical across the three order settings."
    )
    print(
        "A preseeded local substitute reproduces both labels with a different X[1] authorship."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
