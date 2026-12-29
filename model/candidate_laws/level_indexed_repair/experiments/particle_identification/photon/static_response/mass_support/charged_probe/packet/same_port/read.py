"""Decode science, calibration and challenge from both ends of every paid contact."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "read.py"))
TAGS = run_path(str(HERE.parent / "tagged_hit" / "read.py"))
load, payment = OLD["load"], OLD["payment"]
plain, bilateral, words = (TAGS[k] for k in ("plain", "bilateral", "words"))
INK = {"plain": (0, 0), "marked": (1, 2), "swapped": (2, 1)}


def bids(raw, chart):
    cleared = {}
    for h, attempts in raw.items():
        for status, book in attempts:
            assert status in (0, 8) and bool(book) == (status == 0)
            bilateral(book, chart)
        cleared[h] = [[status, plain(book)] for status, book in attempts]
    return OLD["panel"](cleared, chart)


def check():
    data = load(HERE / "books.json.gz")
    old = load(HERE.parent / "books.json.gz")
    calibration = OLD["OLD"]["CHARGE"]
    q, off = run_path(str(calibration / "read.py"))["calibrate"](
        load(calibration / "books.json.gz")
    )
    sites = data["sites"]
    assert sites == old["sites"] and len(data["rows"]) == 60
    a, x, y, plus, relay, back, rim = sites[:7]
    far = sites[12]
    assert [q.get(u, 0) for u in (a, x, y, plus, rim)] == [0, 2, 0, 1, 2]
    names = {"plus": plus, "minus": rim, "payer": a, "local": x, "off": None}
    for priority in (0, 1):
        chart = data["charts"][str(priority)]
        for h in map(str, sites):
            outward, inward = old["chart"][h]
            assert chart[h] == [outward, inward[::-1] if priority else inward]
        local = {}
        for guide in ("direct", "used"):
            for ink, (pm, rm) in INK.items():
                for kind, source in names.items():
                    row = data["rows"][f"{priority}/{guide}/{ink}/{kind}"]
                    unused = guide == "direct"
                    assert row["launch"] == ([] if source is None else [source])
                    assert row["grants"] == ([a, rim] if unused else [rim, rim])
                    assert row["prep"] == ([] if unused else [[0, row["prep"][0][1]]])
                    if not unused:
                        assert payment(row["prep"][0][1], chart) == (rim, a, 2 + 8 * rm)
                    ref = bids(row["quiet"], chart)
                    assert ref[0] == {u: int(u in sites[:12]) for u in sites}
                    base = data["rows"][f"{priority}/direct/plain/off"]
                    baseline = bids(base["quiet"], chart)
                    assert {u for u in sites if ref[1][u] != baseline[1][u]} == (
                        set() if unused else {rim}
                    )
                    assert ref[1][rim] == (2 if unused else 0)
                    whole = row["complete"]
                    bilateral(whole, chart)
                    route = (
                        []
                        if source is None
                        else OLD["route"](plain(whole), source, chart)
                    )
                    if source is None:
                        assert whole == {}
                    through = kind in ("plus", "payer") or (kind == "minus" and unused)
                    expected = {
                        "plus": [plus, relay, back, a, x, y, x],
                        "minus": [rim, a, x, y, x] if unused else [rim, far],
                        "payer": [a, x, y, x],
                        "local": [x, y, x],
                        "off": [],
                    }[kind]
                    assert route[: len(expected)] == expected
                    shadow = data["rows"][f"{priority}/{guide}/plain/{kind}"]
                    assert plain(whole) == shadow["complete"]
                    count = len(expected) if through else max(1, len(route))
                    assert len(row["cuts"]) == count
                    signature = []
                    for j, cut in enumerate(row["cuts"]):
                        book, clock = cut["book"], cut["clock"]
                        bilateral(book, chart)
                        assert plain(book) == shadow["cuts"][j]["book"]
                        here = route[j] if route else None
                        if route:
                            assert (
                                OLD["route"](plain(book), source, chart)
                                == route[: j + 1]
                            )
                        else:
                            assert not book
                        assert clock == [
                            sum(not issue for issue, _, _ in words(book, u, chart))
                            for u in (x, y)
                        ]
                        view = bids(cut["offers"], chart)
                        work, sign, _ = OLD["difference"](view, ref, q, off)
                        assert work == ({} if here is None else {here: 1})
                        assert sum(sign.values()) % 3 == q.get(source, 0)
                        if through and j >= len(expected) - 3:
                            k = j - (len(expected) - 3)
                            assert clock == ([1, 0], [1, 1], [2, 1])[k]
                            local_sign = {u: sign[u] for u in (x, y) if u in sign}
                            assert local_sign == ({x: 2}, {x: 2}, {x: 1, y: 1})[k]
                            common = {
                                str(u): plain({str(u): book[str(u)]})[str(u)]
                                for u in (x, y)
                                if str(u) in book
                            }
                            signature.append(
                                (
                                    clock,
                                    common,
                                    tuple((view[0][u], view[1][u]) for u in (x, y)),
                                )
                            )
                            if k == 0:
                                carrier_mark = {"plus": pm, "minus": rm, "payer": 0}[
                                    kind
                                ]
                                if not unused:
                                    carrier_mark |= rm
                                assert words(book, x, chart) == [
                                    (False, a, carrier_mark)
                                ]
                                expected_residue = {
                                    "plus": {plus: 1, relay: 1, back: 2, a: 1, x: 2},
                                    "minus": {rim: 2, a: 1, x: 2},
                                    "payer": {a: 1, x: 2},
                                }[kind]
                                assert sign == expected_residue
                        if kind == "local" and j <= 2:
                            assert here == (x, y, x)[j]
                            local_sign = {u: sign[u] for u in (x, y) if u in sign}
                            assert local_sign == ({x: 2}, {x: 2}, {x: 1, y: 1})[j]
                            local_view = tuple((view[0][u], view[1][u]) for u in (x, y))
                            assert local_view == local[priority, guide, ink][j][2]
                        if "inquiry" not in cut:
                            assert clock[0] != 2
                            continue
                        probe = cut["inquiry"]
                        assert through and clock == [2, 1]
                        returns = unused and kind != "minus"
                        effects = [
                            (a, rim),
                            (rim, a if returns else far),
                            (a, back),
                            (a, x) if returns else None,
                        ]
                        for (status, response), link in zip(
                            probe["shots"], effects, strict=True
                        ):
                            bilateral(response, chart)
                            if link:
                                assert (
                                    status == 0 and payment(response, chart)[:2] == link
                                )
                            else:
                                assert status == 8 and not response
                        before_a = sum(
                            not issue for issue, _, _ in words(book, a, chart)
                        ) + int(not unused)
                        assert probe["middle"] == [before_a + int(returns), 2]
                        assert probe["closing"] == 2 + int(returns)
                    if through:
                        assert signature == local.setdefault(
                            (priority, guide, ink), signature
                        )
    print(
        "60 preparations. Opposite donors reach X through the same port; every local unmarked bid at X and Y agrees on the three cuts."
    )
    print(
        "The return inquiry reaches X[3] only with a ready return at the rim. A matched guide prepayment removes it for the same positive source; a neutral launch can produce it."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
