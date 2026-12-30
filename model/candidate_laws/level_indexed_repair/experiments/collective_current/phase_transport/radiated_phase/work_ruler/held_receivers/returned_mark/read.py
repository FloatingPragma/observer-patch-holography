"""Pair each directed exchange, then read the two observers' delivered credit marks."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
CALLER, TURN = 63156, 63159


def directions(raw, chart, site):
    doors = chart[str(site)]
    word = bytes.fromhex(raw[str(site)])
    assert max(word, default=0) < 6
    return [doors[x] if x < 3 else -sorted(doors)[x - 3] for x in word]


def nth(word, value, n):
    return [i for i, x in enumerate(word) if x == value][n - 1]


def credit(word, page):
    return sum(x < 0 for x in word[: page + 1])


def exchange(record, chart, n):
    books = record["books"]
    caller, turn = (directions(books, chart, u) for u in (CALLER, TURN))
    send, hear = nth(caller, TURN, n), nth(turn, -CALLER, n)
    reply, back = nth(turn, CALLER, n), nth(caller, -TURN, n)
    fc, ft = record["front"][str(CALLER)], record["front"][str(TURN)]
    assert len(fc) == credit(caller, len(caller) - 1) and len(ft) == credit(
        turn, len(turn) - 1
    )
    assert ft[credit(turn, hear) - 1] == credit(caller, send)
    assert fc[credit(caller, back) - 1] == credit(turn, reply)
    i = hear
    while i and turn[i - 1] < 0:
        i -= 1
    j = hear + 1
    while j < len(turn) and turn[j] < 0:
        j += 1
    intake = sorted(-x for x in turn[i:j])
    assert len(intake) == len(set(intake)) and CALLER in intake and j < len(turn)
    return dict(
        callPage=send + 1,
        returnPage=back + 1,
        hearPage=hear + 1,
        replyPage=reply + 1,
        call=credit(caller, send),
        back=credit(caller, back),
        atTurn=credit(turn, hear),
        received=fc[credit(caller, back) - 1],
        outward=ft[credit(turn, hear) - 1],
        intake=intake,
        fire=reply == hear + 1,
        span=credit(caller, back) - credit(caller, send),
    )


def audit():
    raw = BASE["load"](HERE / "books.json.gz")
    earlier = BASE["load"](HERE.parent / "marks.json.gz")["science"]
    launch = BASE["load"](BASE["PULSE"]["HERE"] / "wider.json.gz")
    assert tuple(raw["buyers"]) == BASE["BUYERS"] and raw["doors"] == earlier["doors"]
    assert set(raw["trials"]) == {"56/0", "60/0", "60/1"}
    scored = {}
    for design, panel in raw["trials"].items():
        assert set(panel) == BASE["ARMS"]
        results = {}
        delay = int(design.split("/")[1])
        for arm, run in panel.items():
            declared, ordinary = run["designated"], run["ordinary"]
            assert all(declared[k] == v for k, v in ordinary.items())
            previous = launch[f"202/44/0/{delay}"][arm]
            assert declared["paid"] == previous["early"]
            cut = previous["cut"]["65180"]
            assert declared["sourcePrefix"] == previous["books"]["65180"][: 2 * cut]
            if design == "56/0":
                assert ordinary["books"] == earlier["science"][arm]["books"]
            BASE["check_pairs"](raw["doors"], declared["books"])
            x = BASE["decode"](declared["books"], TURN)
            pulse = BASE["PULSE"]["readings"](x)
            result = [exchange(declared, raw["doors"], n) for n in (7, 8, 9)]
            for n, e in enumerate(result, 7):
                assert pulse[n - 1] == len(e["intake"]) - 2
            bright = arm in ("both", "swapped")
            at = 8 + delay
            selected = result[at - 7]
            # The outgoing mark is exactly the caller's credit. Both observers
            # read the same other-reader credit on the signed return.
            assert result[0]["received"] == 20 and result[0]["fire"]
            assert selected["call"] == selected["outward"] == 21 + 3 * delay
            assert selected["back"] == 22 + 3 * delay
            assert (
                declared["front"][str(CALLER)][selected["back"] - 2] == 20 + 3 * delay
            )
            assert selected["callPage"] == 44 + 6 * delay
            assert selected["returnPage"] == selected["callPage"] + 1
            assert selected["hearPage"] == 44 + 6 * delay + bright
            assert selected["replyPage"] == selected["hearPage"] + 1
            assert selected["fire"] and selected["span"] == 1
            assert selected["received"] == selected["atTurn"] == 23 + 3 * delay + bright
            assert selected["intake"] == (
                [63152, 63154, CALLER] if bright else [63154, CALLER]
            )
            if delay:
                assert result[1]["received"] == 23 and result[1]["fire"]
            elif bright:
                assert (result[2]["returnPage"], result[2]["callPage"]) == (47, 51)
                assert not result[2]["fire"]
            results[arm] = result
        assert (
            panel["both"]["designated"]["books"]
            == panel["swapped"]["designated"]["books"]
        )
        assert results["both"] == results["swapped"]
        assert results["blank"] == results["left"] == results["right"]
        a, b = (panel[s]["designated"] for s in ("both", "blank"))
        f1, f2 = (z["front"][str(CALLER)] for z in (a, b))
        w1, w2 = (bytes.fromhex(z["books"][str(CALLER)]) for z in (a, b))
        assert (
            next(j for j, (x, y) in enumerate(zip(f1, f2), 1) if x != y)
            == 22 + 3 * delay
        )
        assert (
            next(j for j, (x, y) in enumerate(zip(w1, w2), 1) if x != y)
            == 47 + 6 * delay
        )
        scored[design] = results
    return scored


if __name__ == "__main__":
    assert __debug__
    for key, panel in audit().items():
        for arm in ("both", "blank"):
            print(
                key,
                arm,
                [
                    (
                        r["received"],
                        r["span"] if r["fire"] else "not a turn",
                        len(r["intake"]) - 2,
                    )
                    for r in panel[arm]
                ],
            )
