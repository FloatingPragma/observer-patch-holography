"""Reconcile the relay, reflector, independent listener and anchor on each signed ticket."""

from collections import defaultdict
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PRIOR = run_path(str(HERE.parent / "read.py"))
ancestry = run_path(str(PRIOR["EXT"] / "stationary/exchange/read.py"))["end_ancestors"]


def combined(*stages):
    words = defaultdict(str)
    for stage in stages:
        for site, tape in stage.items():
            words[site] += tape
    return dict(words)


def inspect(cut, meta, prefix, coupon, shot, chart, sources):
    opening = meta["opening"]
    blocks = [prefix] + shot["parts"]
    meters = opening
    for block, expected in zip(blocks, shot["meters"]):
        local, _, _ = PRIOR["ordered"](block, chart)
        for name, (before_credit, before_debit) in meters.items():
            h = int(name)
            raw = local.get(h, [])
            assert expected[name] == [
                before_credit + sum(e[1] == h for e in raw),
                before_debit + sum(e[0] == h for e in raw),
            ]
        meters = expected
    # Only the paid history to the returned echo is used to bound the relay wait.
    local, _, marks = PRIOR["ordered"](combined(*blocks[:3]), chart)
    ancestors = ancestry(local)

    def date(h, t):
        return opening[str(h)][0] + sum(
            v[1] == h for v in local[h][: local[h].index(t) + 1]
        )

    def first(payer, receiver, flag):
        return next(
            e for e in local[receiver] if e[:2] == (payer, receiver) and marks[e] & flag
        )

    depart = (27, 20, 1)
    assert not marks[depart] & 24
    assert depart in local[20][:coupon]
    assert not any(e[0] == 20 for e in local[20][local[20].index(depart) : coupon])
    forward = first(20, 23, 8)
    reflected = first(23, 20, 16)
    returned = first(20, 27, 16)
    assert local[20].index(forward) >= coupon and marks[forward] & 24 == 8
    assert marks[reflected] & 24 == marks[returned] & 24 == 24
    chain = [
        (27, depart),
        (20, depart),
        (20, forward),
        (23, forward),
        (23, reflected),
        (20, reflected),
        (20, returned),
        (27, returned),
    ]
    assert all(a in ancestors[b] for a, b in zip(chain, chain[1:]))
    assert not any(t[0] == 23 for t in local[23][: local[23].index(forward)])
    assert shot["meters"][2][str(sources[1])][0] == opening[str(sources[1])][0] == 0
    # On the stocked B arm the last unit at B is retained by an ordinary payer.
    target_entries = local[23][
        local[23].index(forward) + 1 : local[23].index(reflected)
    ]
    all_books, _, _ = PRIOR["ordered"](combined(*blocks[:4]), chart)
    encounter = (23, 16, 1)
    ack = (16, 23, 1)
    assert all_books[16].index(encounter) < all_books[16].index(ack)
    got_ack = all_books[23].index(ack) < all_books[23].index(reflected)
    assert got_ack == (ack in target_entries)
    enclosing = [
        t
        for t in local[27]
        if t[1] == 27
        and (20, depart) in ancestors[27, t]
        and (27, t) in ancestors[20, forward]
    ]
    receipts = [
        t
        for t in local[27][local[27].index(depart) + 1 : local[27].index(returned)]
        if t[1] == 27
    ]
    # The complete mechanical dose is identical when all laboratories clear.
    cleared, _, _ = PRIOR["ordered"](combined(*blocks), chart)
    totals = {
        h: (sum(t[1] == h for t in words), tuple(sorted(t for t in words if t[0] == h)))
        for h, words in cleared.items()
    }
    return dict(
        anchor=(date(27, depart), date(27, returned)),
        relay=tuple(date(20, t) for t in (depart, forward, reflected, returned)),
        target=(date(23, forward), date(23, reflected)),
        dwell=target_entries,
        enclosure=enclosing,
        extra=receipts,
        target_ticket=reflected,
        return_ticket=returned,
        ack=got_ack,
        totals=totals,
    )


def main():
    data = PRIOR["load"](HERE / "books.json.gz")
    old = PRIOR["load"](HERE.parent / "books.json.gz")
    for cut, meta in data["rows"].items():
        c = int(cut)
        assert c in (0, 2)
        shot = old["rows"]["B3/0/23"][c]
        assert len(shot["quote"]) == 1
        registered = shot["shots"]["27/6/2/0/parked/coupon"]
        assert registered["coupon"] == meta["coupon"]
        assert all(
            registered["words"][h].startswith(w) for h, w in meta["prefix"].items()
        )
        template = None
        for key, s in meta["arms"].items():
            choice, when = key.split("/")
            choice = int(choice)
            out = inspect(
                c,
                meta,
                meta["prefix"],
                meta["coupon"],
                s,
                data["roster"],
                data["sources"],
            )
            if template is None:
                template = out["totals"]
            assert out["totals"] == template and out["ack"] == (when == "before")
            assert out["anchor"] == (2, 3 if c == 0 else 6)
            assert out["relay"] == (
                (2, 2, 2 + choice, 2 + choice)
                if c == 0
                else (3, 5, 5 + choice, 5 + choice)
            )
            assert out["target"] == (2 + (c == 2), 2 + (c == 2) + (when == "before"))
            assert out["target_ticket"] == (23, 20, choice)
            assert out["return_ticket"] == (20, 27, 1 if c == 0 else 2)
            assert sum(t[0] == 23 for t in out["dwell"]) == (choice - 1) * 3 + (
                2 if c == 2 else 0
            )
            assert (
                out["enclosure"]
                == out["extra"]
                == ([] if c == 0 else [(20, 27, 1), (30, 27, 1), (10, 27, 2)])
            )
        for key, call in meta["relay"].items():
            out = inspect(
                c,
                meta,
                call["prefix"],
                call["coupon"],
                call["shot"],
                data["roster"],
                data["sources"],
            )
            assert out["totals"] == template and not out["enclosure"]
            assert out["anchor"] == (
                2,
                3 if c == 0 else {"funded": 5, "express": 4}[key],
            )
            assert out["relay"] == ((2, 2, 3, 3) if c == 0 else (3, 3, 4, 4))
            assert out["extra"] == (
                []
                if c == 0
                else [(20, 27, 1)] + ([(30, 27, 1)] if key == "funded" else [])
            )
            if key == "express" and c == 2:
                local, _, marks = PRIOR["ordered"](call["prefix"], data["roster"])
                relay = local[20]
                assert (
                    relay.index((27, 20, 1))
                    < relay.index((20, 27, 1))
                    < relay.index((20, 23, 1))
                )
                assert marks[20, 27, 1] & 24 == 8
        print(
            "Release cut" if c == 0 else "Return cut",
            "27 dates 2→3 on every programme."
            if c == 0
            else "27 dates 2→6, 2→5, 2→4 across original, early-funded and priority relay; the three original extra receipts lie inside 20’s outbound wait.",
        )
    print(
        "An extra target turn adds one selected receipt at relay 20. A timely acknowledgement from 16 adds one receipt at 23 while 27 retains its original total."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
