"""Settle the reading from paid door order, with neither marker bits nor a stage clock."""

from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
J = run_path(str(HERE.parent / "read.py"))
load = J["load"]


def local(tape, h, chart):
    directions = []
    for word in tape:
        p = word % 8
        table = chart[str(h)]["doors" if p < 3 else "incoming"]
        directions.append(("out" if p < 3 else "in", table[p if p < 3 else p - 3]))
    return directions


def meter(tape, writer, hub, roster):
    own = local(tape, writer, roster)
    hits = [k for k, (direction, _) in enumerate(own) if direction == "in"]
    assert hits[:2] in ([0, 1], [0, 2])
    assert all(own[k] == ("in", hub) and tape[k] >> 3 == 0 for k in hits[:2])
    if hits[1] == 2:
        assert own[1][0] == "out"
    return int(hits[1] == 1)


def pickup(payments, r, decisions):
    books = J["tapes"]([payments])
    R = r["roster"]
    J["paired"](books, R)
    assert r["z"] not in books
    for u, h, v, bit in zip(
        r["writers"], r["hubs"], r["witness"], decisions, strict=True
    ):
        wanted = 1 + bit
        for site, other in ((u, h), (h, v)):
            assert local(books[site], site, R).count(("out", other)) == wanted
        for site, prev in ((h, u), (v, h)):
            log = local(books[site], site, R)
            first = next(i for i, (d, _) in enumerate(log) if d == "out")
            assert log[:first].count(("in", prev)) == wanted
    return sum(op % 8 < 3 for t in books.values() for op in t)


def main():
    data = load(HERE / "books.json.gz")
    original = load(J["PHASE"] / "books.json.gz")
    fixed = load(J["GUIDE"] / "books.json.gz")
    dates = load(J["PHASE"] / "dates.json.gz")
    src, _, panels, held = J["source"]["source_books"]()
    for width, r in data.items():
        R = r["roster"]
        z = r["z"]
        signatures = {}
        costs = []
        ends = []
        assert len(set([*r["path"], r["ack"]])) == 10
        assert len(set(r["hubs"] + r["writers"])) == 4
        assert set(r["hubs"] + r["writers"]).isdisjoint([*r["path"], r["ack"]])
        for key in J["KEYS"]:
            s, x = key.split("/")
            bits = tuple(map(int, s))
            old = original[width]["shots"][key]["frames"]
            for mode, order in (("early", "psx"), ("between", "spx"), ("late", "sxp")):
                trial = r["cases"][key][mode]
                control = dates[width]["tests"][key]["ordinary"]
                if mode == "late":
                    assert (
                        trial["s"] == src["cases"][s]["pre"]
                        and [trial["x"], trial["p"], *trial["through"]] == old
                    )
                stages = [trial[ch] for ch in order] + trial["through"]
                book = J["tapes"]([*stages, trial["report"]])
                signatures[mode, key] = book
                reader = J["CHANNEL"]["Reader"](
                    panels[width]["settings"]["both"]["marks"], R
                )
                for stage in stages:
                    reader.follow(stage)
                assert reader.credit[z] == 9
                for n, (h, writer, stamp) in enumerate(control["meters"]):
                    assert (
                        reader.snapshot(h)[1][n // 3] == [writer, stamp] and stamp == 3
                    )
                assert trial["report"] == control["words"]
                reader.follow(trial["report"])
                assert reader.credit[z] == 17
                # Positively matched donor jobs, without assigning a stage label to the actual detector.
                jobs = J["tapes"]([trial["p"]])
                J["paired"](jobs, R)
                for h, writer in zip(r["hubs"], r["writers"], strict=True):
                    witness = local(jobs.get(writer, b""), writer, R)
                    if mode == "late":
                        assert ("in", h) not in witness
                    else:
                        assert (
                            witness.count(("in", h)) == 1
                            and local(jobs[h], h, R).count(("out", writer)) == 1
                        )
                decisions = tuple(
                    meter(book[h], h, u, R)
                    for h, u in zip(r["writers"], r["hubs"], strict=True)
                )
                assert decisions == ((0, 0) if mode == "late" else bits)
                for guide, columns in trial["surveys"].items():
                    assert (
                        columns
                        == fixed[width]["cases"][key]["settings"][guide]["book"][
                            "columns"
                        ]["96"]
                    )
                assert set(trial["surveys"]) == {"late", "left", "right"}
                expected = (
                    {"ordinary", "reverse", "invert"}
                    if mode == "between"
                    else {"ordinary"}
                )
                assert set(trial["requests"]) == expected
                for role, shot in trial["requests"].items():
                    n = pickup(shot["first"], r, decisions)
                    answer = (
                        (1 - decisions[0], decisions[1])
                        if role == "invert"
                        else decisions
                    )
                    incoming, count = J["report"](r, shot["pooled"], answer, R)
                    costs.append(n + count)
                    ends.append(17 + len(incoming))
        writers = r["writers"]
        for mode in ("early", "between", "late"):
            books = [signatures[mode, key] for key in J["KEYS"]]
            allsites = set().union(*books)
            assert len(allsites) == (101 if width == "3" else 130)
            for h in allsites:
                rows = [m.get(h, b"") for m in books]
                actual = tuple(rows.index(x) for x in rows)
                patterns = (
                    {writers[0]: (0, 0, 2, 2), writers[1]: (0, 1, 0, 1)}
                    if mode != "late"
                    else {}
                )
                assert actual == patterns.get(h, (0, 0, 0, 0))
        assert all(
            signatures["early", k] == signatures["between", k] for k in J["KEYS"]
        )
        assert set(ends) == {20, 21, 22} and len(costs) == 20
        print(
            f"Collar {width}: two distinguishing writers, all four dates preserved, 180 survey purchases match; 20 pooled reports cost {min(costs)}–{max(costs)} actual payments and closed on Z[20–22]."
        )
    wide = J["natural"]("5", (src, panels, held))
    assert wide["early 49-72"] == (2, 3, 1, 3) and wide["ordinary 49-72"] == (
        1,
        2,
        3,
        2,
    )
    print(
        "Both previously held four-cell laws remain recoverable from the paid two-writer report."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
