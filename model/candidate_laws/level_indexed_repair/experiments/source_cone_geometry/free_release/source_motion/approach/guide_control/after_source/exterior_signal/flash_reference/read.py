"""Score the original C receipt, the science receipt and independent fresh C arrivals."""

from bisect import bisect_left
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))
load, OPT = LAB["LOAD"], LAB["OPT"]
PATHS = {
    "first": "books.json.gz",
    "second": "second.json.gz",
    "held": "held_receiver/books.json.gz",
}
REGISTER = {
    "first": (788053, 788054, 0),
    "second": (788063, 788058, 1),
    "held": (788054, 788051, 1),
}


def path(prior, words, chart, start, ignored=()):
    _, tickets, _ = OPT["books"](prior, words, chart)
    route = OPT["ordinary"](start, tickets, ignored)
    assert set(ignored) | {u for u, v in route} == set(tickets)
    assert all(j[0] == u[0] and j[1] < u[1] for (_, j), (u, _) in zip(route, route[1:]))
    return route


def science(row, chart, rig, e):
    omit = {(p, i) for _, p, q, i, j in row["retired"]} | {
        (p, i) for p, q, i, j in row["request"]
    }
    _, tickets, _ = OPT["books"](row["prior"], row["words"], chart)
    for p, q, i, j in [v[1:] for v in row["retired"]] + row["request"]:
        assert tickets[p, i] == (q, j)
    omit.update(u for u in tickets if u[0] == rig["payer"])
    return path(row["prior"], row["words"], chart, e, omit)


def arriving(route, v, chart):
    visits = [(u, j) for u, j in route if j[0] == v]
    if not visits:
        return None
    assert len(visits) == 1
    u, j = visits[0]
    return chart[str(v)]["incoming"].index(u[0]), j[1]


def score(label, w, base, archive, train, extended):
    rig = base["trials"]["ring"]
    chart = {}
    for panel in (base, archive, train, extended):
        if panel:
            for h, landmark in panel["roster"].items():
                assert chart.setdefault(h, landmark) == landmark
    v = rig["receiver"]
    c = base["ring"][0]
    vshort, peer, registered = REGISTER[label]
    assert v % 10**6 == vshort and c % 10**6 == 788037
    assert chart[str(v)]["incoming"][registered] % 10**6 == peer
    common_prefix = None
    results = {}
    for key, spec in archive["series"].items():
        arm, e, launch = key.split("/")
        science_book = rig["trials"][arm]["books"][f"{e}/{launch}"]
        e = int(e)
        launch = int(launch)
        assert (spec["c"], spec["v"]) == (c, v)
        flash = path(spec["drive_prior"], spec["drive"], chart, c)
        stored = arriving(flash, v, chart)
        if arm in ("on", "drop", "refill", "silent"):
            assert [c] + [j[0] for _, j in flash] == base["ring"]
            assert stored[0] == registered
            prefix = spec["drive_prior"][str(v)]
            assert science_book["prior"][str(v)] == prefix + spec["drive"][str(v)]
        else:
            assert not flash and stored is None
            prefix = science_book["prior"][str(v)]
        if common_prefix is None:
            common_prefix = prefix
        assert prefix == common_prefix
        observed = science(science_book, chart, rig, e)
        seen = arriving(observed, v, chart)
        marks = sorted(
            j
            for typ, p, q, i, j in science_book["retired"]
            if typ == "motor relay" and p == rig["relay"] and q == v
        )
        assert len(marks) == 29 and science_book["request"][0][0] == v
        request = science_book["request"][0][2]
        assert bisect_left(marks, request) == launch
        if stored:
            assert stored[1] < marks[0] < request
        if seen:
            assert request < seen[1] <= len(spec["terminal_v"]) // 2 and seen[0] in (
                0,
                1,
            )
            assert seen[0] == (registered if not flash else 1 - registered)
        elif arm == "silent":
            assert not observed
        else:
            assert observed[-1][1][0] == 109
        assert (
            spec["terminal_v"]
            == science_book["prior"][str(v)] + science_book["words"][str(v)]
        )
        stop = (spec["terminal_v"], len(spec["terminal_v"]) // 2)
        assert spec["threshold"] == len(science_book["closing_bids"][1]) - 1
        previous = {}
        for k, job in enumerate(spec["jobs"]):
            for s, book in job["prior"].items():
                if s in previous:
                    assert previous[s] == book
            turn = path(job["prior"], job["words"], chart, c)
            assert len(turn) == 1 and turn[0][1][0] == job["caught"]
            assert job["caught"] != base["ring"][1]
            previous.update({s: job["prior"][s] + b for s, b in job["words"].items()})
        terminal = {}
        for name, t in spec["tests"].items():
            expected = {
                "withheld": 0,
                "threshold": spec["threshold"],
                "old_door": spec["threshold"],
                "one": 1,
            }[name]
            assert t["budget"] == expected
            if name == "old_door":
                for s, b in t["prior"].items():
                    if s in previous:
                        assert b == previous[s]
            assert (
                t["v_cut"] == stop[1]
            )  # neither collection nor local C commissioning visits V
            ticket = path(t["prior"], t["words"], chart, c)
            hearing = arriving(ticket, v, chart)
            assert t["seen"] == bool(hearing)
            assert bool(ticket) == (expected >= spec["threshold"]) and t[
                "after"
            ] == stop[1] + int(bool(hearing))
            if hearing:
                assert ticket[-1][1][0] == v and hearing[1] == t["after"]
            if name == "old_door":
                assert ticket[0][1][0] == base["ring"][1]
            if name == "one" and arm in ("on", "refill", "silent"):
                assert ticket[-1][1][0] == 25 and not hearing
            terminal[name] = hearing[0] if hearing else None
        seq = train["series"][key]
        assert seq["terminal_v"] == stop[0] and (seq["c"], seq["v"]) == (c, v)
        assert seq["sequence"][0]["words"] == spec["tests"]["one"]["words"]

        def follow(run):
            prefix = dict(run["prior"])
            for s, b in prefix.items():
                if s in science_book["words"]:
                    assert b == science_book["prior"][s] + science_book["words"][s]
            heard = []
            version = stop[1]
            for j, t in enumerate(run["sequence"], 1):
                ticket = path(prefix, t["words"], chart, c)
                assert bool(ticket) == (t["source"] == 1)
                click = arriving(ticket, v, chart)
                assert bool(click) == t["seen"]
                if click:
                    version += 1
                    assert click[1] == version and ticket[-1][1] == (v, version)
                    heard.append((j, click[0]))
                assert t["end"] == version
                for s, book in t["words"].items():
                    prefix[s] += book
            return heard

        assert len(seq["sequence"]) == 12
        heard = follow(seq)
        repeat = next((k for k, d in heard if d == registered), None)
        if extended:
            long = extended["series"][key]
            assert long["sequence"][:12] == seq["sequence"]
            long_heard = follow(long)
            (repeat,) = [j for j, d in long_heard if d == registered]
            assert repeat == len(long["sequence"]) <= 96
        results[arm, e % 10**6, launch] = (
            seen[0] if seen else None,
            terminal,
            heard,
            repeat,
        )
    return results


def main():
    cases = load(HERE / "references.json.gz")
    trains = load(HERE / "train.json.gz")
    more = load(HERE / "extended.json.gz")
    for label, archive in PATHS.items():
        base = load(HERE.parent / archive)
        both = []
        for w in ("14", "18"):
            ident = f"{label}/{w}"
            both.append(
                score(label, w, base[w], cases[ident], trains[ident], more.get(ident))
            )
        assert both[0] == both[1]
        results = both[0]
        if label == "held":
            assert results["quiet", 8, 7][1]["one"] == 0
            assert results["quiet", 97, 7][1]["one"] == 1
        if label in ("held", "second"):
            for e in (8, 15, 97) if label == "held" else (788045,):
                assert results["on", e, 7][1]["old_door"] == 2
        for (arm, e, launch), r in results.items():
            assert r == results[arm, e, 10 - launch]
            if arm == "on":
                assert r[1]["one"] is None
                assert r[3] == {"first": 5, "second": 16, "held": 4}[label]
            if arm == "on" and launch == 7:
                print(
                    label,
                    e,
                    "science port",
                    r[0],
                    "actual C arrivals in first twelve",
                    r[2],
                    "first original-port return",
                    r[3],
                )
    print(
        "Every registered original and repeated flash paired to its signed payer and receiver."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
