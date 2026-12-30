"""Separate a return to the launcher from a return funded by the original target."""

from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "read.py"))
RELAY = run_path(str(HERE.parent / "echo_clocks/read.py"))
load = BASE["load"]


def full_book(trial):
    pages = dict(trial["pilot"])
    for u, tail in trial["clearance"].items():
        pages[u] = pages.get(u, "") + tail
    return pages


def identify(trial, original):
    """Neither the trigger nor the later echoes enter the funding inference."""
    charts = trial["charts"]
    donors = [u for u, _ in trial["admissions"]]
    donor = donors[1]
    assert donor in (1996, 1999)
    assert trial["admissions"] == [[2027, 1], [donor, 0]]
    assert trial["funding"] == {"2027": 1, str(donor): 1 + int(donor == 1996)}
    facts = dict(original, donors=donors, granted=trial["admissions"],
                 near={u: c["doors"] for u, c in charts.items()},
                 priority={u: c["incoming"] for u, c in charts.items()},
                 pages=full_book(trial))
    events, choices = BASE["FLIGHT"]["histories"](facts, "hit", "long")
    routes = set()
    for assignment in choices:
        assert assignment["outer"][:len(original["outer"])] == original["outer"]
        target, driver = assignment["target"], assignment["driver"]
        assert target[:4] == [2027, 2004, 2011, 1994]
        if driver == [1996, 1619]:
            assert target[4:] == [2037] and assignment["outer"][-1] == 2042
            routes.add("neither")
            continue
        lead = [1999, 1994] if donor == 1999 else [1996, 1999, 1994]
        assert driver[:len(lead)] == lead
        back = [2011, 2004, 2027, 2042]
        outgoing = target[4:], driver[len(lead):]
        assert outgoing in (([2037], back), (back, [2037]))
        routes.add("driver" if target[-1] == 2037 else "target")
    assert len(routes) == len(choices) and routes
    return events, routes


def check():
    controls = load(RELAY["HERE"] / "books.json.gz")
    data = load(HERE / "echoes.json.gz")
    flight = load(BASE["ROUND"] / "books.json.gz")
    direct = load(HERE / "books.json.gz")
    expected = {"early": {"target"}, "together": {"target", "driver"}, "late": {"driver"}}
    assert set(data) == {f"{m}/{p}/{s}" for m in ("through", "divert", "hit") for p in (0, 1)
                         for s in (("early",) if m == "divert" else expected)}
    report = {}
    for key, trial in data.items():
        mode, priority, when = key.split("/")
        control = controls[f"{mode}/{priority}"]
        original = f"0/3/hit/long/{priority}"
        events, routes = identify(trial, flight[original])
        diverted = mode == "divert"
        assert routes == ({"neither"} if diverted else expected[when])
        if mode == "hit":
            assert full_book(trial) == direct[original][when]["pages"]
        if not diverted:
            assert BASE["local_case"](flight[original]["path"], 1999, 2037, events[1994]) == when
        assert BASE["changed"](trial["pilot"], control["pilot"]) == (
            set() if when == "early" else {1994}
        )
        for field in ("admissions", "funding", "charts", "clearance", "echoes"):
            assert trial[field] == control[field]
        if mode != "hit":
            assert trial["bids"] == control["bids"]
        assert trial["bids"]["closed"] == controls[f"through/{priority}"]["bids"]["closed"]
        charts = {u: [c["doors"], c["incoming"]] for u, c in trial["charts"].items()}
        for u in (2037, 2042):
            bid, = trial["bids"]["closed"][str(u)]
            assert RELAY["ASSAY"](bid, u, charts) == 3
        forward, _ = RELAY["echo"](trial, 2004)
        reverse, _ = RELAY["echo"](trial, 2027)
        first = 2 if diverted else 1
        assert forward == [first, 3 if priority == "1" else first]
        if not diverted:
            assert reverse == [3, 3]
        report[key] = sorted(routes), forward, reverse
    return report


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions")
    for name, result in sorted(check().items()):
        print(name, *result)
