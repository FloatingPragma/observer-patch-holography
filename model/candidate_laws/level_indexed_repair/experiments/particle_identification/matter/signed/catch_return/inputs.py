"""Separate the number of funded sites from a single optical catch."""

from dataclasses import replace
import json
from pathlib import Path
from runpy import run_path
import sys


HERE = Path(__file__).resolve().parent
chart = run_path(str(HERE / "size_chart.py"))
work, links = chart["work"], chart["links"]
FILE = HERE / "input_words.json"


def witnesses(sense):
    path, ref = work["check"](sense)
    marks = {}
    front = {path[0]: links(202, path[0]).index(path[1])}
    for u, v in zip(path[:-6], path[1:-5], strict=True):
        near = links(202, u)
        drains = [k for k, w in enumerate(near) if chart["geom"]["drains"](202, w)]
        if not drains:
            continue
        lead = near.index(v)
        assert len(drains) == 1 and lead != drains[0]
        marks[u] = lead
        if drains[0] == (lead + 1) % 3:
            front[u] = lead
    assert (len(marks), len(front)) == (39, 21)
    assert 1940 not in marks and next(iter(front)) == 1940
    panel = {1940, *marks}
    contacts = {v for u in panel for v in links(202, u)}
    assert len(contacts) == 3 * len(panel) and panel.isdisjoint(contacts)
    assert (panel | contacts).isdisjoint(map(int, ref["roster"]))
    return path, ref, marks, front


def launches(sites):
    sites = tuple(sites)
    yield ()
    for u in sites:
        yield (u,)
    for u in sites[1:]:
        yield (sites[0], u)
    yield sites
    yield sites[1:]
    yield sites[::2]
    yield sites[1::2]


def decode(front, issues):
    """Use only the funded test issues relative to the original guide."""
    if len(issues) != len(front) or any(k not in (0, 1, 2) for k in issues):
        raise ValueError("Missing or invalid door")
    chosen = []
    for (u, start), now in zip(front.items(), issues, strict=True):
        advance = (now - start) % 3
        if advance == (2 if chosen else 1):
            chosen.append(u)
        elif advance != int(bool(chosen)):
            raise ValueError("Outside the allowed launch family")
    return tuple(chosen)


def predictions(path, marks, selected):
    pulse = path[path.index(selected[0]):] if selected else []
    books = work["starts"]["bilateral"](pulse)
    for u in selected[1:]:
        books[u] += bytes([(marks[u] + 1) % 3]).hex()
    return books


def audit(records):
    assert set(records) == {"-1", "1", "control"}
    assert witnesses(-1)[2:] == witnesses(1)[2:]
    for sense in (-1, 1):
        path, ref, marks, front = witnesses(sense)
        cases = list(launches(front))
        history = records[str(sense)]
        assert len(cases) == len(set(cases)) == len(history) == 46
        for selected, row in zip(cases, history, strict=True):
            issued = [k for k, _ in row["tests"]]
            assert decode(front, issued) == selected
            expected = predictions(path, marks, selected)
            assert row["x"] == expected.get(path[-1], "")
            for u, (k, got) in zip(front, row["tests"], strict=True):
                v = links(202, u)[k]
                if chart["geom"]["drains"](202, v):
                    assert got is None
                else:
                    assert got == work["starts"]["reader"]["OPEN"]["SLOT"](u, v)
            assert row["w"] == ["05", "05", "040502"]
            if selected:
                assert row["x"] == ref["ref"]["capture"][str(path[-1])]
        verify_empty(records["control"], ref)
    print("Both routes, 21 paid tests per launch. The empty job needs one further grant.")


def verify_empty(data, ref):
    fired = ref["rows"]["optical"]["1/1"]
    empty = data["stages"]
    assert empty[2:] == fired[2:]
    assert empty[0] == {"32676889": "05", "32676894": "02"}
    assert data["extra"] == {"32676874": "000401", "32676891": "0302", "32676879": "04"}
    assert data["quotes"] == [[[0, 3], None], [[0, 3], [1, 4]]]
    assert data["lost"] == [33358354, 0, 33358365]
    assert links(202, 33358354)[0] == 33358365 and chart["geom"]["drains"](202, 33358365)
    # Reconstruct the job independently. Include the quiet optical neighbour
    # because the empty arm uses it during the job instead of during flight.
    meter = work["meter"]
    roller, junction, quiet, outlet = 32676874, 32676891, 32676884, 32676879
    roster = {int(u): r for u, r in ref["roster"].items()}
    near = list(links(202, quiet))
    roster[quiet] = [near, sorted(near)]
    captured = {int(u): tuple(r) for u, r in ref["first"].items()}
    captured[quiet] = (1, 0)
    opening = captured | {
        roller: (1, 0), junction: (1, 0), quiet: (1, 2),
        meter["A"]: (1, 2), meter["X"]: (0, 0),
    }
    # Reproduce the final five payments from the entrance of the instrument.
    tail = [roller, junction, quiet, junction, meter["A"], meter["X"]]
    words = {str(u): w for u, w in work["starts"]["bilateral"](tail).items()}
    via_tail = meter["trace"](roster, opening, [[roller]], [words], 0)
    assert via_tail == (captured, 1)
    jobs = [[meter["A"]], [meter["X"]], [meter["PROBES"][1]], [meter["M"]],
            [meter["K"]], [meter["B"], meter["M"]]]
    goal, next_lane = meter["trace"](roster, captured, jobs, fired, 1)
    short, lane = meter["trace"](roster, opening, jobs, empty, 0)
    assert all(meter["score"](roster, stages) for stages in (fired, empty))
    assert {u for u in goal if goal[u] != short[u]} == {roller, junction, outlet}
    assert short[outlet] == (0, 0) and goal[outlet] == (1, 0)
    assert short[roller] == (1, 0) and goal[roller] == (1, 2)
    assert meter["trace"](roster, short, [[roller]], [data["extra"]], lane) == (goal, next_lane)
    assert sum(row[0] for row in goal.values()) - sum(row[0] for row in opening.values()) == 8
    for reading, destination in ((short, junction), (goal, 32676965)):
        assert links(202, roller)[reading[roller][1]] == destination
        assert work["starts"]["reader"]["OPEN"]["SLOT"](roller, destination) == 3


def job(rig, bank, ids, ap, xp, restore):
    # Collector payments already made in flight remain on the books.
    lab = rig["LAB"]
    batches = [[rig["A"]] * ap, [rig["X"]] * xp, [rig["PILOT"]], [rig["M"]], [rig["K"]]]
    if restore:
        batches.append([rig["B"], rig["M"]])
    grants = [ids[u] for batch in batches for u in batch]
    trial = lab["reserve"](bank, grants)
    stages = []
    for batch in batches:
        start = trial.debit + trial.credit
        lab["admit"](trial, [ids[u] for u in batch])
        assert trial.settled
        changes = rig["np"].flatnonzero(trial.debit + trial.credit != start)
        stages.append({str(2 * trial.a.names[i // 2] + int(i % 2)):
                       trial.words(int(i))[int(start[i]):].tobytes().hex() for i in changes})
    assert trial.settled
    return trial, stages


def empty_control(rig, initial, base, ids, ref):
    lab = rig["LAB"]
    funded, _ = job(rig, base, ids, 1, 1, True)
    empty, stages = job(rig, initial, ids, 1, 1, True)
    assert not empty.stock[-1] and not funded.stock[-1]
    region = list(map(int, ref["roster"]))

    def difference(bank, field):
        a, b = getattr(bank, field), getattr(funded, field)
        return {u for u in region if a[ids[u]] != b[ids[u]]}

    assert difference(empty, "stock") == {32676879}
    assert difference(empty, "hand") == {32676874, 32676891}
    quotes = []
    for bank in (empty, funded):
        grants = [ids[32676879]] * 2
        trial = lab["reserve"](bank, grants)
        lab["admit"](trial, grants, limit=0)
        quotes.append([lab["paid"](trial, ids, 32676879) for _ in range(2)])
    # The first paid receipt distinguishes the two positive outcomes.
    for bank, door in ((empty, 0), (funded, 2)):
        grant = [ids[32676874]]
        trial = lab["reserve"](bank, grant)
        lab["admit"](trial, grant, limit=0)
        assert lab["paid"](trial, ids, 32676874) == [door, 3]
    restored, extra = rig["travel"](empty, ids, [32676874])
    assert not difference(restored, "stock") and not difference(restored, "hand")
    assert restored.progress[0] % 2 == funded.progress[0] % 2
    # Retain the failed guess that paying the eighth grant at X would work.
    failed, _ = job(rig, initial, ids, 1, 2, True)
    assert failed.stock[-1] == 1
    lost = []
    for u, w in lab["book"](failed).items():
        for k in bytes.fromhex(w):
            if k < 3 and failed.a.near[ids[u], k] == failed.a.sink:
                v = links(202, u)[k]
                assert chart["geom"]["drains"](202, v)
                lost.append([u, k, v])
    assert len(lost) == 1
    return dict(stages=stages, extra={str(u): w for u, w in extra.items()}, quotes=quotes, lost=lost[0])


def native(rig, width, sense):
    lab = rig["LAB"]
    path, ref, marks, front = witnesses(sense)
    base, ids, _ = rig["mounted"](width, sense, "flight", path[-1])
    opening = replace(base.a, stock=base.opening_stock.copy())
    initial = lab["SP"]["Settlement"](opening).advance()
    assert initial.settled and not lab["book"](initial)
    assert not initial.mask.any()
    for u, v in zip(path[:-6], path[1:-5], strict=True):
        assert initial.hand[ids[u]] == links(202, u).index(v)
    assert all(initial.stock[ids[u]] == 1 for u in path[:-1])
    assert not initial.stock[ids[path[-1]]]
    panel = [1940, *marks]
    for u in panel:
        for i, v in enumerate(links(202, u)):
            dest = initial.a.sink if chart["geom"]["drains"](202, v) else ids[v]
            assert initial.a.near[ids[u], i] == dest
    control = empty_control(rig, initial, base, ids, ref)
    verify_empty(control, ref)
    result = []
    for selected in launches(front):
        funds = [ids[u] for u in selected]
        bank = lab["reserve"](initial, funds)
        lab["admit"](bank, funds)
        assert bank.settled and bank.stock[-1] == max(0, len(funds) - 1)
        raw = lab["book"](bank)
        expected = predictions(path, marks, selected)
        assert raw.keys() == expected.keys()
        for u, w in expected.items():
            r, p = bytes.fromhex(raw[u]), bytes.fromhex(w)
            # A second launch may issue before receiving. Compare the
            # ordered issues and the ordered receipts separately there.
            if u in selected[1:]:
                assert [v for v in r if v < 3] == [v for v in p if v < 3]
                assert [v for v in r if v >= 3] == [v for v in p if v >= 3]
            else:
                assert r == p
        grants = [ids[u] for u in panel]
        trial = lab["reserve"](bank, grants)
        lab["admit"](trial, grants, limit=0)
        tests = {u: lab["paid"](trial, ids, u) for u in panel}
        for u in panel:
            first = (front if u == 1940 else marks)[u]
            count = sum(k < 3 for k in bytes.fromhex(raw.get(u, "")))
            assert tests[u][0] == (first + count) % 3
        w = []
        for i, (ap, xp) in enumerate(rig["menus"](1, 1)):
            end, stages = job(rig, bank, ids, ap, xp, i == 2)
            assert end.stock[-1] == bank.stock[-1]
            if selected:
                assert stages == ref["rows"]["optical"][f"{ap}/{xp}"]
            elif i == 2:
                assert stages == control["stages"]
            w.append("".join(stage.get(str(rig["W"]), "") for stage in stages))
        result.append(dict(x=raw.get(path[-1], ""), w=w, tests=[tests[u] for u in front]))
    print(width, sense, len(result), "selections", flush=True)
    return result, control


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Enable assertions. Use --native for replay.")
    if sys.argv[1:]:
        rig = run_path(str(work["METER"] / "capture.py"))
        data = {}
        for width in (3, 4):
            for sense in (-1, 1):
                history, control = native(rig, width, sense)
                assert data.setdefault(str(sense), history) == history
                assert data.setdefault("control", control) == control
        audit(data)
        if sys.argv[1:] == ["--record"] and not FILE.exists():
            with FILE.open("x", encoding="utf-8", newline="\n") as out:
                out.write(json.dumps(data, sort_keys=True, separators=(",", ":")) + "\n")
        assert data == json.loads(FILE.read_text(encoding="utf-8"))
    audit(json.loads(FILE.read_text(encoding="utf-8")))
