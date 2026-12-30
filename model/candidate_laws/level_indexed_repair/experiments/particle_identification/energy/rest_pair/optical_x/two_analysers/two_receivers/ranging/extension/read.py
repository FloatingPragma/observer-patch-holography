"""Read motor and science counterpart tickets and balance every active station."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
X, L, R, A = (BASE[k] for k in ("X", "L", "R", "A"))
MOTOR = BASE["MOTOR"]
FAR = {L: 32676879, R: 32670725}
WINGS = {"direct": (), "left": (L,), "right": (R,), "both": (L, R)}
PRIORITIES = ("native", "first", "last")


def load(path):
    with gzip.open(path, "rt") as stream:
        return json.load(stream)


def inventory(snapshot):
    return {int(u): list(record) for u, record in snapshot.items()}


def join(steps):
    pages = defaultdict(str)
    for step in steps:
        for label, word in step[0].items():
            pages[label] += word
    return dict(pages)


def pay(chart, ledger, pages, order, retired):
    """Audit one bilateral settlement packet; apply retirements before further issues."""
    log, edges = BASE["decode"](chart, pages, order)
    for u, events in log.items():
        payouts = [v for out, v, _ in events if out]
        if payouts:
            stock, hand, _, _ = ledger[u]
            doors = chart[str(u)][0]
            assert len(payouts) <= max(0, stock - 1)
            assert payouts == [doors[(hand + j) % 3] for j in range(len(payouts))]
    for (u, v), inks in edges.items():
        n = len(inks)
        ledger[u][0] -= n
        ledger[u][1] = (ledger[u][1] + n) % 3
        ledger[u][3] += n
        if v in ledger:
            ledger[v][0] += n
            ledger[v][2] += n
    for u, v in retired:
        if v in ledger:
            assert ledger[v][0] > 0
            ledger[v][0] -= 1
    return edges


def commissions(chart, caught, setup, wings):
    ledger = inventory(caught)
    commands = [(u, FAR[u] if u in wings else X) for u in (L, R)]
    commands.extend((FAR[u], u) for u in wings)
    assert [(u, target) for u, target, _, _ in setup["jobs"]] == commands
    for u, target, grants, packets in setup["jobs"]:
        stock, hand, _, _ = ledger[u]
        doors = chart[str(u)][0]
        count = (doors.index(target) - hand) % 3
        assert grants == count + 1 - stock
        ledger[u][0] += grants
        receipts = Counter()
        for pages in packets:
            _, raw = BASE["decode"](chart, pages, "native")
            assert all(v == u for v, _ in raw)
            retire = [edge for edge, inks in raw.items() for _ in inks]
            pay(chart, ledger, pages, "native", retire)
            receipts.update(retire)
        assert sum(receipts.values()) == count
        assert ledger[u][0] == 1 and chart[str(u)][0][ledger[u][1]] == target
    assert ledger == inventory(setup["ready"])


def exposure(chart, setup, wings, arm, run):
    ledger = inventory(setup["ready"])
    order = arm if arm in PRIORITIES else "native"
    dark, vacancy = arm == "dark", arm == "vacant"
    missing = wings[0] if vacancy else None
    if vacancy:
        assert ledger[FAR[missing]][0] == 1
        ledger[FAR[missing]][0] -= 1
    budgets = {int(u): n for u, n in run["funding"].items()}
    assert budgets == {A: 36, MOTOR[L]: 36, MOTOR[R]: 37}
    motors = set(budgets)
    for u, n in budgets.items():
        ledger[u][0] += n
    started = False
    clock = 0
    for pages, retire, launch in run["steps"]:
        edges = pay(chart, ledger, pages, order, retire)
        expected = []
        for (u, v), inks in edges.items():
            if u in motors or (u, v) == (X, A) or (u in FAR and v == X):
                expected.extend([(u, v)] * len(inks))
        assert sorted(expected) == sorted(map(tuple, retire))
        clock += len(edges.get((A, X), []))
        assert launch == (not dark and not started and clock == 1)
        if launch:
            assert ledger[X][0] == 1
            ledger[X][0] += 3
            started = True
    assert ledger == inventory(run["final"])
    assert started != dark
    pages = join(run["steps"])
    log, edges = BASE["decode"](chart, pages, order)
    for u in motors:
        counts = [len(edges[u, v]) for v in chart[str(u)][0]]
        assert counts[0] == counts[1] == counts[2] and 0 < counts[0] <= 12
    science = {edge: inks for edge, inks in edges.items() if edge[0] not in motors}
    if dark:
        assert not science and clock == 8
        return {}, pages
    routes = {(X, A), (X, L), (X, R)}
    result = {}
    for u in (L, R):
        if u in wings:
            routes.add((u, FAR[u]))
            if u != missing:
                routes.add((FAR[u], u))
        if u != missing:
            routes.add((u, X))
        else:
            assert ledger[FAR[u]][0] == 1 and clock == 8
        dates = [(out, n) for out, v, n in log[X] if v == u]
        assert dates[0] == (True, 1)
        if u == missing:
            assert len(dates) == 1
            result[u] = None
        else:
            assert len(dates) == 2 and not dates[1][0]
            result[u] = dates[1][1] - dates[0][1]
    assert science == {edge: [1] for edge in routes}
    return result, pages


def check():
    books = load(HERE / "books.json.gz")
    prior = load(HERE.parent / "books.json.gz")
    deposits = load(HERE.parents[2] / "books.json.gz")
    results, same_x = [], 0
    assert set(books) == {"1", "-1"}
    for sense, data in books.items():
        old = prior[sense]
        chart = data["chart"]
        assert (
            data["work"] == old["work"] == deposits[f"{sense}/1"]["rows"]["0/0"]["work"]
        )
        for page in data["work"]:
            BASE["OPTICS"]["scatter"](deposits[f"{sense}/1"]["chart"], page)
        for u, (ports, slots) in chart.items():
            assert ports == list(BASE["OPTICS"]["GRID"]["peers"](int(u)))
            assert slots == BASE["OPTICS"]["GRID"]["inbound"](int(u))
        assert set(data["setups"]) == set(WINGS)
        readings = {}
        for name, wings in WINGS.items():
            setup = data["setups"][name]
            commissions(chart, data["caught"], setup, wings)
            controls = (
                {"vacant"}
                if len(wings) == 1
                else {"dark"}
                if len(wings) == 2
                else set()
            )
            assert set(setup["runs"]) == set(PRIORITIES) | controls
            readings[name] = {}
            for p, run in setup["runs"].items():
                dates, pages = exposure(chart, setup, wings, p, run)
                readings[name][p] = dates
                if p == "vacant":
                    assert dates == {u: None if u in wings else 0 for u in FAR}
                if p not in PRIORITIES:
                    continue
                prompt = BASE["measurements"](
                    old["chart"], old["runs"][f"{p}/prompt/0"], p, "prompt", 0
                )
                assert dates == {u: prompt[u][1] + int(u in wings) for u in FAR}
                if len(wings) == 1:
                    reference = old["runs"][f"{p}/{name}/1"]
                    hold = BASE["measurements"](old["chart"], reference, p, name, 1)
                    assert dates == {u: hold[u][1] for u in FAR}
                    assert pages[str(X)] == reference["pages"][str(X)]
                    commissioned = "".join(
                        page.get(str(X), "")
                        for _, _, _, packets in setup["jobs"]
                        for page in packets
                    )
                    assert not old["commission"].get(str(X), "")
                    assert commissioned == ("" if name == "left" else "03")
                    other = R if name == "left" else L
                    assert (pages[str(other)] == reference["pages"][str(other)]) == (
                        name == "right"
                    )
                    same_x += 1
        results.append(readings)
    assert results[0] == results[1] and same_x == 12
    return results[0], same_x


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions.")
    readings, matches = check()
    for mount, values in readings.items():
        print(mount, values)
    print("Full X records matching the previous direct one-tick hold:", matches)

    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "caught-extended-reflectors" and deck["rows"] == [
        "OW-03",
        "OW-20",
        "OW-30",
    ]
    assert all((HERE / f["evidence"]).is_file() for f in deck["frames"])
    values = [[v["value"] for v in f["values"]] for f in deck["frames"]]
    direct, held = readings["direct"], readings["right"]
    assert values[0] == [
        str(held["native"][R] - direct["native"][R]),
        str(held["native"][L] - direct["native"][L]),
        f"{direct['first'][R]} → {held['first'][R]}",
    ]
    vacancy = held["vacant"]
    assert values[1] == [
        "8",
        str(int(vacancy[R] is not None)),
        str(int(vacancy[L] is not None)),
    ]
    assert values[2] == [f"{matches} / 12", "1/2"]
