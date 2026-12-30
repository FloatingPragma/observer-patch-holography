"""Read the observed repeat from local word, custody and clock records only."""

from collections import Counter
from copy import deepcopy
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PARTICLES = next(p for p in HERE.parents if p.name == "particle_identification")
OPTICAL = PARTICLES / "energy/rest_pair/optical_x"
OPT = run_path(str(OPTICAL / "two_analysers/read.py"))
SIGNED = run_path(str(OPTICAL / "two_analysers/charge.py"))
GRID = OPT["GRID"]
J, X, B, C, D, R = 32676876, 32676889, 32670739, 32676879, 32676894, 32676866
COLLECTORS = {B, C, D, R}
SITES = {J, X, *COLLECTORS}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def registered_charts(chart):
    assert set(map(int, chart)) == SITES
    for key, (doors, inlets) in chart.items():
        u = int(key)
        assert doors == list(GRID["peers"](u))
        assert inlets == GRID["inbound"](u)
    assert chart[str(J)][0] == [B, C, X] and chart[str(X)][0] == [J, D, R]


def purchase(cut, chart, grant, held=False, replacement=0):
    """Predict a signed book. One admitted unit can enable only its current holder."""
    assert all(0 <= row[0] <= 1 for row in cut.values())
    assert not replacement or held
    cut[grant][0] += 1
    tickets, parked = [], []
    payer = grant
    while cut[payer][0] > 1:
        assert payer in (J, X)
        pocket = cut[payer]
        door = pocket[1]
        dest = chart[str(payer)][0][door]
        receive = 3 + chart[str(dest)][1].index(payer)
        pocket[0] -= 1
        pocket[1] = (door + 1) % 3
        pocket[2] += 1
        cut[dest][0] += 1
        cut[dest][3] += 1
        tickets.append([payer, dest, door, receive, pocket[2], cut[dest][3]])
        if dest in COLLECTORS or (held and (payer, dest) == (X, J)):
            parked.append([len(tickets), dest, cut[dest][0]])
            cut[dest][0] -= 1
            if (payer, dest) == (X, J):
                cut[dest][0] += replacement
        payer = dest
    assert all(0 <= row[0] <= 1 for row in cut.values())
    return {"tickets": tickets, "parked": parked}


def check_controls(row, cut):
    controls = row["first_return"]
    assert set(controls) == {"free", "held", "replaced", "vacant"}
    for mode in controls:
        cp = deepcopy(cut)
        if mode == "vacant":
            assert cp[X][0] == 1
            cp[X][0] -= 1
        expected = purchase(
            cp, row["charts"], J, mode in ("held", "replaced"), int(mode == "replaced")
        )
        assert expected == controls[mode]
    free = controls["free"]["tickets"]
    assert [(a, b) for a, b, *_ in free] == [(J, X), (X, J), (J, B)]
    assert controls["held"]["tickets"] == free[:2]
    assert controls["vacant"]["tickets"] == free[:1]
    assert controls["replaced"]["tickets"] == free


def check_opening(row, mount, sense, peers, work, worker_reference, radar):
    chart = row["charts"]
    registered_charts(chart)
    cut = {int(u): values.copy() for u, values in row["first"].items()}
    assert set(cut) == SITES
    sends, receipts = Counter(peers[:-1]), Counter(peers[1:])
    for u, (stock, hand, deb, cred) in cut.items():
        assert (deb, cred) == (sends[u], receipts[u])
        assert stock == (u != C)
        assert hand == ({J: 2, B: 2, R: 1}.get(u, 0) if mount == "coast" else 0)
    workers = row["workers"]
    assert set(map(int, workers)) == set(SIGNED["WORKERS"])
    assert all(workers[str(u)] == cut[u][:2] for u in SITES if str(u) in workers)
    if mount == "coast":
        previous = f"{sense}/16/mirror/pilot/0"
        assert row["launch"] == {"earlier_panel": previous}
        assert radar[previous]["optical"] == f"{sense}/caught"
        assert radar[previous]["initial"][str(X)] == work["ref"]["capture"][str(X)]
        assert row["work_before"] is None and row["work_after"] is None
    else:
        assert row["launch"] == work["ref"]
        assert peers[0] == row["launch"]["start"] == 1940
        assert peers[-3:] == row["launch"]["last"] and peers[-1] == X
        assert len(peers) == row["launch"]["payments"] + 1
        assert all(cut[u][:2] == work["first"][str(u)] for u in SITES)
        for key, (doors, inlets) in work["roster"].items():
            u = int(key)
            assert doors == [
                None if GRID["G"]["drains"](202, v) else v for v in GRID["peers"](u)
            ]
            assert [v for v in inlets if v is not None] == GRID["inbound"](u)
        assert workers == {u: worker_reference[u] for u in workers}
        assert SIGNED["check"](workers) == -3
        baseline = work["rows"]["optical"]["1/1"]
        assert len(baseline) == 6
        for stage in baseline:
            OPT["scatter"](work["roster"], stage)
        assert row["work_before"] == baseline == row["work_after"]
    return cut


def repeat(row, mount, initial):
    cut = deepcopy(initial)
    shots = row["shots"]
    assert len(shots) == 256
    assert set(map(int, row["probes"])) == {1, 2, 3, 96}
    n_incident = 0
    first_tested = False
    cycle_payments = Counter()
    for i, observed in enumerate(shots, 1):
        if not first_tested and row["charts"][str(J)][0][cut[J][1]] == X:
            check_controls(row, cut)
            first_tested = True
        expected = purchase(cut, row["charts"], J)
        assert expected == observed, (mount, i)
        path = [(a, b) for a, b, *_ in observed["tickets"]]
        cycle_payments.update(path)
        assert len(observed["parked"]) == 1 and observed["parked"][0][1] in COLLECTORS
        if (J, X) in path:
            n_incident += 1
            if str(n_incident) in row["probes"]:
                probe = purchase(deepcopy(cut), row["charts"], X)
                assert probe == row["probes"][str(n_incident)]
                expected_path = {
                    1: [(X, D)],
                    2: [(X, R)],
                    3: [(X, J), (J, B)],
                    96: [(X, J), (J, B)],
                }
                assert [(a, b) for a, b, *_ in probe["tickets"]] == expected_path[
                    n_incident
                ]
        if i % 8 == 0:
            assert cycle_payments == {
                (J, B): 3,
                (J, C): 3,
                (J, X): 3,
                (X, J): 1,
                (X, D): 1,
                (X, R): 1,
            }
            cycle_payments.clear()
            assert all(cut[u][:2] == initial[u][:2] for u in SITES)
    assert first_tested and n_incident == 96
    assert row["final"] == {str(u): v for u, v in cut.items()}
    final_workers = {
        u: cut[int(u)][:2] if int(u) in cut else state
        for u, state in row["workers"].items()
    }
    assert final_workers == row["workers"]
    if mount == "work":
        assert SIGNED["check"](final_workers) == -3


def main():
    data = load(HERE / "books.json.gz")
    work = load(OPTICAL / "books.json.gz")
    standard = load(OPTICAL / "two_analysers/books.json.gz")
    radar = load(HERE.parents[2] / "books.json.gz")
    assert set(data) == {f"{m}/{s}" for m in ("work", "coast") for s in (-1, 1)}
    for s in (-1, 1):
        route = OPT["path_and_doors"](s)
        for mount in ("work", "coast"):
            row = data[f"{mount}/{s}"]
            initial = check_opening(
                row,
                mount,
                s,
                route,
                work[f"{s}/flight"],
                standard[f"{s}/1"]["meter_start"],
                radar,
            )
            repeat(row, mount, initial)
            print(
                f"{mount} {s:+d}: 256 admissions, 96 target receipts, 32 backward returns; every bilateral word, local ordinal and collector balance matched."
            )
    print(
        "All four first-return controls and delayed target probes passed. The work mounting reproduced all six benchmark stages and its signed −3 storage reading."
    )


if __name__ == "__main__":
    assert __debug__
    main()
