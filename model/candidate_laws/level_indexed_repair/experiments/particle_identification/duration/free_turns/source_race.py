"""Race two free returns on the gravity preparation without intervention in flight."""

import argparse
import ctypes
from dataclasses import replace
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = HERE.parents[2] / "source_cone_geometry/free_release/ow26_closure/enclosed_current/free_path/source_bearing/nested_echo/ordinary_passage/clock_sweep/higher_dose/signed_clock/source_transfer/source_reading/adjacent_response/same_flight_prices/work_chart/turnaround/interval_clocks/carried_source"
Q = run_path(str(OLD / "acquire.py"))
A, R, shot, weak, spend = (Q[k] for k in ("A", "R", "shot", "weak", "spend"))
SETTINGS = {"plain": (), "short": ((69, 44),), "match": ((69, 96), (96, 69)),
            "long": ((69, 96), (96, 69), (46, 71))}


def turn(b, settings):
    begin = b.credit+b.debit
    view = Q["View"](*(getattr(b, field).ctypes.data for field in Q["FIELDS"]))
    actions = []
    for u, v in settings:
        assert b.stock[u] == 1
        worker = np.array([u], dtype=np.int32)
        while b.near[u, b.hand[u]] != v:
            target = int(b.near[u, b.hand[u]])
            grant = Q["admit"](b, u, 1)
            assert Q["native"]().mounted(ctypes.byref(view), b.a.sink, b.a.bea,
                                         b.front.shape[1], worker.ctypes.data, 1) == 0
            assert b.stock[target] > 0
            b.stock[target] -= 1
            b.stock[b.a.sink] += 1
            actions.append([grant, target])
    return Q["words"](b, begin), actions


def experiment(bank, settings, guard, dose, backwards):
    # Reserve enough pages for every apparatus payment even when parked.
    # The last reservation stays unused. The prepass on the original bank
    # cannot anticipate withdrawn instruments. Check the actual release below.
    b = Q["reserve"](bank, {27: dose+1} | {u: 2 for u, _ in settings})
    paid, actions = turn(b, settings)
    if guard:
        assert b.stock[67] == 1
        b.stock[67] -= 1
        b.stock[b.a.sink] += 1
    cut = b.credit + b.debit
    before = b.credit.copy()
    sale = Q["admit"](b, 27, dose)
    assert b.remaining[27] == 1
    prior = b.sent.copy()
    expected = A["Settlement"](replace(b.a, stock=b.stock.copy(), hand=b.hand.copy(),
                                       mask=b.mask.copy())).expected
    b.advance(reverse=backwards)
    assert b.settled and max(b.stock[:b.a.sink]) <= 1
    for actual, predicted in zip((b.stock, b.hand, b.sent-prior), expected, strict=True):
        assert np.array_equal(actual, predicted)
    return dict(paid=paid, actions=actions, sale=sale, books=Q["words"](b, cut),
                credits={str(u): int(before[u]) for u in (27, 12, 5, 207)})


def openings():
    lab = R["LAB"]["F"]
    p = lab["calibration"]()[0]["panels"]["97"]
    prior = lab["BASE"]["load_file"](R["PURCHASE"]["METER"].parents[1] / "books.json.gz")
    origin = json.loads(gzip.decompress((OLD / "books.json.gz").read_bytes()))
    mesh = A["prepare"](202, seed=1477)
    residents = np.zeros_like(mesh.stock)
    residents[list(A["layers"](mesh))] = 1
    for reverse in (False, True):
        base = A["Settlement"](replace(mesh, stock=residents.copy(), mask=np.zeros_like(mesh.mask)))
        quiet = base.advance(reverse=reverse)
        first, tape = shot(quiet, 5, 97, reverse=reverse)
        assert tape == p["source"]
        second = weak(first, p["trials"][lab["WEAK"]], reverse)
        account, tape = shot(second, 0, 1, reverse=reverse)
        assert tape == prior["books"]["97"]["flights"]["0"]
        bank, science, funding = spend(account, {5: 5, 12: 6}, reverse)
        assert science == origin["science"] and funding == origin["funding"]
        yield bank, reverse


def panel():
    data = {}
    for bank, reverse in openings():
        for name, aim in SETTINGS.items():
            for guard in (0, 1):
                for dose in (1, 2):
                    key = f"{name}/{guard}/{dose}"
                    case = experiment(bank, aim, guard, dose, reverse)
                    assert data.setdefault(key, case) == case
    roster = {u for row in data.values() for part in ("paid", "books") for u in row[part]}
    chart = {u: [bank.near[int(u)].tolist(), bank.priority[int(u)].tolist()] for u in roster}
    return dict(cases=data, chart=chart, sink=bank.a.sink)


def main(record):
    data = panel()
    path = HERE / "source_race.json.gz"
    if record:
        with path.open("xb") as writer:
            text = json.dumps(data, sort_keys=True, separators=(",", ":"))
            writer.write(gzip.compress(text.encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main(parser.parse_args().record)
