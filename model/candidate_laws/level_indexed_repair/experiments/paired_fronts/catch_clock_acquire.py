"""Launch a single native grant with one reporting station per settled copy."""

import argparse
from dataclasses import replace
from functools import lru_cache
import gzip
from hashlib import sha256
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[4]))
from model.candidate_laws.level_indexed_repair.experiments.paired_ticks.acquire import registration

C = runpy.run_path(str(HERE / "catch_clock.py"))
A = runpy.run_path(str(C["LAB"] / "catch_origin.py"))
LAB = A["LAB"]
D, X = C["D"], C["X"]


@lru_cache(None)
def mount(width, sense):
    mesh, ids, _ = A["DRIVE"]["mount"](width, sense, "blank", "V-first")
    h = mesh.hand.copy()
    h[ids[D]] = LAB["peers"](D).index(X)
    return replace(mesh, hand=h), ids


def measured(mesh, ids, start, station):
    owner = D if station % 2 else X
    even, odd = (owner, station) if station % 2 else (station, owner)
    a, f = registration(mesh, ids[even], ids[odd])
    assert a.address(0) == mesh.address(ids[even])
    assert a.address(a.bea) == mesh.address(ids[odd])
    target = int(f[ids[owner]])
    assert target == (0 if owner == D else a.bea)
    assert a.address(target) == mesh.address(ids[owner])
    source = int(f[ids[start]])
    cold = LAB["SP"]["Settlement"](a).advance()
    assert cold.settled and not LAB["book"](cold) and not cold.mask.any()
    bank = LAB["reserve"](cold, [source])
    LAB["admit"](bank, [source])
    assert bank.settled
    issued = LAB["book"](bank)
    trace = A["DRIVE"]["READ"]["path_of"](issued, start)
    science = A["EXP"]["RIG"]["serialize"](issued, trace)
    assert int(bank.credit[target]) == 1
    assert (int(bank.credit[f[ids[X]]]), int(bank.debit[f[ids[X]]])) == (1, 0)
    receipt, = (event for event in bank.journal(target) if event["kind"] == "credit")
    stamp = receipt["latestForeignCredit"]
    signature = bank.fingerprint()
    del bank
    reverse = LAB["reserve"](cold, [source])
    LAB["admit"](reverse, [source], reverse=True)
    assert reverse.settled and reverse.fingerprint() == signature
    replay, = (event for event in reverse.journal(target) if event["kind"] == "credit")
    assert replay == receipt
    return science, [station, owner, stamp, issued[owner], signature]


def collect():
    paths = C["routes"]()
    common = paths[1][-5165:]
    baseline = LAB["load"](C["LAB"] / "catch_origin.json.gz")["rows"]
    products = []
    for sense, n in C["samples"](paths):
        mesh, ids = mount(3, sense)
        path = paths[sense]
        assert all(mesh.stock[ids[u]] == 1 for u in path[:-1]) and mesh.stock[ids[X]] == 0
        start = path[-n-1]
        expected = baseline[f"{sense}/flight"]["science"][-4*n:]
        answers = []

        def observe(station):
            raw, row = measured(mesh, ids, start, station)
            assert raw == expected
            answers.append(row)
            return row[2]

        inferred = C["interrogate"](common, observe)
        assert inferred == n and len(answers) <= 13
        products.append([sense, start, answers])
        print(sense, start, n, len(answers), flush=True)

    controls = []
    for width in (3, 4):
        for sense, path in paths.items():
            mesh, ids = mount(width, sense)
            for start in (1940, 32676965, C["WITNESS"], path[-9]):
                raw, row = measured(mesh, ids, start, C["WITNESS"])
                n = len(path)-path.index(start)-1
                assert raw == baseline[f"{sense}/flight"]["science"][-4*n:]
                controls.append([width, sense, start, row])
    return dict(trials=products, controls=controls)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "catch_clock.json.gz"
    if args.record:
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest(), target.stat().st_size)
