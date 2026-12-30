"""Exercise native settlement on every launch and record selected complete signed books."""

from ctypes import CDLL, c_int, c_void_p
from dataclasses import replace
from pathlib import Path
from runpy import run_path
from tempfile import TemporaryDirectory
import gzip
import json
import subprocess
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
TIMING = run_path(str(HERE.parent / "timed/acquire.py"))
FORECAST = run_path(str(HERE / "forecast.py"))
DOSE = FORECAST["DOSE"]


def bill(bank, home, grants):
    b = BASE["reserve"](bank, {home: grants})
    action = np.array([home], dtype=np.int32)
    view = BASE["View"](*(getattr(b, k).ctypes.data for k in BASE["FIELDS"]))
    denied = []
    for paid in range(grants + 1):
        code = BASE["native"]().mounted(
            BASE["ct"].byref(view),
            b.a.sink,
            b.a.bea,
            b.front.shape[1],
            action.ctypes.data,
            1,
        )
        if paid == grants:
            assert code == 0
            door = int(b.words(home)[-1])
            other = int(b.near[home, door])
            received = int(b.words(other)[-1])
            assert 3 <= received <= 5 and b.priority[other, received - 3] == home
            return [home, denied, paid, door, other, received]
        assert code == 8
        denied.append(code)
        BASE["advance_reserved"](b, {home: 1}, limit=0)


def selected_shot(d, mesh, residents, source, target, hands, with_clock):
    sites = np.array(d["sites"])
    lookup = {int(u): i for i, u in enumerate(sites)}
    opening = np.zeros_like(mesh.hand)
    opening[sites] = hands[:-1]
    stock = np.zeros_like(mesh.stock)
    stock[sites] = residents[:-1]
    blank = BASE["Settlement"](replace(mesh, stock=stock, hand=opening))
    stock = stock.copy()
    stock[sites[source]] += 1
    b = BASE["Settlement"](replace(mesh, stock=stock, hand=opening)).advance()
    written = np.flatnonzero(b.credit + b.debit)
    book = [(lookup[int(u)], b.words(u).tobytes().hex()) for u in written]
    assert b.credit[sites[target]] == 1 and not b.debit[sites[target]]
    if not with_clock:
        return {"book": book}
    target_id = int(sites[target])
    hit = bill(b, target_id, 1)
    miss = bill(blank, target_id, 2)
    assert hit[-3:] == miss[-3:]
    motor = target + (1 if source < target else -1)
    ids = np.flatnonzero(residents[:-1])
    assert set(d["chart"][motor][0]).isdisjoint(ids)
    opening[sites[motor]] = d["chart"][motor][0].index(target)
    timing = {}
    for name, launch, rate in (
        ("fine", int(sites[source]), 3),
        ("coarse", int(sites[source]), 1),
        ("quiet", None, 3),
    ):
        raw, _ = TIMING["measure"](
            mesh,
            opening,
            sites[ids],
            launch,
            int(sites[motor]),
            target_id,
            rate,
            lookup,
        )
        timing[name] = raw
    return dict(
        book=book, hit=hit, miss=miss, motor=motor, active=ids.tolist(), timing=timing
    )


def acquire(kernel, level):
    d = FORECAST["books"](level)
    mesh = BASE["prepare"](level, placement=1)
    mesh = replace(mesh, mask=np.zeros_like(mesh.mask))
    sites = d["sites"]
    n = len(sites) + 1
    assert n <= 256
    near = np.array(
        [[v if v is not None else n - 1 for v in row[0]] for row in d["chart"]]
        + [[n - 1] * 3],
        dtype=np.int32,
    )
    results = {}
    for source in (9, 21):
        target = 30 - source
        side = d["sides"][source][0]
        for intact in (True, False):
            residents = np.zeros(n, dtype=np.int32)
            strip = range(target) if source < target else range(target + 1, 31)
            residents[list(strip) + [side]] = 1
            if not intact:
                residents[15] = 0
            ids = np.flatnonzero(residents)
            assert all(n - 1 not in near[u] for u in ids)
            assert all(
                [sites[v] for v in near[u]] == list(mesh.near[sites[u]]) for u in ids
            )
            hands = np.array(d["hands"] + [0], dtype=np.int32)
            first = hands.copy()
            twelfth = hands.copy()
            destinations = np.empty(DOSE, dtype=np.uint8)
            counts = np.zeros((n, 3), dtype=np.int64)
            hits = kernel(
                n,
                DOSE,
                near.ctypes.data,
                residents.ctypes.data,
                hands.ctypes.data,
                source,
                target,
                destinations.ctypes.data,
                counts.ctypes.data,
                first.ctypes.data,
                twelfth.ctypes.data,
            )
            assert hits >= 0 and hits == np.count_nonzero(destinations == target)
            case = dict(
                destinations=destinations.tobytes().hex(), totals=counts.tolist()
            )
            if intact:
                assert hits >= 12
                case["first"] = selected_shot(
                    d, mesh, residents, source, target, first, False
                )
                case["twelfth"] = selected_shot(
                    d, mesh, residents, source, target, twelfth, True
                )
            results[f"{source}/{int(intact)}"] = case
    return results


def counter(tmp):
    path = Path(tmp) / "counter.so"
    subprocess.run(
        [
            "cc",
            "-O3",
            "-std=c11",
            "-shared",
            "-fPIC",
            str(BASE["ROOT"] / "rotor.c"),
            str(HERE / "counter.c"),
            "-o",
            str(path),
        ],
        check=True,
    )
    kernel = CDLL(str(path)).campaign
    kernel.argtypes = [
        c_int,
        c_int,
        c_void_p,
        c_void_p,
        c_void_p,
        c_int,
        c_int,
        c_void_p,
        c_void_p,
        c_void_p,
        c_void_p,
    ]
    return kernel


def main():
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record to create a new archive.")
    with TemporaryDirectory() as tmp:
        kernel = counter(tmp)
        for level in (3, 202):
            data = acquire(kernel, level)
            raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
            out = HERE / f"arrivals{level}.json.gz"
            if sys.argv[1:]:
                with out.open("xb") as f:
                    f.write(gzip.compress(raw, mtime=0))
            assert gzip.decompress(out.read_bytes()) == raw
            print(
                "All launch destinations, bills and clocked crossings matched at level",
                level,
                flush=True,
            )


if __name__ == "__main__":
    main()
