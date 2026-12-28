"""Acquire the two clock placements without changing physical addresses or grants."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
SERVICE = runpy.run_path(str(HERE.parent / "exchange/output_clocks/acquire.py"))
mounted, Settlement, words = (SERVICE[k] for k in ("mounted", "Settlement", "words"))

SOURCE, CLOCK, WATCH, GATE, PAYEE = 1357, 1712, 1353, 1765, 1674
PILOT = (
    1283,
    7300,
    7325,
    7314,
    1293,
    1294,
    1291,
    1380,
    1405,
    1406,
    1403,
    1386,
    1391,
    1388,
    1401,
    1378,
    1333,
    1338,
    1323,
    1326,
    1325,
    1336,
    1315,
    1318,
    1317,
    1340,
    1331,
    7372,
    7385,
    7390,
    7387,
    7370,
    7413,
    7418,
    7423,
    7420,
    7411,
    7316,
    7323,
    7306,
    7311,
    7308,
    7321,
    7298,
    7941,
    7964,
    7967,
    7960,
    7939,
    6404,
    6407,
    6402,
    645,
    668,
    671,
    664,
    643,
    1668,
    1693,
    1682,
    1687,
    1684,
    1779,
    1788,
    GATE,
)
LENGTHS = (54, 58, 60, 64)


def run(
    radius,
    side,
    signal,
    length,
    local,
    reader,
    early=False,
    reverse_gate=False,
    held=False,
):
    mesh, physical, near = mounted(radius, "primary", 42, reader, CLOCK)
    stock, hand = mesh.stock.copy(), mesh.hand.copy()
    stock[physical[GATE]] = local
    stock[physical[PAYEE]] = 0
    if held:
        for u, adjustment in ((1714, 2), (1719, 1)):
            hand[physical[u]] = (hand[physical[u]] + adjustment) % 3
    hand[physical[SOURCE]] = side
    hand[physical[GATE]] = near[GATE].index(PAYEE)
    if early:
        hand[physical[1761]] = near[1761].index(1766)
    for u, v in zip(PILOT, PILOT[1:]):
        hand[physical[u]] = near[u].index(v)
    if length:
        stock[physical[PILOT[-length - 1]]] += 1
    if signal:
        stock[physical[SOURCE]] += 1
    if reverse_gate:
        priority = mesh.priority.copy()
        priority[physical[GATE]] = priority[physical[GATE]][::-1]
        mesh = replace(mesh, priority=priority)
    bank = Settlement(replace(mesh, stock=stock, hand=hand))
    bank.advance()
    assert bank.settled and not bank.stock[mesh.sink]
    books = words(bank, physical, near)
    reverse = {i: u for u, i in physical.items()}
    doors = {
        u: [
            list(near[int(u)]),
            [reverse.get(int(v), -1) for v in mesh.priority[physical[int(u)]]],
        ]
        for u in books
    }
    return books, doors, bank.front[1, : bank.credit[mesh.bea]].tolist()


def acquire():
    shots, ports = {}, {}
    for side in (0, 1):
        for signal in (0, 1):
            for length, local in [(i, 0) for i in (0, *LENGTHS)] + [(0, 1), (0, 2)]:
                if signal and local == 2:
                    continue
                books, reports = None, {}
                for reader in (WATCH, GATE):
                    args = side, signal, length, local, reader
                    shot = run(12, *args)
                    assert shot == run(13, *args)
                    tape, doors, reports[str(reader)] = shot
                    for u, v in doors.items():
                        assert ports.setdefault(u, v) == v
                    assert books is None or tape == books
                    books = tape
                shots[f"{side}/{signal}/{length}/{local}"] = dict(
                    books=books, clockReports=reports
                )
    return dict(shots=shots, ports=ports, pilot=PILOT)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    encoded = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as stream:
            stream.write(gzip.compress(encoded, mtime=0))
    assert gzip.decompress(path.read_bytes()) == encoded
    print("26 preparations reproduced on both collars at both reporter placements.")
