"""Let the original flight clear, then buy two full turns from its observers, who answer at a locally chosen paid request."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
source = run_path(str(HERE.parent / "acquire.py"))
BASE = source["BASE"]
LAW = BASE["base_api"]["spec"]["LAW"]
from continuation import advance_reserved, reserve

mounted = run_path(str(LAW / "experiments/particle_identification/matter/signed"
                       / "repeated_incidence/acquire.py"))["mounted"]


def words(bank):
    return {str(u): bank.words(int(u)).tobytes().hex()
            for u in np.flatnonzero(bank.debit + bank.credit)}


def shoot(mesh, near, route, mode):
    lane = route[0]
    witness, pilot = 6 ^ lane, 3 ^ lane
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    mark = np.zeros_like(mesh.mask)
    first, clash = source["initial"](near, route)
    assert clash is None
    for u, k in first.items():
        stock[u], hand[u] = 1, k
    if mode == "stop":
        stock[route[1]] = 0
    stock[lane] += 1
    mark[lane] = 0 if mode == "unmarked" else 1 << lane
    flight = BASE["Settlement"](replace(mesh, stock=stock, hand=hand, mask=mark)).advance()
    assert flight.settled
    bank = reserve(flight, {pilot: 7, witness: 4})
    prefix = words(flight)
    # Once free settling has finished, an unfunded turn must fail at either station.
    assert [mounted(bank, [u]) for u in (pilot, witness)] == [8, 8]
    assert words(bank) == prefix
    grants = []
    windows = []

    def turn(u):
        prior = bank.credit + bank.debit
        assert mounted(bank, [u] * 3) == 0
        windows.append({str(v): bank.words(int(v))[prior[v]:].tobytes().hex()
                        for v in np.flatnonzero(bank.credit + bank.debit != prior)})

    # Each grant is visible at its own station before the first query.
    for u, amount in ((pilot, 7), (witness, 4)):
        version = int(bank.credit[u] + bank.debit[u])
        advance_reserved(bank, [u] * amount, limit=0)
        grants.append([u, version, amount])
    turn(pilot)
    receipts = [int(v) % 8 - 3 for v in bank.words(witness) if 3 <= int(v) % 8 < 6]
    first_payer = int(mesh.priority[witness, receipts[0]])
    assert first_payer in (lane ^ 1, pilot)
    # The answer gate uses only this observer's recorded door. If its first
    # receipt came from the pilot, wait for the pilot's second local request.
    early = first_payer == lane ^ 1 and mode != "always_late"
    if early:
        turn(witness)
    turn(pilot)
    if not early:
        turn(witness)
    assert not bank.remaining and grants == [
        [u, v, sum(amounts)] for (u, v), amounts in bank.funding_log.items()]
    assert sum(len(bytes.fromhex(b)) for b in words(bank).values()) == (
        sum(len(bytes.fromhex(b)) for b in prefix.values()) + 18)
    return dict(openingResidents=int(stock.sum()) - 1, prefix=prefix, funds=grants,
                refusals=[8, 8], windows=windows)


def acquire():
    mesh = BASE["prepare"](1, stock=1)
    near = mesh.near.tolist()
    drain, = np.flatnonzero(~mesh.active[:mesh.sink:2])
    rings = [r for _, r in BASE["Survey"](1, int(drain)).based() if r]
    target_archive = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))["1"]
    records = {}
    for lane in (0, 1):
        entrance, exit_ = list(rings[0]), list(source["K"])
        short = source["registers"](entrance + exit_, lane)
        for mode in ("marked", "unmarked", "stop", "always_late"):
            records[f"bypass/{lane}/{mode}"] = shoot(mesh, near, short, mode)
        for label in sorted(target_archive["science"]):
            if not label.startswith("HK/") or not label.endswith("/" + str(lane)):
                continue
            _, n, sh, st, _ = label.split("/")
            assert (sh, st) == ("1", "-1")
            route = source["registers"](entrance + source["orient"](rings[int(n)], -1) + exit_, lane)
            for mode in ("marked", "unmarked", "stop", "always_late"):
                records[f"tour/{n}/{lane}/{mode}"] = shoot(mesh, near, route, mode)
    return records


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    records = acquire()
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    out = HERE / "books.json.gz"
    if sys.argv[1:] and not out.exists():
        out.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(f"Reproduced {len(records)} native flights and their two paid readouts.")
