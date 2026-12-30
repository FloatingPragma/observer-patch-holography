"""Purchase a third input at a previously observed two-grant meeting or bypass it."""

from ctypes import byref
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
SRC, METER, S = (LAB[k] for k in ("SRC", "METER", "S"))
READ = run_path(str(HERE / "read.py"))


def acquire(width):
    original = READ["original"]()
    sites = original["sites"]
    mesh, ids, _ = SRC["LAB"]["LAB"]["apparatus"](width)
    stations = [ids[u] for u in sites]
    local = {s: i for i, s in enumerate(stations)}
    openings = READ["eligible"](original)
    results = {}

    def records(bank, start):
        counts = bank.credit + bank.debit
        assert (counts - start).sum() == (counts - start)[stations].sum()
        return {
            str(i): bank.words(h)[start[h] : counts[h]].tobytes().hex()
            for i, h in enumerate(stations)
            if counts[h] > start[h]
        }

    def fork(bank):
        return METER["Lab"](METER["clone"](bank, ids, space=48, roster=sites), ids)

    def attempt(lab, site):
        b = lab.b
        permit = np.asarray([ids[site]], dtype=np.int32)
        return lab.engine.mounted(
            byref(lab.view),
            mesh.sink,
            mesh.bea,
            b.front.shape[1],
            permit.ctypes.data,
            1,
        )

    for name, (v, trial) in openings.items():
        c = 6 + v
        doors = S.chart(sites[c])
        third = doors.index(sites[v])
        x = sites.index(doors[(third + 1) % 3])
        assert x in (12 + 2 * v, 13 + 2 * v)
        setting, axis = map(int, name.split("/"))
        scenarios = {}
        for arm in ("via", "bypass"):
            for control in ("both", "one_label", "no_extra"):
                hand = np.zeros_like(mesh.hand)
                hand[stations[:6]] = [
                    (setting // (3**k)) % 3 for k in reversed(range(6))
                ]
                hand[stations[c]] = third if arm == "via" else (third + 1) % 3
                for i in (12 + 2 * v, 13 + 2 * v):
                    hand[stations[i]] = S.chart(sites[i]).index(sites[c])
                stock = np.zeros_like(mesh.stock)
                stock[stations[:6]] = 1
                stock[stations[axis]] += 1
                stock[stations[axis + 3]] += 1
                tags = np.zeros_like(mesh.mask)
                tags[stations[axis]] = 1
                tags[stations[axis + 3]] = 0 if control == "one_label" else 2
                tags[[stations[i] for i in (c, 12 + 2 * v, 13 + 2 * v)]] = 4
                joint = S.Settlement(replace(mesh, stock=stock, hand=hand, mask=tags))
                while joint.stock[stations[v]] != 3:
                    assert not joint.settled
                    joint.advance(limit=1)
                prefix = records(joint, np.zeros_like(joint.credit))
                assert READ["bare"](prefix) == trial["prefix"]
                bcut = joint.credit + joint.debit
                lab = fork(joint)
                b = lab.b
                amount = 1 + (control != "no_extra")
                lab.funds(sites[c], amount)
                status = attempt(lab, sites[c])
                purchase = records(b, bcut)
                stop = b.credit + b.debit
                assert (
                    lab.engine.advance(
                        byref(lab.view), mesh.sink, mesh.bea, b.front.shape[1], 0, -1
                    )
                    == 0
                )
                assert b.settled and int(b.stock[mesh.sink]) == 0
                raw = records(b, stop)
                stamps = {}
                for i, h in enumerate(stations):
                    value = int(b.page[h, 0])
                    if value:
                        stamps[str(i)] = [local[(value & 0xFFFFFFFF) - 1], value >> 32]
                buyer = fork(b)
                ask = []
                for price in range(3):
                    if price:
                        buyer.funds(sites[x], 1)
                    cut = buyer.b.credit + buyer.b.debit
                    err = attempt(buyer, sites[x])
                    ask.append([err, records(buyer.b, cut)])
                    if err == 0:
                        break
                    assert err == 8
                assert ask[-1][0] == 0
                scenarios[f"{arm}/{control}"] = dict(
                    prefix=prefix,
                    budget=amount,
                    status=status,
                    purchase=purchase,
                    tail=raw,
                    pages=stamps,
                    bids=ask,
                    final=[int(b.stock[h]) for h in stations],
                )
        results[name] = dict(vertex=v, side=c, x=x, arms=scenarios)
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    records = acquire(4)
    assert records == acquire(6)
    raw = json.dumps(records, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(len(records), "meeting panels and six matched controls at each of two widths")
