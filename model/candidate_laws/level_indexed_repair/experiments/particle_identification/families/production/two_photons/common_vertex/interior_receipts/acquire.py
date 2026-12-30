"""Continue the original meeting under ordinary service, with a declared removable reserve."""

from ctypes import byref
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SRC = run_path(str(HERE.parent / "acquire.py"))
S = SRC["S"]
OPTICAL = SRC["PI"] / "energy/rest_pair/optical_x"
scoped = run_path(str(OPTICAL / "common_radar/openings.py"))["preparation_imports"]
with scoped():
    METER = run_path(str(OPTICAL / "mobile_meter/acquire.py"))
READ = run_path(str(HERE.parent / "read.py"))


def run(width):
    records = READ["load"](SRC["PAIR"] / "books.json.gz")
    control = READ["load"](HERE.parent / "controls.json.gz")
    sites = records["sites"]
    mesh, ids, _ = SRC["LAB"]["LAB"]["apparatus"](width)
    stations = np.array([ids[u] for u in sites])
    ring = stations[:6]
    cold, initial = np.zeros_like(mesh.stock), np.zeros_like(mesh.hand)
    cold[ring] = 1
    for i in range(6):
        initial[stations[i + 6]] = S.chart(sites[i + 6]).index(sites[12 + 2 * i])
        for u in sites[12 + 2 * i : 14 + 2 * i]:
            initial[ids[u]] = S.chart(u).index(sites[6 + i])

    def fork(bank):
        return METER["Lab"](METER["clone"](bank, ids, space=64, roster=sites), ids)

    def words(bank, cut):
        end = bank.credit + bank.debit
        assert int((end - cut).sum()) == int((end[stations] - cut[stations]).sum())
        return {
            str(i): bank.words(j)[cut[j] :].tobytes().hex()
            for i, j in enumerate(stations)
            if end[j] > cut[j]
        }

    def advance(lab, limit=-1):
        b = lab.b
        err = lab.engine.advance(
            byref(lab.view), mesh.sink, mesh.bea, b.front.shape[1], 0, limit
        )
        assert err == 0 and b.stock.sum() == cold.sum() + 2
        if limit < 0:
            assert b.settled and (b.stock[:-1] <= 1).all()

    def restore(lab, workers):
        b = lab.b
        assert b.stock[mesh.sink] == len(workers)
        for i in workers:
            b.stock[mesh.sink] -= 1
            b.stock[ring[i]] += 1
        b.progress[1] = 0

    def ask(bank):
        # Each bid starts on its own copy and preserves the science pages.
        result = []
        for site in sites[6:12]:
            lab = fork(bank)
            idx = ids[site]
            tries = []
            for price in range(3):
                if price:
                    lab.funds(site, 1)
                cut = lab.b.debit + lab.b.credit
                op = np.array([idx], dtype=np.int32)
                status = int(
                    lab.engine.mounted(
                        byref(lab.view),
                        mesh.sink,
                        mesh.bea,
                        lab.b.front.shape[1],
                        op.ctypes.data,
                        1,
                    )
                )
                tries.append(dict(status=status, books=lab.pages(cut)))
                if status == 0:
                    break
                assert status == 8
            assert status == 0
            result.append(tries)
        return result

    delays, gates = {}, {}
    for key, (encounter, _) in sorted(control.items()):
        if not encounter:
            continue
        opening, axis = map(int, key.split("/"))
        stock = cold.copy()
        stock[ring[[axis, axis + 3]]] += 1
        hands = initial.copy()
        hands[ring] = [(opening // (3**k)) % 3 for k in reversed(range(6))]
        joint = S.Settlement(replace(mesh, stock=stock, hand=hands))
        v = encounter["worker"]
        while joint.stock[ring[v]] != 3:
            assert not joint.settled
            joint.advance(limit=1)
        cut = joint.credit + joint.debit
        assert words(joint, np.zeros_like(cut)) == encounter["prefix"]
        expected = cold.copy()
        expected[ring[v]] += 2
        assert np.array_equal(joint.stock, expected)
        free = fork(joint)
        advance(free)
        assert words(free.b, cut) == encounter["substitutes"][1]
        delayed = fork(joint)
        delayed.park(sites[v])
        advance(delayed)
        middle = delayed.b.credit + delayed.b.debit
        first = words(delayed.b, cut)
        restore(delayed, [v])
        advance(delayed)
        delays[key] = [first, words(delayed.b, middle)]
        assert delayed.b.stock[mesh.sink] == 0
        if key != "216/2":
            continue
        for hold in ((), (0,), (2,), (0, 2)):
            lab = fork(joint)
            b = lab.b
            captured = {}
            while not b.settled:
                advance(lab, 1)
                for i in hold:
                    j = ring[i]
                    if i not in captured and b.credit[j] > joint.credit[j]:
                        assert b.credit[j] == joint.credit[j] + 1
                        assert b.debit[j] == joint.debit[j] and b.stock[j] == 2
                        captured[i] = int((b.credit + b.debit)[j])
                        lab.park(sites[i])
            assert set(captured) == set(hold)
            middle = b.credit + b.debit
            before = words(b, cut)
            sales = ask(b)
            restore(lab, hold)
            advance(lab)
            assert b.stock[mesh.sink] == 0
            gates[",".join(map(str, hold)) or "none"] = dict(
                held=captured,
                first=before,
                last=words(b, middle),
                parked_sales=sales,
                restored_sales=ask(b),
            )
    return dict(delays=delays, gates=gates)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates the archive.")
    panel = run(4)
    assert panel == run(6)
    raw = json.dumps(panel, separators=(",", ":"), sort_keys=True).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        len(panel["delays"]),
        "delayed meetings and four branch interventions reproduced at both widths",
    )
