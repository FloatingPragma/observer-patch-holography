"""Fire one physical crossed probe at a catcher on a still-live two-source cut."""

import argparse
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
from runpy import run_path

import numpy as np


def acquire(width):
    base = Path(__file__).resolve().parent.parent
    ref = run_path(str(base / "acquire.py"))
    G, S = ref["G"], ref["S"]
    held = G["load"](base / "held.json.gz")
    worker_data = G["load"](base.parents[2] / "controls.json.gz")
    mesh, ids, _ = G["LAB"]["LAB"]["apparatus"](width)
    names = {i: h for h, i in ids.items()}
    ring, rim, paths = ref["SITES"][:6], ref["SITES"][6:12], ref["PATHS"]
    starts = list(product(range(3), repeat=6))
    flanks = {rim[j]: [v for v in S.chart(rim[j]) if v != ring[j]] for j in (2, 3)}
    controls = {"quiet": ref["A"]}
    reserved = set(ring + rim).union(*(set(x) for x in flanks.values()))
    rails = {}
    for j in (2, 3):
        for n, door in enumerate(flanks[rim[j]]):
            rail = [door]
            while len(rail) < 3:
                nxt = min(
                    v
                    for v in S.chart(rail[-1])
                    if v not in reserved and not S.drain(v // 2)
                )
                reserved.add(nxt)
                rail.append(nxt)
            rails[f"{j}/{n}"] = rail
            for length, start in enumerate(rail, 1):
                controls[f"{j}/{n}/{length}"] = start
    resident = np.zeros_like(mesh.stock)
    resident[[ids[h] for h in ring]] = 1
    for donors in flanks.values():
        resident[[ids[h] for h in donors]] = 1
    opening = np.zeros_like(mesh.hand)
    for j, c in enumerate(rim):
        opening[ids[c]] = S.chart(c).index(paths[j][1])
    for c, donors in flanks.items():
        for h in donors:
            opening[ids[h]] = S.chart(h).index(c)
    for rail in rails.values():
        for home, previous in zip(rail[1:], rail):
            resident[ids[home]] = 1
            opening[ids[home]] = S.chart(home).index(previous)
    assert set(ring).isdisjoint(h for x in flanks.values() for h in x)
    assert not resident[ids[ref["A"]]]
    mask = np.zeros_like(mesh.mask)

    def funded(bank, homes):
        gates = [ids[h] for h in homes]
        child = S.reserve(bank, gates)
        return S.advance_reserved(child, gates, limit=0)

    def words(bank, prefix=None):
        counts = bank.credit + bank.debit
        if prefix is None:
            prefix = np.zeros_like(counts)
        answer = {}
        for i in np.flatnonzero(counts > prefix):
            book = bank.words(i)[prefix[i] :]
            assert max(book) < 6
            answer[names[i]] = [
                names[bank.near[i, x]] if x < 3 else -names[bank.priority[i, x - 3]]
                for x in book
            ]
        return answer

    def cut(bank, w, waiting=None):
        while bank.credit[ids[w]] < 2:
            if bank.settled:
                assert waiting is not None
                bank = funded(bank, [waiting])
                waiting = None
            bank.advance(limit=1)
        assert bank.credit[ids[w]] == 2
        return bank, waiting

    result = {}
    for key, archive in held.items():
        n, axis = map(int, key.split("/"))
        u, v = ring[axis], ring[axis + 3]
        w = ring[worker_data[key][0]["worker"]]
        for priority in (0, 1):
            order = mesh.priority.copy()
            if priority:
                ii = [ids[h] for h in ring]
                order[ii] = order[ii, ::-1]
            hand = opening.copy()
            hand[[ids[h] for h in ring]] = starts[n]

            def new(supplies, chosen=hand):
                stock = resident.copy()
                for h in supplies:
                    stock[ids[h]] += 1
                return S.Settlement(
                    replace(
                        mesh, stock=stock, hand=chosen.copy(), priority=order, mask=mask
                    )
                )

            joint, _ = cut(new([u, v]), w)
            assert joint.stock[ids[w]] == 3 and joint.debit[ids[w]] == 0
            assert all(joint.credit[ids[h]] == 0 for h in rim)
            assert np.array_equal(
                joint.stock, resident + 2 * (np.arange(len(resident)) == ids[w])
            )
            incoming = [-h for h in words(joint)[w]]
            assert len(incoming) == len(set(incoming)) == 2 and set(incoming) <= set(
                ring
            )
            # Actual deliveries through both of the original meeting's inlets.
            # Each original payment advances its payer one door. Undo the two
            # last issues to let the fresh donors actually make those payments.
            aligned = hand.copy()
            for home, book in words(joint).items():
                aligned[ids[home]] = (aligned[ids[home]] + sum(x > 0 for x in book)) % 3
            for h in incoming:
                door = S.chart(h).index(w)
                assert aligned[ids[h]] == (door + 1) % 3
                aligned[ids[h]] = door
            replacement, _ = cut(new(incoming, aligned), w)
            for k in ("stock", "hand", "mask"):
                assert np.array_equal(getattr(joint, k), getattr(replacement, k))
            assert joint.progress[0] % 2 == replacement.progress[0] % 2
            assert joint.progress[1] == replacement.progress[1] == 0
            assert words(joint)[w] == words(replacement)[w]
            arms = {
                "joint": (joint, None),
                "fresh inlets": (replacement, None),
                "L first": cut(new([u]), w, v),
                "R first": cut(new([v]), w, u),
                "empty": (new([]).advance(), None),
            }
            unchanged = new(incoming)
            while not unchanged.settled and unchanged.credit[ids[w]] < 2:
                unchanged.advance(limit=1)
            same_inlets = bool(
                words(unchanged).get(w, []) == words(joint)[w]
                and unchanged.stock[ids[w]] == 3
            )
            if same_inlets:
                arms["fresh unchanged"] = (unchanged, None)
            panel = {}
            for mode, (op, waiting) in arms.items():
                before = op.credit + op.debit
                readings = {}
                for drive, donor in controls.items():
                    bank = funded(op, [donor])
                    bank.advance()
                    if waiting is not None:
                        bank = funded(bank, [waiting]).advance()
                    assert bank.settled and not bank.stock[mesh.sink]
                    suffix = words(bank, before)
                    assert ref["A"] not in suffix
                    if mode == "joint" and drive == "quiet":
                        old = archive[str(priority)]["cases"]["recorded/together"][
                            "source"
                        ]["words"]
                        assert {
                            names[i]: tuple(bank.words(i))
                            for i in np.flatnonzero(bank.credit + bank.debit)
                        } == {
                            int(h): tuple(x % 8 for x in bytes.fromhex(t))
                            for h, t in old.items()
                        }
                    if mode == "fresh inlets":
                        assert suffix == panel["joint"]["reports"][drive]
                    readings[drive] = suffix
                panel[mode] = {
                    "opening": words(op),
                    "reports": readings,
                    "pending": waiting,
                }
            calibrated = [names[i] for i in np.flatnonzero(hand != aligned)]
            result[f"{key}/{priority}"] = {
                "witness": w,
                "replacement_door_changes": calibrated,
                "unchanged_cut": words(unchanged),
                "unchanged_witness": same_inlets,
                "data": panel,
            }
    return {
        "ring": ring,
        "rim": rim,
        "flanks": flanks,
        "rails": rails,
        "records": result,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--width", type=int, required=True, choices=(8, 10))
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions.")
    data = acquire(args.width)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = Path(__file__).with_name("live.json.gz")
    if args.write:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(len(data["records"]), "live cuts reproduced")
