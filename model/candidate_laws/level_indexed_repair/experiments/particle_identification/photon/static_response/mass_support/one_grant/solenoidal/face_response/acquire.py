"""Price seven adjacent physical faces on the eight fixed one-grant exposures."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
BENCH, S, SERVICE = (LAB[k] for k in ("BENCH", "S", "SERVICE"))
ROOTS = run_path(str(HERE.parents[1] / "read.py"))["roots"]


def measure(width):
    def load(path):
        with gzip.open(path) as f:
            return json.load(f)

    parent = load(HERE.parent / "books.json.gz")
    prior = load(BENCH["STATIC"] / "books.json.gz")
    old = load(HERE.parents[1] / "level202.json.gz")
    mesh, ids, _ = BENCH["API"]["LAB"]["apparatus"](width)
    names = old["names"]
    ring = names[:6]
    motor, clock = names[12], names[6]
    back = {v: u for u, v in ids.items()}

    def face(u, v):
        path = [u, v]
        while len(path) < 12:
            prev, tip = path[-2:]
            edge = S.chart(tip)
            nxt = edge[(edge.index(prev) + 1) % 3]
            if nxt == u:
                break
            path.append(nxt)
        assert len(path) == 6
        return path

    faces = [ring] + [face(ring[(i + 1) % 6], v) for i, v in enumerate(ring)]
    rim = sorted(set().union(*faces))
    assert len(rim) == 24 and all(not S.drain(v // 2) for v in rim)
    stock = np.zeros_like(mesh.stock)
    stock[[ids[v] for v in prior["sites"]]] = 1
    hand = np.zeros_like(mesh.hand)
    hand[[ids[u] for u in names[:12]]] = prior["initial"]
    mesh = replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
    roots = ROOTS()
    pool = {}
    charts = {}

    def record(u):
        j = ids[u]
        physical = list(S.chart(u))
        incoming = [back[int(v)] for v in mesh.priority[j] if v >= 0]
        assert set(incoming) == {v for v in physical if not S.drain(v // 2)}
        charts[u] = [physical, incoming]

    def sense(b):
        readings = []
        for u in rim:
            j = ids[u]
            a = S.reserve(b, {j: 2})
            S.advance_reserved(a, {j: 2}, limit=0)
            assert SERVICE["mounted"](a, [j]) == 0
            side = int(a.words(j)[-1])
            dest = S.chart(u)[side]
            record(u)
            if a.near[j, side] == mesh.sink:
                assert S.drain(dest // 2)
                readings.append([side, None])
            else:
                assert int(a.near[j, side]) == ids[dest]
                record(dest)
                readings.append([side, int(a.words(ids[dest])[-1])])
        return pool.setdefault(json.dumps(readings, separators=(",", ":")), len(pool))

    def tape(b, base):
        out = {}
        for j in np.flatnonzero(b.credit + b.debit - base):
            u = back[int(j)]
            record(u)
            out[u] = b.words(j)[base[j] :].tobytes().hex()
        return out

    def run(row):
        opening = row["opening"]
        tick = row["admit_tick"]
        for i, u in enumerate(ring):
            hand[ids[u]] = (S.chart(u).index(ring[(i - 1) % 6]) + roots[opening][i]) % 3
        b = S.Settlement(replace(mesh, hand=hand.copy())).advance()
        b = S.reserve(b, {ids[motor]: 48, ids[ring[0]]: 1})
        S.advance_reserved(b, {ids[motor]: 48}, limit=0)
        while not b.credit[ids[clock]]:
            assert SERVICE["mounted"](b, [ids[motor]]) == 0
        base = b.credit + b.debit
        run = [dict(tickets=tape(b, np.zeros_like(b.credit)), faces=sense(b))]
        for n in range(1, 14):
            if n == tick:
                S.advance_reserved(b, {ids[ring[0]]: 1}, limit=0)
            if n >= tick:
                (u,) = [v for v in ring if b.stock[ids[v]] > 1]
                assert SERVICE["mounted"](b, [ids[u]]) == 0
            assert SERVICE["mounted"](b, [ids[motor]] * 3) == 0
            run.append(dict(tickets=tape(b, base), faces=sense(b)))
            base = b.credit + b.debit
        assert (
            SERVICE["mounted"](b, [ids[motor]] * (48 - int(b.debit[ids[motor]]))) == 0
        )
        run.append(dict(tickets=tape(b, base), faces=sense(b)))
        # Reconstruct the closing resources and ready doors from the recorded
        # issues, receipts and grant orders, without copying microscopic state.
        loads = stock.copy()
        loads[ids[motor]] += 48
        loads[ids[ring[0]]] += 1
        closed_hands = hand.copy()
        for cut in run:
            for u, raw in cut["tickets"].items():
                for k in bytes.fromhex(raw):
                    if k < 3:
                        loads[ids[u]] -= 1
                        closed_hands[ids[u]] = (closed_hands[ids[u]] + 1) % 3
                    else:
                        loads[ids[u]] += 1
        shadow = S.Settlement(replace(mesh, stock=loads, hand=closed_hands))
        canonical = closed_hands.copy()
        for i, u in enumerate(ring):
            canonical[ids[u]] = S.chart(u).index(names[6 + i])
        restored = S.Settlement(replace(mesh, stock=loads.copy(), hand=canonical))
        # Without science the independently registered clock still pays every
        # one of its 48 orders. Leave each opening's ring doors as enrolled.
        dark = S.Settlement(
            replace(mesh, stock=stock.copy(), hand=hand.copy())
        ).advance()
        dark = S.reserve(dark, {ids[motor]: 48})
        S.advance_reserved(dark, {ids[motor]: 48}, limit=0)
        assert SERVICE["mounted"](dark, [ids[motor]] * 48) == 0
        dark_history = tape(dark, np.zeros_like(dark.credit))
        dark = S.reserve(dark, {})
        watch = ids[32670725]

        def release(bank):
            start = bank.credit + bank.debit
            result = [dict(faces=sense(bank))]
            credit = int(bank.credit[watch])
            for x in (1, 2):
                while bank.credit[watch] < credit + x:
                    assert not bank.settled
                    bank.advance(limit=1)
                assert bank.credit[watch] == credit + x
                result.append(dict(tickets=tape(bank, start), faces=sense(bank)))
                start = bank.credit + bank.debit
            bank.advance()
            assert bank.settled
            result.append(dict(tickets=tape(bank, start), faces=sense(bank)))
            return result

        late = {
            k: release(bank)
            for k, bank in (
                ("actual", S.reserve(b, {})),
                ("same", shadow),
                ("common", restored),
                ("dark", dark),
            )
        }
        assert late["actual"] == late["same"]
        return dict(opening=opening, cuts=run, reopened=late, dark_history=dark_history)

    arms = [[run(row) for row in group] for group in parent["ensemble"]]
    return dict(
        rim=rim,
        faces=faces,
        reports=[json.loads(x) for x in pool],
        chart=charts,
        arms=arms,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    data = measure(8)
    assert data == measure(10)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(
        "All seven paid faces reproduced on the eight exposures, on both physical collars."
    )
