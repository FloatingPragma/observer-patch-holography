"""Native two-branch appointment followed by two independent purchases."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
OLD = run_path(str(HERE.parent / "acquire.py"))
LAB, LAW, PROBE = (OLD[k] for k in ("LAB", "S", "PROBE"))
g = run_path(str(HERE / "guides.py"))
SHORT, LONG, JOBS, S, N, F, P, Q, K = (
    g[k] for k in ("SHORT", "LONG", "JOBS", "S", "N", "F", "P", "Q", "K")
)
B, E = SHORT[0], SHORT[-1]


def take(width):
    mesh, ids, _ = LAB["apparatus"](width)
    names = {i: u for u, i in ids.items()}
    names[mesh.sink] = names[-1] = None
    charts = {}

    def attempt(bank, u):
        snap = PROBE["counts"](bank)
        status = int(PROBE["mounted"](bank, [ids[u]]))
        return [u, status, PROBE["delta"](bank, snap)]

    def deposit(bank, us):
        jj = [ids[u] for u in us]
        bank = LAW.reserve(bank, jj)
        LAW.advance_reserved(bank, jj, limit=0)
        return bank

    def words(bank):
        out = {}
        for i in np.flatnonzero(bank.credit + bank.debit):
            u = names[i]
            out[str(u)] = bank.words(i).tobytes().hex()
            charts[str(u)] = [
                list(map(int, LAW.chart(u))),
                [names.get(j) for j in mesh.priority[i]],
            ]
        return out

    def shot(side, swap, dose, timing, mode):
        stock = np.zeros_like(mesh.stock)
        hand = np.zeros_like(mesh.hand)

        def face(u, v):
            hand[ids[u]] = LAW.chart(u).index(v)

        for path, (merge, c, w) in zip((SHORT, LONG), JOBS):
            mid = path.index(merge)
            for u in path[1:-1]:
                stock[ids[u]] = 1
            for j in range(1, mid):
                face(path[j], path[j + 1])
            for j in range(mid + 1, len(path) - 1):
                face(path[j], path[j - 1])
            face(merge, c)
            face(c, w)
        face(B, (LONG if swap else SHORT)[1])
        face(E, (SHORT if swap else LONG)[-2])
        face(S, (N, E, B)[side])
        face(N, F)
        face(P, F)
        face(F, Q if mode == "divert" else N)
        assert list(LAW.chart(N)) == [F, K, S]
        assert list(LAW.chart(S))[(list(LAW.chart(S)).index(N) + 1) % 3] == B
        stock[[ids[S], ids[P]]] = 1
        bank = LAW.Settlement(
            replace(mesh, stock=stock, hand=hand, mask=np.zeros_like(mesh.mask))
        ).advance()
        assert bank.settled and not words(bank)
        grants = [P, N] + ([] if mode == "substitute" else [S] * dose)
        bank = deposit(bank, grants)
        actions = []

        def pay(u):
            z = attempt(bank, u)
            actions.append(z)
            return z[1] == 0

        sequence = ((N, B, E), (E, N, B), (B, E, N))[side][:dose]
        for k in range(4):
            if k == timing:
                pay(P)
            if k == 3:
                break
            if mode == "substitute" and k < len(sequence):
                bank = deposit(bank, [sequence[k]])
            else:
                pay(S)
            pay(N)
        prefix = words(bank)
        assert all(str(c) not in prefix for _, c, _ in JOBS)
        before = int(bank.credit[ids[N]])
        pay(F)
        if bank.credit[ids[N]] > before:
            bank = deposit(bank, [N])
            pay(N)
            old = int(bank.credit[ids[S]])
            pay(N)
            assert bank.credit[ids[S]] == old + 1
            bank = deposit(bank, [S, S])
            assert all(pay(S) for _ in range(3))
        released = words(bank)
        bank.advance()
        assert bank.settled and not bank.stock[mesh.sink]
        completed = words(bank)
        bids = {}
        for i, j in ((1, 1), (1, 2), (2, 1), (2, 2)):
            cs = [v for _, v, _ in JOBS]
            fork = deposit(bank, [cs[0]] * i + [cs[1]] * j)
            bids[f"{i}/{j}"] = [attempt(fork, u) for u in cs]
            words(fork)
        return {
            "source": actions,
            "early": prefix,
            "release": released,
            "clear": completed,
            "bids": bids,
        }

    rows = {}
    for side in range(3):
        for swap in (0, 1):
            menu = [(j, 1, "source") for j in range(4)] + [
                (2, t, "source") for t in (0, 3)
            ]
            menu += [(2, 1, "substitute"), (2, 1, "divert")]
            if side == 2:
                menu = [(j, 1, "source") for j in range(4)]
            for dose, timing, mode in menu:
                case = (side, swap, dose, timing, mode)
                rows["/".join(map(str, case))] = shot(*case)
    return {"chart": charts, "rows": rows}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Use assertions. --record creates a missing archive.")

    def pack(w):
        return json.dumps(take(w), sort_keys=True, separators=(",", ":")).encode()

    raw = pack(6)
    assert raw == pack(8)
    p = HERE / "books.json.gz"
    if sys.argv[1:] and not p.exists():
        with p.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
