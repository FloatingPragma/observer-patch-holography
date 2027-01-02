"""Reacquire the eight signed books with 8 and 19 as the two designated clocks."""

from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "phase_marks/five.py"))
T, C, U, IDS, EX = (F[i] for i in ("T", "C", "U", "IDS", "EX"))
OUT = HERE / "direct.json.gz"


def acquire():
    source = run_path(str(EX / "acquire.py"))
    A = source["A"]
    fund, Q, S = A["FUND"], T["Q"], T["S"]
    opts = S["F"]["read"]("fresh")[0][Q["CASE"]][-1]
    _, _, ways = S["setting"](opts)
    starts = {}
    settings = {
        p: A["R"]["SWAP"](A["R"]["A"]["apparatus"](p), 8, 19) for p in (False, True)
    }

    def run(row, plan, rev):
        pr, s, a, c, n, bits, log, raw = row[:8]
        app, idx = settings[pr]
        assert idx[8] == 0 and idx[19] == app.bea
        if (pr, a, rev) not in starts:
            starts[pr, a, rev] = S["prepare"](
                A, app, idx, opts, ways.index(3 if a else 10), True, rev
            )
        bank = starts[pr, a, rev]
        x, y = int(idx[19]), int(idx[40])
        todo = plan(s, a, c, n, bits)
        extras = {int(idx[u]): sum(v for _, v in seq) for u, seq in todo.items()}
        b = A["N"]["reserve"](bank, {x: 600, y: 600, **extras})
        fund(b, {x: 600}, limit=1 + (19 - int(b.progress[0])) % 2, reverse=rev)
        assert b.debit[x] == 3 and b.debit[y] == 0
        pay, grants = {y: 600}, []
        for step in range(2, 400):
            fund(b, pay, limit=1, reverse=rev)
            pay = {}
            for u in list(todo):
                i = int(idx[u])
                t, g = todo[u][0]
                if b.credit[i] >= t:
                    pay[i] = g
                    grants.append([u, len(b.words(i)), g])
                    todo[u].pop(0)
                    if not todo[u]:
                        del todo[u]
            if not todo:
                break
        assert not todo and grants == log
        fund(b, pay, limit=400 - step, reverse=rev)
        assert b.debit[x] == b.debit[y] == 600 and not b.remaining
        assert all(b.funding_log[int(idx[u]), j] == (g,) for u, j, g in log)
        assert raw == [b.words(int(idx[v])).tobytes().hex() for v in IDS]
        return b.front[1, : int(b.credit[x])].tolist()

    for name, rows, plan in (
        ("even", T["records"](), T["plan"]),
        ("further", C["records"](), T["plan"]),
        ("uneven", U["records"](T), U["H"]["orders"]),
    ):
        for row in rows:
            marks = run(row, plan, False)
            assert marks == run(row, plan, True)
            yield [name, *row[:6], marks]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = json.dumps(list(acquire()), separators=(",", ":")).encode()
    print(len(data), sha256(data).hexdigest(), flush=True)
    if "--record" in sys.argv and not OUT.exists():
        OUT.write_bytes(compress(data, mtime=0))
    assert decompress(OUT.read_bytes()) == data
