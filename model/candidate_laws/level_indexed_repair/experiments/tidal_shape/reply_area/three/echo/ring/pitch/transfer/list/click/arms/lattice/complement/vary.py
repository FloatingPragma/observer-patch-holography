"""Change the grant interval and reverse the order of the 36 test commands."""

from collections import Counter
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
U = run_path(str(HERE / "peer.py"))
B = U["OFFSET"]["B"]
P, C, E, IDS = (B[key] for key in ("P", "C", "E", "IDS"))
PULSES = tuple(
    g
    for i, j in (*B["READ"], *reversed(B["TEST"]))
    for g in ((i,), tuple(v for v in IDS if v != j))
) + ((8,),)


def tune(m, count=99):
    def due(pulses):
        counts = Counter()
        table = {u: [] for u in P["IDS"]}
        for j, g in enumerate(pulses, 1):
            for u in g:
                i = IDS.index(u)
                q = sum(E["K"][(i - r) % 6] * counts[v] for r, v in enumerate(IDS))
                table[u].append(m * j if u in (8, 23) else (30 * m * j + q) // 40)
            counts.update(g)
        return table

    P["simulate"].__globals__["thresholds"] = due
    n = (count + 1) * m
    for v in [P, P["simulate"].__globals__]:
        v.update(TURNS=n, BUDGET=3 * n + 3)
    C["payer"].__globals__["TURNS"] = n
    return n


def fresh(m):
    ticks = tune(m)
    M = run_path(str(HERE / "acquire.py"))
    M["A"]["P"].update(TURNS=ticks, BUDGET=3 * ticks + 3)
    swap = run_path(str(HERE.parent.parent / "register.py"))["SWAP"]
    api = M["A"]["N"], P, swap
    rows = []
    for pr in (False, True):
        app = M["A"]["apparatus"](pr)
        for plan in B["openings"]().values():
            b, _ = P["simulate"](plan, PULSES, pr)
            log = P["triggers"](b, pr, PULSES)
            assert len(log) == sum(map(len, PULSES))
            a, z = U["received"](b, pr)
            front = [[r for _, _, r in s] for s in (z, a)]
            U["register"](api, app, plan, pr, PULSES, log, b, front)
            rows.append([pr, plan, log, [u.hex() for u in b], front])
            if len(rows) % 20 == 0:
                print(m, len(rows), flush=True)
    return json.dumps(rows, separators=(",", ":")).encode()


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for m in (59, 83):
        if "--one" in sys.argv and f"--{m}" not in sys.argv:
            continue
        b = fresh(m)
        path = HERE / f"shift{m}.json.gz"
        if "--record" in sys.argv:
            with path.open("xb") as f:
                f.write(compress(b, compresslevel=5, mtime=0))
        assert b == decompress(path.read_bytes())
        print(m, sha256(b).hexdigest())
