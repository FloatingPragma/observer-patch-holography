"""Price A's work on untouched half-service cuts or locally reproduced word prefixes."""

import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
SRC, RIG = LAB["SRC"], LAB["LAB"]
TOOLS = run_path(
    str(
        SRC["LAW"]
        / "experiments/particle_identification/energy/rest_pair/optical_x/common_radar/acquire.py"
    )
)


def buy(opened, u):
    r = TOOLS["fork"](opened)
    view = TOOLS["View"](*(getattr(r, k).ctypes.data for k in TOOLS["FIELDS"]))

    def name(i):
        return int(2 * r.a.names[i // 2] + i % 2)

    def act(*ops):
        data = np.asarray(ops, dtype=np.int32)
        return TOOLS["native"]().mounted(
            ctypes.byref(view),
            r.a.sink,
            r.a.bea,
            r.front.shape[1],
            data.ctypes.data,
            len(data),
        )

    old = r.credit + r.debit
    bids = []
    for _ in range(12):
        k = act(u)
        assert k in (0, 8)
        bids.append(int(k == 8))
        if k:
            assert act(-u - 1, 1, u) == 0
    return dict(
        bids=bids,
        books={
            str(name(i)): r.words(i)[old[i] :].tobytes().hex() for i in (u, *r.near[u])
        },
    )


def campaign(desc, arm):
    level = 202
    table = RIG["TABLE"]
    b, ids, _ = SRC["PROBE"]["prepare"](
        SRC["TEMPLATE"],
        (level, 0, desc, 0),
        False,
        changes=(),
        hands=tuple(tuple(h for h, _ in lane) for lane in table),
        counts=tuple(n for _, n in table[0]),
    )
    u = ids[RIG["ORBIT"][0]]
    early = []
    for p in RIG["ARMS"][arm]:
        for j in (-2, -1):
            early.append(SRC["PAY"](b, ids[RIG["ORBIT"][(p + j) % 8]]))
    opening = buy(b, u)
    old = b.credit + b.debit
    reference = json.loads(
        gzip.decompress((HERE.parent / "books.json.gz").read_bytes())
    )[f"202/0/{int(desc)}/0"][arm]
    assert early == reference["early"]

    def name(i):
        return int(2 * b.a.names[i // 2] + i % 2)

    chart = {
        str(name(i)): [[name(k) for k in arr[i]] for arr in (b.near, b.priority)]
        for i in (u, *b.near[u])
    }
    events = []
    while len(events) < 8:
        assert not b.settled
        before = TOOLS["fork"](b)
        n = len(b.words(u))
        b.advance(limit=1)
        burst = b.words(u)[n:]
        for j, actual in enumerate(burst):
            op = int(actual) % 8
            index = int(b.near[u, op] if op < 3 else b.priority[u, op - 3])
            if name(index) not in (65157, 65171):
                continue
            if not events and (op < 3 or name(index) != 65157):
                continue
            inside = j + 1 != len(burst)
            r = TOOLS["fork"](before) if inside else b
            mounted = []
            if inside:
                for code in burst[: j + 1]:
                    op = int(code) % 8
                    if op < 3:
                        mounted.append(SRC["PAY"](r, u))
                        assert mounted[-1] and mounted[-1][2] == code
                    else:
                        payer = int(r.priority[u, op - 3])
                        for _ in range(3):
                            ticket = SRC["PAY"](r, payer)
                            assert ticket
                            mounted.append(ticket)
                            if int(ticket[1]) == name(u):
                                assert ticket[3] == code
                                break
                        else:
                            raise AssertionError("missing admitted clock payer")
            cut = n + j + 1
            assert r.words(u).tobytes() == b.words(u)[:cut].tobytes()
            events.append(
                dict(
                    cut=int(cut - old[u]),
                    end=int(n + len(burst) - old[u]),
                    prefix=r.words(u)[old[u] :].tobytes().hex(),
                    mounted=mounted,
                    jobs=buy(r, u),
                )
            )
            if len(events) == 8:
                break
    b.advance()
    assert b.settled and all(
        b.words(i)[old[i] :].tobytes().hex() == reference["books"][str(name(i))]
        for i in (u, *b.near[u])
    )
    return dict(chart=chart, initial=opening, events=events)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {
        f"{int(desc)}/{s}": campaign(desc, s)
        for desc in (False, True)
        for s in ("first", "opposite")
    }
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    f = HERE / "books.json.gz"
    if sys.argv[1:] and not f.exists():
        f.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(f.read_bytes()) == raw
