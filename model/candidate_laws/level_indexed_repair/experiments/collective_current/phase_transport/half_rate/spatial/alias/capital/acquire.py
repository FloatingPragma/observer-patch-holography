"""Make fixed joint offers and keep the jobs and both ends of each payment."""

import ctypes
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = HERE.parents[2] / "independent_time"
Q = run_path(str(LAB / "read.py"))


def appointments(readers, circuits):
    return [(readers[j][0], circuits[j + 1][-2], readers[j][2]) for j in range(2)]


def purchase(kernel, parent, nodes, roles, bonus):
    import numpy as np

    bank = kernel["fork"](parent)
    view = kernel["View"](*(getattr(bank, k).ctypes.data for k in kernel["FIELDS"]))
    log = []
    start = bank.debit + bank.credit

    def act(w, grant=0):
        i = nodes[w]
        ops = np.asarray([-i - 1, grant] if grant else [i], dtype=np.int32)
        status = kernel["native"]().mounted(
            ctypes.byref(view),
            bank.a.sink,
            bank.a.bea,
            bank.front.shape[1],
            ops.ctypes.data,
            len(ops),
        )
        assert status in (0, 8)
        log.append([w, grant, int(status)])
        return status

    a, b, w = roles

    def buy(p):
        if act(p):
            assert not act(p, 1) and not act(p)

    if bonus is not None:
        assert not act(a, 1) and not act(b, 2 + bonus)
    for p in (a, a, b, b, b):
        buy(p)
    pending = act(b)
    buy(w)
    buy(w)
    if pending:
        assert not act(b), (roles, log)
    buy(w)
    changes = {
        int(2 * bank.a.names[i // 2] + i % 2): bank.words(i)[start[i] :].tobytes().hex()
        for i in np.flatnonzero(bank.debit + bank.credit != start)
    }
    assert sum(len(bytes.fromhex(v)) for v in changes.values()) == 18
    return [log, changes]


def run():
    src = run_path(str(LAB / "acquire.py"))
    raw = Q["load"]()
    rows = []
    extra = []
    for level in (202, 5):
        _, readers, circuits, chart, sites = Q["LAB"]["layout"](level)
        roles = appointments(readers, circuits)
        print(level, roles, flush=True)
        u, _, p, _ = readers[1]
        token = 3 + chart[u][1].index(p)
        for rev in (0, 1):
            for setting in map("".join, product("fo", repeat=3)):
                bank, nodes, early = src["prepare"](
                    level,
                    bool(rev),
                    chart,
                    sites,
                    circuits,
                    setting,
                    src["SP"]["RIG"]["TABLE"],
                )
                initial = [
                    [int(bank.stock[nodes[w]]), int(bank.hand[nodes[w]])]
                    for w in sorted(chart)
                ]
                start = bank.debit + bank.credit
                orig = raw[f"{level}/{rev}"][setting]
                assert orig[0] == early
                books, _ = Q["validate_release"](chart, circuits, setting, orig)

                def page(w):
                    i = nodes[w]
                    return bank.words(i)[start[i] :].tobytes()

                samples = []
                for k in range(1, Q["LAB"]["COUNT"][level] + 1):
                    while sum(x % 8 == token for x in page(u)) < k:
                        assert not bank.settled
                        bank.advance(limit=1, reverse=bool(rev))
                    assert all(books[w].startswith(page(w)) for w in chart)
                    offers = [
                        purchase(src["PRICE"]["K"], bank, nodes, group, bonus)
                        for group in roles
                        for bonus in (0, 1)
                    ]
                    extra.extend(
                        purchase(src["PRICE"]["K"], bank, nodes, group, None)
                        for group in roles
                    )
                    samples.append([[len(page(w)) for w in sorted(chart)], offers])
                bank.advance(reverse=bool(rev))
                assert bank.settled and all(books[w] == page(w) for w in chart)
                rows.append([level, rev, setting, initial, samples])
            print(level, rev, len(rows), flush=True)
    return [
        json.dumps(obj, sort_keys=True, separators=(",", ":")).encode()
        for obj in (rows, extra)
    ]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record-minimum"]):
        raise SystemExit(
            "Enable assertions. --record-minimum creates only the follow-up."
        )
    for name, data in zip(("jobs", "minimum"), run(), strict=True):
        path = HERE / (name + ".json.gz")
        if sys.argv[1:] and name == "minimum":
            with path.open("xb") as f:
                f.write(compress(data, mtime=0))
        assert decompress(path.read_bytes()) == data
        print(path.name, sha256(data).hexdigest())
