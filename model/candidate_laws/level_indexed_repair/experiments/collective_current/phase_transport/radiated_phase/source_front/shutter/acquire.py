"""Hold the final funded payment of one visit; buy that job one visit later."""

from copy import deepcopy
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE.parent / "acquire.py"))
RIG = F["RIG"]
PAY = F["PAY"]
ORIGINAL = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
TARGET, CLOCK, SOURCE = 63159, 63156, 65180
PRIMARY = "44/47/0/0"
WIDE = "68/75/0/1"


def original(key, late):
    return ORIGINAL[key][f"both/8/{late}"]


def candidates(key, late):
    row = original(key, late)
    for u, issue, v, _ in reversed(row["witnesses"]["bit"][str(TARGET)]):
        w = bytes.fromhex(row["books"][str(u)]["book"])
        yield u, sum(x % 8 < 3 for x in w[:issue]), v


def run(key, late, gate, mode, arm="both", bit=8):
    width, collar, reverse, delay = map(int, key.split("/"))
    template, coord = F["opening"](width, collar)
    b = deepcopy(template)
    assert not np.any(b.mask) and not np.any(b.page)
    ix = {int(n): j for j, n in enumerate(b.a.names)}

    def index(u):
        return 2 * ix[u // 2] + u % 2

    def name(i):
        return 2 * int(b.a.names[i // 2]) + int(i % 2) if i < b.a.sink else None

    def turn():
        b.advance(limit=1, reverse=bool(reverse))

    def length(i):
        return int(b.credit[i] + b.debit[i])

    src = index(SOURCE)
    src_clock = 3 + list(b.priority[src]).index(index(65183))
    if delay:
        while src_clock not in b.words(src):
            turn()
    start = length(src)
    enter = int(b.debit[src])
    prep = []
    for side in RIG["ARMS"][arm]:
        path = RIG["PATHS"][side]
        if bit:
            b.mask[coord[path[0]]] = 1 << side
        for x in path[:-1]:
            prep.append(PAY(b, coord[x]))
    origin = None

    def write():
        nonlocal origin
        assert bit and not np.any(b.mask & bit)
        origin = [int(b.debit[src]), int(b.credit[src])]
        b.mask[src] |= bit

    if bit and not late:
        write()
    u, wanted, v = gate
    g, t = index(u), index(v)
    event = None
    pending = False
    needed = {
        src,
        index(65183),
        index(TARGET),
        index(CLOCK),
        g,
        t,
        *(coord[x] for path in RIG["PATHS"] for x in path),
    }
    needed.update(int(i) for i in b.near[index(TARGET)])
    for _ in range(52 - int(b.progress[0])):
        active = int(b.progress[0]) % 2 == g % 2
        available = int(b.stock[g]) - 1
        count = max(0, min(3, available))
        old = int(b.debit[g])
        trigger = event is None and active and old < wanted <= old + count
        if trigger:
            slot = (int(b.hand[g]) + wanted - old - 1) % 3
            event = dict(
                qualified=(
                    wanted == old + count == old + available
                    and int(b.near[g, slot]) == t
                ),
                before=[length(g), length(t)],
                stock=int(b.stock[g]),
                hand=int(b.hand[g]),
                count=count,
                slot=slot,
            )
        if trigger and event["qualified"]:
            ref = deepcopy(b)
            ref.advance(limit=1, reverse=bool(reverse))
            refg, reft = event["before"]
            event["open"] = [
                ref.words(g)[refg:].tobytes().hex(),
                ref.words(t)[reft:].tobytes().hex(),
            ]
            b.stock[g] -= 1
            b.stock[b.a.sink] += 1
            if mode == "restore":
                b.stock[g] += 1
                b.stock[b.a.sink] -= 1
            else:
                assert mode == "delay"
            turn()
            event["gated"] = [
                b.words(g)[refg:].tobytes().hex(),
                b.words(t)[reft:].tobytes().hex(),
            ]
            lost = int(mode == "delay")
            de = ref.debit - b.debit
            cr = ref.credit - b.credit
            assert np.count_nonzero(de) == np.count_nonzero(cr) == lost
            assert int(de[g]) == int(cr[t]) == lost
            event["next_cut"] = [length(g), length(t)]
            pending = bool(lost)
        elif pending:
            turn()
            event["intervening"] = [
                b.words(i)[j:].tobytes().hex()
                for i, j in zip((g, t), event["next_cut"])
            ]
            b.stock[b.a.sink] -= 1
            b.stock[g] += 1
            event["reopen_cut"] = [length(g), length(t)]
            event["paid"] = PAY(b, g)
            assert tuple(map(int, event["paid"][:2])) == (u, v)
            assert event["paid"][4] == wanted
            pending = False
        else:
            turn()
        if bit and late and origin is None and b.debit[src] > enter:
            write()
    assert not pending
    return dict(
        gate=gate,
        event=event,
        source=[start, origin],
        prep=prep,
        books={
            name(i): {
                "book": b.words(i).tobytes().hex(),
                "doors": [name(j) for j in b.near[i]],
                "inlets": [name(j) for j in b.priority[i]],
            }
            for i in needed
        },
    )


def main(record, cross=False):
    reader = run_path(str(HERE / "read.py"))
    data = {"screen": {}, "held": {}}
    if cross:
        fixed = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
        for group, held in fixed["held"].items():
            key, late = group.rsplit("/", 1)
            gate = held["delay/both/8"]["gate"]
            data["held"][group] = {
                f"{mode}/{bit}": run(key, 1 - int(late), gate, mode, "both", bit)
                for mode in ("restore", "delay")
                for bit in (8, 16)
            }
        save(data["held"], "crossed.json.gz", record)
        return
    for late in (0, 1):
        base = original(PRIMARY, late)
        rows = []
        for gate in candidates(PRIMARY, late):
            shot = run(PRIMARY, late, gate, "delay")
            rows.append(shot)
            if shot["event"] and shot["event"]["qualified"]:
                print(late, gate, reader["score"](base, shot), flush=True)
        data["screen"][str(late)] = rows
        winner = reader["best"](base, rows)
        if winner is None:
            continue
        own, _, peer = winner
        for key in (PRIMARY, "68/75/0/0", WIDE):
            gate = next(g for g in candidates(key, late) if (g[0], g[2]) == (own, peer))
            group = {}
            for mode in ("restore", "delay"):
                for arm, bit in (
                    ("both", 8),
                    ("both", 16),
                    ("blank", 0),
                    ("left", 0),
                    ("right", 0),
                ):
                    group[f"{mode}/{arm}/{bit}"] = run(key, late, gate, mode, arm, bit)
            data["held"][f"{key}/{late}"] = group
            print("held", key, late, gate, flush=True)
    save(data, "books.json.gz", record)


def save(data, filename, record):
    payload = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / filename
    if record and not path.exists():
        path.write_bytes(gzip.compress(payload, mtime=0))
    assert gzip.decompress(path.read_bytes()) == payload


if __name__ == "__main__":
    assert __debug__ and set(sys.argv[1:]) <= {"--record", "--cross"}
    main("--record" in sys.argv, "--cross" in sys.argv)
