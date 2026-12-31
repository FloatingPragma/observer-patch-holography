"""Fresh whole spheres. Record the native books before decoding the missing payments."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
P, prepare = LAB["P"], LAB["prepare"]


def opening(level, seed, detour, first, spare):
    a = prepare(level, seed=seed)
    t = 2 * 4**level
    doors = {7: 4, 2: 7, 25: 2, 30: 25, 27: 30, 10: 27, 15: 10,
             t+19: t+28, t+28: t+31 if detour else t+5, t+31: t+24,
             t+24: t+3, t+3: t+6, t+6: t+5, t+5: 2, 12: first or 25}
    for h, omit in doors.items():
        a.hand[h] = (a.near[h].tolist().index(omit) + 1) % 3
        a.stock[h] = 1 if h % 2 else 4
    a.stock[12] = 3 if first else 4
    a.stock[7] += spare
    a.stock[4] = 5
    assert a.bea == 7
    return a, sorted({*doors, 0, 4, t+1, 2*t+1, 2*t+6, 2*t+3, 2*t+24})


def capture(a, sites, reverse, *, keep_endpoints=False):
    b = P.Settlement(a).advance(reverse=reverse)
    assert b.settled and (b.stock[a.active] == 1).all()
    digest = sha256()
    for array in (b.start, b.tape, b.page, b.front, b.known, b.direct, b.first,
                  b.offer, b.ack):
        digest.update(memoryview(array).cast("B"))
    row = dict(words={str(u): b.words(u)[:48].tobytes().hex() for u in sites},
               peer=b.front[0, :min(24, int(b.credit[0]))].tolist(),
               events=len(b.tape), sha256=digest.hexdigest())
    if keep_endpoints:
        row["ends"] = {str(u): dict(tape=b.words(u).tobytes().hex(),
                                    pages=b.page[u].tolist(), marks=b.known[u].tolist())
                       for u in (0, 7, 4)}
        for side, u in enumerate((0, 7)):
            row["ends"][str(u)]["peer"] = b.front[side, :int(b.credit[u])].tolist()
        row["paired"] = {s: getattr(b, s).tolist() for s in ("direct", "first", "offer", "ack")}
    return row


def collect():
    records = {}
    for level in (2, 3, 4):
        rows = {}
        t = 2 * 4**level
        for seed in (1477, 4129):
            for detour in (0, 1):
                for first in (0, 25, t+19, 15):
                    for spare in (0, 1):
                        a, sites = opening(level, seed, detour, first, spare)
                        key = f"{seed}/{detour}/{first}/{spare}"
                        rows[key] = capture(a, sites, False)
                        assert rows[key] == capture(a, sites, True)
            print(level, seed, len(rows), flush=True)
        chart = {str(h): [a.near[h].tolist(), a.priority[h].tolist()] for h in sites}
        records[str(level)] = dict(chart=chart, rows=rows)
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    path = HERE / "vacancy.json.gz"
    data = collect()
    if args.record:
        with path.open("xb") as file:
            file.write(gzip.compress(json.dumps(data, sort_keys=True).encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())
