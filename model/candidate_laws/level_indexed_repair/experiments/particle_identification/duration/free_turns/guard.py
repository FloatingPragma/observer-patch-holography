"""Cross the relay order and collect the signed past of W's report."""

import argparse
from hashlib import sha256
from itertools import groupby, product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "seal.py"))


def prefix(a, b):
    # Each hop needs an earlier issue. Keep a generous neighbourhood for
    # matching the actual prefixes. The reader fails on any missing issuer.
    sites = {a.bea}
    for _ in range(11):
        sites.update(int(v) for h in list(sites) for v in a.near[h] if v != a.sink)
    return {str(u): b.words(u).tobytes().hex() for u in sites}


def normalised(a, b, d):
    # D is the only receiver whose order we change. Compare all other
    # contact words literally, and D's actual payers within each intake.
    data = b.tape & 7
    i = int(b.start[d])
    for incoming, rows in groupby(b.words(d), lambda x: x % 8 >= 3):
        slots = [int(x) % 8 for x in rows]
        if incoming:
            payers = sorted(int(a.priority[d, k-3]) for k in slots)
            keys = sorted(a.near[d].tolist())
            data[i:i+len(slots)] = [3+keys.index(v) for v in payers]
        i += len(slots)
    assert i == b.start[d+1]
    result = sha256(memoryview(b.start).cast("B"))
    result.update(memoryview(data))
    return result.hexdigest()


def capture(a, sites, reverse):
    b = LAB["OPEN"]["P"].Settlement(a)
    while b.credit[a.bea] < 18 and not b.settled:
        b.advance(limit=1, reverse=reverse)
    assert b.credit[a.bea] == 18
    past = prefix(a, b)
    page = int(b.page[a.bea, 0])
    b.advance(reverse=reverse)
    return dict(LAB["LAB"]["evidence"](a, sites, b), past=past, page=page,
                traffic=normalised(a, b, a.bea-2))


def collect():
    records = {}
    for level in (2, 3, 4):
        rows = {}
        for left, right, altered, extra in product((0, 1), repeat=4):
            a, sites = LAB["prepare"](level, 0, left, right, True, 1477, True)
            if extra:
                assert a.active[14] and not a.mask[14]
                a.mask[a.sources[3]] = 0
                a.sources[3] = 14
                a.mask[14] = 8
            t = 2*4**level
            d = 2*t+1
            assert a.priority[d].tolist() == [0, 2*t+6, 4*t]
            if altered:
                a.priority[d] = [0, 4*t, 2*t+6]
                assert a.priority[d][1] > a.priority[d][2]
            row = capture(a, sites, False)
            assert capture(a, sites, True) == row
            rows[f"{left}/{right}/{altered}/{extra}"] = row
        print(level, flush=True)
        records[str(level)] = rows
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    LAB["LAB"]["archive"](HERE / "guard_order.json.gz", collect(), parser.parse_args().record)
