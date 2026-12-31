"""Fresh level-indexed releases with full tapes for the joint clock check."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))


def capture(a, reverse):
    b = LAB["P"].Settlement(a).advance(reverse=reverse)
    assert b.settled and (b.stock[a.active] == 1).all()
    ids = [str(i) for i in range(a.sink) if a.active[i]]
    return dict(
        sites={k: [a.near[int(k)].tolist(), a.priority[int(k)].tolist(),
                   int(a.mask[int(k)]), b.words(int(k)).tobytes().hex()] for k in ids},
        sink=a.sink, partner=a.bea,
        fronts=[b.front[i, :int(b.credit[u])].tolist() for i, u in enumerate((0, a.bea))],
        pages=[b.page[u].tolist() for u in (0, a.bea)],
        fields={s: getattr(b, s).tolist() for s in ("direct", "first", "offer", "ack")},
    )


def collect():
    records = {}
    for key in (0, 26, 37, *range(9001, 9009)):
        if key < 100:
            a = LAB["prepare"](0, seed=267, stock=1)
            assert a.bea == 11 and a.hand[26] == 1 and a.hand[37] == 0
            a.hand[[0, 11]] = 0
            a.stock[[0, 11]] = 3
            if key:
                a.hand[key] = 2
        else:
            a = LAB["prepare"](1, seed=key)
        row = capture(a, False)
        assert capture(a, True) == row
        records[str(key)] = row
    return records


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    path = HERE / "exchange.json.gz"
    data = collect()
    if args.record:
        with path.open("xb") as file:
            file.write(gzip.compress(json.dumps(data, sort_keys=True).encode(), mtime=0))
    assert json.loads(gzip.decompress(path.read_bytes())) == data
    print(sha256(path.read_bytes()).hexdigest())
