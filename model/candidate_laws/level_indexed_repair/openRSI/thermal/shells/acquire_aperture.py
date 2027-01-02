"""Native single releases after the measured 1477 purchases. See APERTURE.md."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
HITS = (
    124,
    379,
    560,
    916,
    1029,
    1241,
    1455,
    1832,
    1971,
    1979,
    1983,
    2110,
    2114,
    2122,
    2259,
    2263,
    2271,
    2285,
    2404,
    2412,
    2416,
    2424,
    2563,
    2571,
    2575,
    2583,
    2722,
    2726,
    2734,
    2738,
    2746,
    2895,
    2903,
    2915,
    3068,
    3647,
    4429,
    4437,
    4439,
)
AFTER = (477, 900, 1336, 3104, 3285, 3468)
NAMES = ("north", "low", "inside")


def load():
    L = run_path(str(HERE / "load.py"))
    raw = decompress((HERE / "load.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == L["DIGEST"]
    sink, links, hand, inner, arrays, menu = L["PLAN"]["setup"]()
    return sink, links, hand, inner, arrays[9], menu, json.loads(raw)


def words(trials, name, after):
    [rows] = [r for size, key, r, _ in trials if key == name and size == 9]
    return {u: bytes.fromhex(text)[: None if after else n] for u, n, text in rows}


def acquire():
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import advance_reserved, reserve
    from engine import Settlement
    from opening import prepare

    sink, links, hand, _, loads, menu, stored = load()

    def pulse(bank, h, reverse):
        b = reserve(bank, [h])
        cut = b.debit + b.credit
        advance_reserved(b, [h], limit=0, reverse=reverse)
        u = h
        packets = []
        while u != sink and b.stock[u] == 2:
            v = links[u][b.hand[u]]
            packets.append([int(b.mask[u]), *b.known[u].tolist(), *b.page[u].tolist()])
            visits = 1 + int(b.progress[0] % 2 != u % 2)
            advance_reserved(b, limit=visits, reverse=reverse)
            assert b.stock[u] == 1
            u = v
        advance_reserved(b, reverse=reverse)
        assert b.settled and not b.remaining
        signed = [
            [int(v), b.words(int(v))[cut[v] :].tobytes().hex()]
            for v in np.flatnonzero(b.debit + b.credit > cut)
        ]
        return [h, signed, packets]

    data = []
    for rev, trials in stored:
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert a.sink == sink and a.bea == 5
        assert all(list(a.near[u]) == links[u] and a.hand[u] == hand[u] for u in links)
        stocks = a.stock.copy()
        stocks[sorted(loads)] = 0
        for reverse in (False, True):
            quiet = Settlement(replace(a, stock=stocks))
            quiet.advance(reverse=reverse)
            assert quiet.settled and not len(quiet.tape)
            rows = []
            for name in NAMES:
                bank = reserve(quiet, menu[name])
                advance_reserved(bank, menu[name], reverse=reverse)
                for after, sample in ((False, HITS), (True, AFTER)):
                    if after:
                        bank = reserve(bank, sorted(loads))
                        advance_reserved(bank, sorted(loads), reverse=reverse)
                    assert bank.settled and not bank.remaining
                    w = words(trials, name, after)
                    assert all(bank.words(u).tobytes() == w.get(u, b"") for u in links)
                    rows.append(
                        [name, after, [pulse(bank, h, reverse) for h in sample]]
                    )
                print(rev, reverse, name, flush=True)
            if reverse:
                assert data[-1] == [rev, rows]
            else:
                data.append([rev, rows])
    return data


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates only an absent archive.")
    raw = json.dumps(acquire(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    path = HERE / "aperture.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(path.read_bytes()) == raw
