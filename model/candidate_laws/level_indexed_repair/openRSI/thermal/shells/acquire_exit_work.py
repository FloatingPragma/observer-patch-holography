"""Collect one-unit payment books and first exits. See EXIT_PLAN.md."""

from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "aperture.py"))
A = LAB["A"]
PLAN = "20098afddeb354c25d68c7b4e0a53131a577cb1ae5da6c6c66ee442d28322144"
PATH = HERE / "exit_work.json.gz"
STARTS = (1739, 1574, 1350, 1852)
N = 256


def pairs(bank, cut, links, u):
    """Lossless interleaving of the signed suffixes for one mobile unit."""
    import numpy as np

    ends = bank.debit + bank.credit
    streams = {
        int(v): iter(bank.words(int(v))[cut[v] :].tobytes())
        for v in np.flatnonzero(ends > cut)
    }
    result = bytearray()
    while (k := next(streams.get(u, iter(())), None)) is not None:
        assert k % 8 < 3
        u = links[u][k % 8]
        r = next(streams[u])
        assert 3 <= r % 8 < 6
        result.extend((k, r))
    assert len(result) == int((ends - cut).sum())
    return result.hex()


PAIR_PLAN = "a4b64ca448a4a9ae53965c94c592b8de513d98a238980faa772df4250cf8a861"
PAIR_PATH = HERE / "exit_pairs.json.gz"
MORE = (128, 304, 132, 204, 212, 568, 161, 499, 167, 495, 426, 208, 302, 267, 365, 2784)


SIX_PLAN = "cf6b2e6465702b2c5ce7ccb14163202716e9d7eda595b6ddb0a1e9f43fdee3b1"
SIX_PATH = HERE / "six_exits.json.gz"
CENTRES = (1120, 1334, 1342, 1576)


def regions(links):
    g = run_path(str(HERE / "contact_chart.py"))
    chart, _ = g["chart"](links, 1338, 22)

    def disk(c, r):
        return {
            u for u in chart if g["norm"](g["add"](chart[u], chart[c], -1)) <= r * r
        }

    return [disk(c, 13) for c in CENTRES], disk(1338, 15)


def arms(u, links):
    ring = sorted({w for v in links[u] for w in links[v]} - {u})
    assert len(ring) == 6
    spread = [u] * 3 + ring
    return [[u] * 9, spread, spread[::-1], spread[:-1] + [u]]


def acquire(extra=False, six=False):
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import advance_reserved, reserve
    from engine import Settlement
    from opening import prepare

    assert sha256((HERE / "EXIT_PLAN.md").read_bytes()).hexdigest() == PLAN
    sink, links, hand, _, loads, menu, stored = A["load"]()
    disks, _ = LAB["regions"](links)
    starts = STARTS
    if extra:
        assert sha256((HERE / "PAIR_PLAN.md").read_bytes()).hexdigest() == PAIR_PLAN
        disks = disks[:1]
        starts = MORE
    if six:
        assert sha256((HERE / "SIX_PLAN.md").read_bytes()).hexdigest() == SIX_PLAN
        disks, large = regions(links)
    data = []
    for rev, trials in stored:
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert sink == a.sink and all(
            list(a.near[u]) == links[u] and a.hand[u] == hand[u] for u in links
        )
        stocks = a.stock.copy()
        stocks[sorted(loads)] = 0
        for reverse in (False, True):
            quiet = Settlement(replace(a, stock=stocks))
            quiet.advance(reverse=reverse)
            assert quiet.settled and not len(quiet.tape)
            low = reserve(quiet, menu["low"])
            advance_reserved(low, menu["low"], reverse=reverse)
            before = A["words"](trials, "low", False)
            assert low.settled and not low.remaining
            assert all(low.words(u).tobytes() == before.get(u, b"") for u in links)
            cut = low.debit + low.credit
            zero = np.zeros_like(cut)

            def series(disk, sequence):
                rim = {v for w in disk for v in links[w]} - disk
                assert sink not in rim
                next_hand = low.hand
                pulses = []
                for h in sequence:
                    assert h in disk
                    full = a.stock.copy()
                    full[sorted(rim)] = 0
                    full[h] += 1
                    b = Settlement(replace(a, stock=full, hand=next_hand))
                    b.advance(reverse=reverse)
                    assert b.settled
                    pulses.append(pairs(b, zero, links, h))
                    next_hand = b.hand
                return pulses

            rows = []
            for u in starts:
                serial = ""
                if not extra and not six:
                    b = reserve(low, [u])
                    advance_reserved(b, [u], reverse=reverse)
                    assert b.settled and not b.remaining
                    serial = pairs(b, cut, links, u)
                experiments = []
                for disk in disks:
                    if u not in disk:
                        assert six
                        experiments.append([])
                    else:
                        experiments.append(series(disk, [u] * N))
                if six:
                    experiments.extend(series(large, seq) for seq in arms(u, links))
                print(
                    rev,
                    reverse,
                    u,
                    len(serial) // 4,
                    [sum(map(len, r)) // 4 for r in experiments],
                    flush=True,
                )
                rows.append([u, serial, experiments])
            if reverse:
                assert data[-1] == [rev, rows]
            else:
                data.append([rev, rows])
    return data


if __name__ == "__main__":
    args = sys.argv[1:]
    extra = "--pairs" in args
    if extra:
        args.remove("--pairs")
    six = "--six" in args
    if six:
        args.remove("--six")
    if (six and extra) or not __debug__ or args not in ([], ["--record"]):
        raise SystemExit(
            "Enable assertions. --pairs or --six for follow-up. --record writes only a new archive."
        )
    dest = SIX_PATH if six else PAIR_PATH if extra else PATH
    raw = json.dumps(acquire(extra, six), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if args:
        with dest.open("xb") as out:
            out.write(compress(raw, mtime=0))
    assert decompress(dest.read_bytes()) == raw
