"""Passive face books on the travelling pulse and an independent grounded purchase."""

from copy import deepcopy
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE.parent / "acquire.py"))
PAY = RIG["BASE"]["PAY"]
RING = (62832, 62839, 62836, 62795, 62798, 62793)
ANCHOR, CLOCK = 62737, 63112


def purchase(bank, ids, buyers, roster, source, dose, reverse):
    cp = deepcopy(bank)
    if dose:
        cp.stock[ids[source]] += dose
    start = {u: int(cp.credit[i] + cp.debit[i]) for u, i in roster.items()}
    seq = list(buyers[::-1] if reverse else buyers)
    while any(cp.stock[ids[u]] > 1 for u in seq):
        for u in seq:
            i = ids[u]
            for _ in range(min(3, max(0, int(cp.stock[i]) - 1))):
                assert PAY(cp, i)
    return {
        "pages": {
            u: cp.words(i)[start[u] :].tobytes().hex() for u, i in roster.items()
        },
        "stock": [int(cp.stock[ids[u]]) for u in buyers],
        "hand": [int(cp.hand[ids[u]]) for u in buyers],
    }


def campaign(reverse, delay, arm, original, on_intake=None):
    bank, coord, _ = RIG["WIDE"](44, reverse)
    opening = bank.a
    names, _, contacts = RIG["RIG"]["layout"](202)
    home = {h: i for i, h in enumerate(opening.names)}

    def idx(u):
        return 2 * home[u // 2] + u % 2

    def physical(i):
        return 2 * int(opening.names[i // 2]) + int(i % 2)

    def peers(u):
        return [physical(i) for i in bank.near[idx(u)]]

    ground = [next(v for v in peers(u) if v not in RING) for u in RING]
    assert len(set(ground)) == 6 and ground[0] == ANCHOR
    watched = {u: idx(u) for u in (*RING, *ground, CLOCK)}
    charts = {
        u: [peers(u), [physical(i) for i in bank.priority[k]]]
        for u, k in watched.items()
    }
    initial = {
        u: [int(opening.stock[k]), int(opening.hand[k])] for u, k in watched.items()
    }
    source = coord[RIG["CENTRE"]]
    motor = coord[contacts(RIG["CENTRE"])[1]]
    if delay:
        source_mark = 3 + list(bank.priority[source]).index(motor)
        while source_mark not in bank.words(source):
            bank.advance(limit=1, reverse=reverse)
    earlier = []
    for phase in RIG["ARMS"][arm]:
        for p in RIG["PATHS"][phase][:-1]:
            earlier.append(PAY(bank, coord[p]))
    assert earlier == original["early"]
    a = watched[ANCHOR]
    clock_word = 3 + charts[ANCHOR][1].index(CLOCK)
    tag = None
    meters = {}
    while len(meters) < 2:
        old = int(bank.debit[a] + bank.credit[a])
        bank.advance(limit=1, reverse=reverse)
        words = bank.words(a)[old:].tolist()
        if not words:
            continue
        if clock_word in words:
            value = bank.words(a).tolist().count(clock_word)
            if value in (6 + delay, 7 + delay):
                tag = "crest" if value == 6 + delay else "trough"
                if on_intake is not None:
                    on_intake(bank, watched, tag)
        elif tag is not None and words[0] < 3:
            base = {
                "lengths": {
                    u: int(bank.debit[k] + bank.credit[k]) for u, k in watched.items()
                },
                "stocks": [int(bank.stock[watched[u]]) for u in RING],
                "hands": [int(bank.hand[watched[u]]) for u in RING],
            }
            offers = [(None, 0), *[(u, 40) for u in RING], (RING[0], 1)]
            base["bids"] = {
                str(u) + "/" + str(n): purchase(
                    bank, watched, RING, watched, u, n, reverse
                )
                for u, n in offers
            }
            meters[tag] = base
            tag = None
    bank.advance(reverse=reverse)
    assert bank.settled and int(bank.sent.sum()) == original["total"]
    pages = {u: bank.words(k).tobytes().hex() for u, k in watched.items()}
    for u, p in pages.items():
        if str(u) in original["books"]:
            assert p == original["books"][str(u)]
    return dict(charts=charts, initial=initial, pages=pages, meters=meters)


def main():
    records = json.loads(gzip.decompress((HERE.parent / "wider.json.gz").read_bytes()))
    result = {}
    for key, cases in records.items():
        _, _, ordering, delay = map(int, key.split("/"))
        result[key] = {
            arm: campaign(bool(ordering), delay, arm, ref) for arm, ref in cases.items()
        }
        print(key, "six-source crest and trough surveys", flush=True)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "books.json.gz"
    if not dst.exists() and sys.argv[1:] == ["--record"]:
        with dst.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dst.read_bytes()) == raw


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
