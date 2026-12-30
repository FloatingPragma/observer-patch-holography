"""Release repeated free pulses from one exterior emitter on a continuing settled bank."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
PARENT = run_path(str(HERE.parent / "read.py"))
POWER = BASE["LAB"]["OLD"]["WORK"]


def withdraw(bank, slot):
    assert bank.stock[slot] >= 1
    bank.stock[slot] -= 1
    bank.stock[bank.a.sink] += 1


def train(pre, h, c, count, loc, words, clock, bids, absorb, meter=None):
    from continuation import reserve, advance_reserved

    result = []
    for shot_number in range(1, count + 1):
        if meter and (shot_number - 1) % 24 == 0:
            pre = meter(pre, shot_number - 1)
        shot = reserve(pre, [loc(h)])
        advance_reserved(shot, [loc(h)])
        assert shot.settled
        stop = None
        if absorb and any(clock(shot, j)[0] > clock(pre, j)[0] for j in (25, c)):
            # Replay the one-unit flight and collect at the first source receipt.
            shot = reserve(pre, [loc(h)])
            advance_reserved(shot, [loc(h)], limit=0)
            while not shot.settled:
                shot.advance(limit=1)
                hit = [j for j in (25, c) if clock(shot, j)[0] > clock(pre, j)[0]]
                if hit:
                    (stop,) = hit
                    withdraw(shot, loc(stop))
                    cut = words(pre, shot)
                    shot.advance()
                    assert shot.settled and cut == words(pre, shot)
                    break
            assert stop is not None
        loss = int(shot.stock[shot.a.sink] - pre.stock[pre.a.sink]) - int(
            stop is not None
        )
        entry = dict(words=words(pre, shot), loss=loss, bids=bids(shot))
        if absorb:
            entry["caught"] = stop
        result.append(entry)
        pre = shot
        if loss:
            break
    if meter:
        meter(pre, len(result))
    return result


def collect(
    start,
    ring,
    loc,
    reg,
    words,
    clock,
    bids,
    paths,
    absorb=False,
    extended=False,
    price_test=None,
):
    from continuation import reserve, advance_reserved

    c = ring[0]
    panel = {}
    for occupied in (False, True):
        original = reserve(start, [])
        if not occupied:
            withdraw(original, loc(c))
        driven = reserve(original, [loc(c)])
        advance_reserved(driven, [loc(c)], limit=0)
        driven.mask[loc(c)] |= 8
        while not driven.settled and clock(driven, c)[0] == clock(original, c)[0]:
            driven.advance(limit=1)
        withdraw(driven, loc(c))
        driven.advance()
        assert driven.settled
        shots = {}
        for name, path in paths.items():
            h = int(name)
            # Each release is allowed to finish, including loss to a collector.
            audits = {}

            def audit(current, index):
                checked, ledger = price_test(current, c, loc, reg, words)
                audits[str(index)] = ledger
                return checked

            sequence = train(
                driven,
                h,
                c,
                192 if extended else 96 if absorb else 24,
                loc,
                words,
                clock,
                bids,
                absorb,
                audit if price_test else None,
            )
            if absorb:
                shots[name] = dict(train=sequence)
                if price_test:
                    shots[name]["prices"] = audits
                continue
            p, y, _ = path[-3:]
            pre = driven
            beam = []
            for j in range(12):
                shot = reserve(pre, {loc(p): 3})
                advance_reserved(shot, {loc(p): 3}, limit=0)
                receiver = None
                for _ in range(3):
                    payment = POWER(shot, loc(p))
                    assert payment
                    q = reg(p)["doors"][payment[2] % 8]
                    if q != y:
                        withdraw(shot, loc(q))
                        continue
                    sent = POWER(shot, loc(y))
                    assert sent
                    receiver = reg(y)["doors"][sent[2] % 8]
                    withdraw(shot, loc(receiver))
                shot.advance()
                assert receiver is not None and shot.settled
                assert int(shot.stock[loc(p)]) == int(pre.stock[loc(p)]) and int(
                    shot.stock[loc(y)]
                ) == int(pre.stock[loc(y)])
                beam.append(dict(words=words(pre, shot), bids=bids(shot)))
                pre = shot
            shots[name] = dict(train=sequence, beam=beam)
        panel[str(int(occupied))] = dict(
            pulse=words(original, driven), bids=bids(driven), shots=shots
        )
    return panel


def run(width, absorb, extended, price_test=None):
    from functools import partial

    ref = BASE["load"](HERE.parents[2] / "books.json.gz")[str(width)]
    paths = {
        h: PARENT["RAY"]["path"](int(h), r["cut"], ref["roster"])
        for h, r in ref["trials"]["C3"]["continuation"].items()
    }
    return BASE["capture"](
        width,
        False,
        prepared=partial(
            collect,
            paths=paths,
            absorb=absorb,
            extended=extended,
            price_test=price_test,
        ),
    )


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--absorb", "--extended"}:
        raise SystemExit("Enable assertions. --record creates a new archive.")
    extended = "--extended" in sys.argv
    absorb = extended or "--absorb" in sys.argv
    data = {w: run(w, absorb, extended) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if extended:
        primary = BASE["load"](HERE / "absorbed.json.gz")
        for w, box in data.items():
            for mode, arms in box["trials"].items():
                for occ, source in arms.items():
                    before = primary[str(w)]["trials"][mode][occ]
                    assert source["pulse"] == before["pulse"]
                    for h, series in source["shots"].items():
                        old = before["shots"][h]["train"]
                        assert series["train"][:96] == old
    out = HERE / (
        "held.json.gz"
        if extended
        else "absorbed.json.gz"
        if absorb
        else "books.json.gz"
    )
    if "--record" in sys.argv:
        with out.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print("Autonomous and fixed-incidence release trains reproduced at both widths.")
