"""Change only the fork's prior paid service, then release one probe and survey its hit."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
PAY = LAB["LAB"]["OLD"]["WORK"]
RAY = LAB["BASE"]["RAY"]


def acquire(width, dose, timed=None, *, timed_after_two=False):
    from continuation import reserve, advance_reserved

    fixture = LAB["load"](HERE.parents[2] / "books.json.gz")[str(width)]
    chart = fixture["roster"]
    old = fixture["trials"]["C3"]["continuation"]
    paths = {int(h): RAY["path"](int(h), v["cut"], chart) for h, v in old.items()}

    def instrument(start, ring, loc, register, words, clock, bids):
        c = ring[0]
        result = {}

        def withdraw(bank, h):
            assert bank.stock[loc(h)] >= 1
            bank.stock[loc(h)] -= 1
            bank.stock[bank.a.sink] += 1

        for occ in (0, 1):
            opening = reserve(start, [])
            if not occ:
                withdraw(opening, c)
            fire = reserve(opening, [loc(c)])
            fire.mask[loc(c)] |= 8
            advance_reserved(fire, [loc(c)], limit=0)
            while not fire.settled and clock(fire, c)[0] == clock(opening, c)[0]:
                fire.advance(limit=1)
            withdraw(fire, c)
            fire.advance()
            assert fire.settled
            source = result[str(occ)] = dict(
                pulse=words(opening, fire), bids=bids(fire), trials={}
            )
            for h, path in paths.items():
                if h == 8:  # Same fork and last sender as 15.
                    continue
                p, y, f = path[-3:]
                (o,) = set(register(y)["doors"]) - {p, f}
                landmarks = [c, p, y, f, o]
                stage = fire
                for steps in range(3):
                    branches = {"opening": bids(stage)}
                    source["trials"][f"{h}/{steps}"] = branches
                    hit = reserve(stage, [loc(h)])
                    advance_reserved(hit, [loc(h)], limit=0)
                    while not hit.settled and clock(hit, y)[1] == clock(stage, y)[1]:
                        hit.advance(limit=1)
                    branches["flight"] = words(stage, hit)
                    branches["closing"] = bids(hit)
                    watched = set(landmarks).union(
                        *(register(i)["doors"] for i in landmarks)
                    )
                    local = {
                        str(i): [int(hit.hand[loc(i)]), *clock(hit, i)] for i in watched
                    }

                    def buy(buyer):
                        pool = [loc(j) for j in paths if j != h]
                        if not occ:
                            pool.append(loc(c))
                        if buyer is not None:
                            pool.extend([loc(buyer)] * dose)
                        bank = reserve(hit, pool)
                        advance_reserved(bank, pool)
                        assert bank.settled and bank.remaining == {loc(c): 1}
                        return words(hit, bank)

                    branches["survey"] = dict(
                        members=landmarks,
                        local=local,
                        zero=buy(None),
                        columns={str(i): buy(i) for i in landmarks},
                    )
                    if steps < 2:
                        nxt = reserve(stage, [loc(y)])
                        advance_reserved(nxt, [loc(y)], limit=0)
                        job = PAY(nxt, loc(y))
                        assert job
                        recipient = register(y)["doors"][job[2] % 8]
                        withdraw(nxt, recipient)
                        nxt.advance()
                        assert nxt.settled and nxt.stock[loc(y)] == stage.stock[loc(y)]
                        branches["next_service"] = words(stage, nxt)
                        stage = nxt
                    if timed is not None and steps == (2 if timed_after_two else 0):
                        branches["timing"] = timed(
                            stage, paths, h, landmarks, loc, register, words, clock
                        )
                        break
        return result

    return LAB["capture"](width, False, prepared=instrument)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--held"}:
        raise SystemExit("Enable assertions; --held selects the 192-grant survey.")
    dose = 192 if "--held" in sys.argv else 96
    payload = json.dumps(
        {str(w): acquire(w, dose) for w in (14, 18)},
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    out = HERE / f"books{dose}.json.gz"
    if "--record" in sys.argv:
        with out.open("xb") as fp:
            fp.write(gzip.compress(payload, mtime=0))
    assert gzip.decompress(out.read_bytes()) == payload
    print(
        "All source, controlled service, probe and survey books reproduced at both widths:",
        dose,
    )
