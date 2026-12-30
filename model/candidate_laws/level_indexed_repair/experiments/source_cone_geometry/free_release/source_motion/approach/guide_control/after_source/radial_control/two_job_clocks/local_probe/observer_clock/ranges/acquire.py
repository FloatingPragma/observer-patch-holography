"""Buy response ranges from native working copies at the metered science detection."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
CLOCK = run_path(str(HERE.parents[1] / "return_pilot/acquire.py"))
NATIVE = CLOCK["NATIVE"]
RET = CLOCK["retire"]
RAY = NATIVE["RAY"]
# Both widths use this one set of doses for every source and guide.
DOSES = (96, 192)


def cases(stage, paths, h, landmarks, loc, register, words, clock):
    from continuation import advance_reserved, reserve

    if h != 15:
        return None
    c, p, y, f, o = landmarks
    (far,) = [path for origin, path in paths.items() if origin % 10**6 == 788132]
    (near_source,) = [j for j in register(p)["doors"] if j % 10**6 == 25]
    (far_source,) = [j for j in register(far[-3])["doors"] if j % 10**6 == 788046]
    donor = far[-1]
    motors = [near_source, f, far_source, donor, o]
    assert donor in register(o)["doors"]
    members = [p, y, f, o]
    watched = sorted(set(members).union(*(register(j)["doors"] for j in members)))
    occupied = bool(stage.stock[loc(c)])

    def buy_at(cut):
        background = [loc(j) for j in paths if j != h]
        if not occupied:
            background.append(loc(c))
        meters = {str(j): [int(cut.hand[loc(j)]), *clock(cut, j)] for j in watched}

        def buy(buyer, dose):
            grants = background + ([loc(buyer)] * dose if buyer is not None else [])
            bank = reserve(cut, grants)
            advance_reserved(bank, grants)
            assert bank.settled and bank.remaining == cut.remaining
            fresh = words(cut, bank)
            RAY["certify_column"](fresh, {key: register(int(key)) for key in fresh})
            return {str(j): fresh.get(str(j), "") for j in watched}

        return dict(
            members=members,
            local=meters,
            zero=buy(None, 0),
            columns={str(d): {str(j): buy(j, d) for j in members} for d in DOSES},
        )

    def run(start):
        nturn = 27
        stock = {j: int(start.stock[loc(j)]) for j in motors}
        full = {loc(j): (72 if j == o else 3 * nturn) + 1 - stock[j] for j in motors}
        bank = reserve(start, {**full, loc(h): 1, loc(y): 4})
        early = {**full, loc(o): 1 - stock[o]}
        advance_reserved(bank, early, limit=0)
        receipts = servo = 0
        sent = False
        while not bank.settled:
            old = {j: sum(clock(bank, j)) for j in {*motors, p, y}}
            bank.advance(limit=1)

            def peers(j, side):
                for word in bank.words(loc(j))[old[j] :]:
                    op = int(word) % 8
                    if (op >= 3) == (side == "incoming"):
                        yield register(j)[side][op % 3]

            for j in motors:
                for k in peers(j, "doors"):
                    RET(bank, loc(k))
            outputs = list(peers(y, "doors"))
            for k in outputs:
                assert sent and k in members and k != y
                RET(bank, loc(k))
            if donor in peers(o, "incoming"):
                advance_reserved(bank, [loc(o)] * (2, 3, 3)[servo % 3], limit=0)
                servo += 1
            receipts += sum(k == near_source for k in peers(p, "incoming"))
            if receipts == 3 and not sent:
                advance_reserved(bank, [loc(h)], limit=0)
                sent = True
            if outputs:
                assert len(outputs) == 1
                fresh = words(start, bank)
                return dict(
                    survey=buy_at(bank),
                    landed=outputs[0],
                    words=fresh,
                    prior={j: bytes(start.words(loc(int(j)))).hex() for j in fresh},
                    drivers=motors,
                )
        raise AssertionError("Probe did not reach the fork.")

    record = {}
    start = stage
    for jobs in range(3):
        record[str(jobs)] = run(start)
        if jobs < 2:
            nxt = reserve(start, [loc(y)])
            advance_reserved(nxt, [loc(y)], limit=0)
            issue = NATIVE["PAY"](nxt, loc(y))
            assert issue
            RET(nxt, loc(register(y)["doors"][issue[2] % 8]))
            nxt.advance()
            assert nxt.settled
            start = nxt
    return record


def acquire(width):
    from continuation import advance_reserved, reserve

    fixture = NATIVE["LAB"]["load"](NATIVE["HERE"].parents[2] / "books.json.gz")[
        str(width)
    ]
    registered = fixture["trials"]["C3"]["continuation"]
    paths = {
        int(h): RAY["path"](int(h), book["cut"], fixture["roster"])
        for h, book in registered.items()
    }

    def source(start, ring, loc, register, words, clock, bids):
        c = ring[0]
        result = {}
        p, y, f = paths[15][-3:]
        (o,) = set(register(y)["doors"]) - {p, f}
        for holding in (0, 1):
            opening = reserve(start, [])
            if not holding:
                RET(opening, loc(c))
            flash = reserve(opening, [loc(c)])
            flash.mask[loc(c)] |= 8
            advance_reserved(flash, [loc(c)], limit=0)
            while not flash.settled and clock(flash, c)[0] == clock(opening, c)[0]:
                flash.advance(limit=1)
            RET(flash, loc(c))
            flash.advance()
            assert flash.settled and int(flash.stock[loc(c)]) == holding
            result[str(holding)] = dict(
                jobs=cases(
                    flash, paths, 15, [c, p, y, f, o], loc, register, words, clock
                ),
                pulse=words(opening, flash),
                bids=bids(flash),
            )
        return result

    native = NATIVE["LAB"]["capture"](width, False, prepared=source)
    return dict(roster=native["roster"], trials=native["trials"])


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    raw = json.dumps(
        {w: acquire(w) for w in (14, 18)}, sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print("Metered landing purchases reproduced on both widths and source holdings.")
