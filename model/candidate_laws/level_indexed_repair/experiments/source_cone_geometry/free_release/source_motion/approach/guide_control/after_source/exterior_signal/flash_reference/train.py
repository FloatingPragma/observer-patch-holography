"""Follow twelve successive source admissions with a passive first-arrival collector."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))


def pulses(
    initial, fire, bank, c, v, reg, loc, words, clock, bids, *, limit=12, stop_port=None
):
    from continuation import reserve, advance_reserved

    sequence = []
    start = bank
    for _ in range(limit):
        before = sum(clock(start, v))
        source = int(start.stock[loc(c)])
        next_bank = reserve(start, [loc(c)])
        advance_reserved(next_bank, [loc(c)], limit=0)
        while not next_bank.settled and sum(clock(next_bank, v)) == before:
            next_bank.advance(limit=1)
        heard = sum(clock(next_bank, v)) > before
        if heard:
            assert sum(clock(next_bank, v)) == before + 1
            LAB["BASE"]["RET"](next_bank, loc(v))
            next_bank.advance()
        assert next_bank.settled
        fresh = words(start, next_bank)
        sequence.append(
            dict(source=source, seen=heard, words=fresh, end=sum(clock(next_bank, v)))
        )
        start = next_bank
        if heard and stop_port is not None:
            if bytes.fromhex(fresh[str(v)])[-1] % 8 - 3 == stop_port:
                break
    complete = words(bank, start)
    for site in complete:
        reg(int(site))
    return dict(
        c=c,
        v=v,
        sequence=sequence,
        prior={h: bytes(bank.words(loc(int(h)))).hex() for h in complete},
        terminal_v=bytes(bank.words(loc(v))).hex(),
    )


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--extend"}:
        raise SystemExit("Enable assertions.")
    if "--extend" in sys.argv:
        from functools import partial

        data = LAB["capture"](
            partial(pulses, limit=96, stop_port=1), {"second": LAB["SUITE"]["second"]}
        )
        p = HERE / "extended.json.gz"
    else:
        data = LAB["capture"](pulses)
        p = HERE / "train.json.gz"
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if "--record" in sys.argv:
        with p.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print("Sequential source admissions reproduced.", p.name)
