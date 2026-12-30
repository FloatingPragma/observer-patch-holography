"""Test whether the registered receiver ports identify the original transmitter."""

from pathlib import Path
from runpy import run_path
from functools import partial
import json
import gzip
import sys

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE / "acquire.py"))


def emit(
    ready,
    ring,
    loc,
    reg,
    words,
    clock,
    prior,
    motors,
    reference,
    ref_prior,
    jobs,
    *,
    opening_fork=False,
):
    from continuation import reserve, advance_reserved

    c, r, _, _, v, k = ring[:6]
    turns = RIG["TURNS"]
    rows = {}
    for source in (c,) if opening_fork else (c, r):
        for budget in (1,) if opening_fork else (0, 1, 2):
            for bit in (0, 1):
                power = {
                    loc(p): 3 * turns + 1 - int(ready.stock[loc(p)])
                    for p in motors.values()
                }
                assert int(ready.stock[loc(source)]) == 1
                pay = dict(power)
                pay[loc(source)] = budget
                bank = reserve(ready, {**pay, loc(r): 1} if opening_fork else pay)
                assert not (bank.mask & 8).any()
                bank.mask[loc(source)] |= 8 * bit
                advance_reserved(bank, pay, limit=0)
                caught = []
                forked = False
                while not bank.settled:
                    before = {
                        p: sum(clock(bank, p)) for p in (r, k, v, *motors.values())
                    }
                    RIG["CLOCK"]["advance_clocks"](
                        bank, loc, reg, clock, motors.values()
                    )
                    for p, i in before.items():
                        for j, byte in enumerate(bank.words(loc(p))[i:], i + 1):
                            op = int(byte) % 8
                            if op < 3:
                                continue
                            payer = reg(p)["incoming"][op - 3]
                            if p == r:
                                if opening_fork and payer == c:
                                    assert not forked
                                    advance_reserved(bank, [loc(r)], limit=0)
                                    forked = True
                            elif payer not in motors.values():
                                RIG["retire"](bank, loc(p))
                                caught.append((payer, p, j))
                assert forked == opening_fork
                fresh = words(ready, bank)
                rows[f"{source}/{budget}/{bit}"] = dict(
                    words=fresh, prior=prior(ready, fresh), caught=caught
                )
    return dict(
        rows=rows, motors=motors, reference=reference, prior=ref_prior, jobs=jobs
    )


if __name__ == "__main__":
    args = set(sys.argv[1:])
    if not __debug__ or args - {"--record", "--fork"}:
        raise SystemExit("Enable assertions.")
    experiment = partial(
        RIG["run"], launch_control=partial(emit, opening_fork="--fork" in args)
    )
    data = {
        str(w): RIG["LAB"]["BASE"]["capture"](w, False, prepared=experiment)
        for w in (14, 18)
    }
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / ("opening.json.gz" if "--fork" in args else "launch.json.gz")
    if "--record" in args:
        with p.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
    print("Source relocation and double admissions reproduced on both collars.")
