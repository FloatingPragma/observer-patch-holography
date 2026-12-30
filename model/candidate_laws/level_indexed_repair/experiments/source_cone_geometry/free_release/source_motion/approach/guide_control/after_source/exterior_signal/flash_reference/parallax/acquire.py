"""Release one C issue, then condition two daughter payments on its receipt at R."""

from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[1] / "acquire.py"))
CLOCK = LAB["TIMED"]
PAY, retire = LAB["PAY"], LAB["RET"]
TURNS = 18
ARMS = ("both", "one", "catch_short", "catch_long", "quiet", "vacant", "replacement")


def run(start, ring, loc, reg, words, clock, bids, *, launch_control=None):
    from continuation import reserve, advance_reserved

    c, r, a, h, v, k, b = ring[:7]

    def ticket(bank, p):
        n = 2 - int(bank.stock[loc(p)])
        admit = [loc(p)] * n
        out = reserve(bank, admit)
        advance_reserved(out, admit, limit=0)
        pay = PAY(out, loc(p))
        assert pay is not None
        return out, reg(p)["doors"][pay[2] % 8], n

    _, next_r, _ = ticket(start, r)
    if next_r == c:
        return {}
    # Both intended receivers hear this one reference before the guide is prepared.
    ready = reserve(start, [loc(c)])
    advance_reserved(ready, [loc(c)], limit=0)
    while not ready.settled and clock(ready, c)[0] == clock(start, c)[0]:
        ready.advance(limit=1)
    assert clock(ready, c)[0] == clock(start, c)[0] + 1
    retire(ready, loc(c))
    ready.advance()
    reference = words(start, ready)

    def prior(bank, fresh):
        for n in fresh:
            reg(int(n))
        return {n: bytes(bank.words(loc(int(n)))).hex() for n in fresh}

    ref_prior = prior(start, reference)
    jobs = []
    for p, q in ((c, r), (r, b), (b, k), (a, h), (h, v)):
        for _ in range(3):
            tmp, target, cost = ticket(ready, p)
            assert cost == 1
            if target == q:
                break
            retire(tmp, loc(target))
            tmp.advance()
            assert tmp.settled
            work = words(ready, tmp)
            jobs.append(
                dict(payer=p, catch=target, words=work, prior=prior(ready, work))
            )
            ready = tmp
        assert q == target
    assert reg(r)["doors"][(reg(r)["doors"].index(b) + 1) % 3] == a
    motors = {
        p: next(n for n in reg(p)["doors"] if n % 10**6 == short)
        for p, short in ((c, 2), (k, 788043), (v, 788146))
    }
    assert set(motors.values()).isdisjoint(ring)
    assert not any(set(reg(n)["doors"]) & set(motors.values()) for n in motors.values())
    if launch_control is not None:
        return launch_control(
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
        )
    rows = {}
    for trigger in (3, 7):
        for bit in (0, 1):
            for arm in ARMS:
                opening = reserve(ready, [])
                if arm == "vacant":
                    retire(opening, loc(c))
                power = {
                    loc(p): 3 * TURNS + 1 - int(opening.stock[loc(p)])
                    for p in motors.values()
                }
                bank = reserve(opening, {**power, loc(c): 1, loc(r): 2})
                advance_reserved(bank, power, limit=0)
                assert not (bank.mask & 8).any()
                marks = 0
                switched = False
                split = False
                catches = []
                while not bank.settled:
                    cursors = {p: sum(clock(bank, p)) for p in (c, r, v, k, a, b)}
                    CLOCK["advance_clocks"](bank, loc, reg, clock, motors.values())
                    for site, version in cursors.items():
                        for j, byte in enumerate(
                            bank.words(loc(site))[version:], version + 1
                        ):
                            op = int(byte) % 8
                            if op < 3:
                                continue
                            sender = reg(site)["incoming"][op - 3]
                            if sender in motors.values():
                                marks += int(site == c and sender == motors[c])
                            elif site == r and sender == c:
                                assert not split
                                split = True
                                if arm == "replacement":
                                    retire(bank, loc(r))
                                extra = int(arm != "one") + int(arm == "replacement")
                                advance_reserved(bank, [loc(r)] * extra, limit=0)
                            elif (
                                site in (v, k)
                                or (site == a and arm == "catch_long")
                                or (site == b and arm == "catch_short")
                            ):
                                retire(bank, loc(site))
                                catches.append((sender, site, j))
                    if marks == trigger and not switched:
                        switched = True
                        if arm != "quiet":
                            bank.mask[loc(c)] |= 8 * bit
                            advance_reserved(bank, [loc(c)], limit=0)
                assert (
                    marks == TURNS
                    and switched
                    and (split == (arm not in ("quiet", "vacant")))
                )
                text = words(opening, bank)
                rows[f"{trigger}/{bit}/{arm}"] = dict(
                    prior=prior(opening, text), words=text, caught=catches
                )
    return dict(
        reference=reference, prior=ref_prior, jobs=jobs, motors=motors, rows=rows
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    data = {str(w): LAB["BASE"]["capture"](w, False, prepared=run) for w in (14, 18)}
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    p = HERE / "branches.json.gz"
    if sys.argv[1:]:
        with p.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(p.read_bytes())
    print("Paired receivers and intervention arms reproduce on both collars.")
