"""Use two signed receipt clocks on one reciprocal contact with a late source switch."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "echo.py"))
M, SOURCE, PAY = P["M"], P["SOURCE"], P["PAY"]
PROGRAMS = {
    "nine": (9, True, True),
    "twelve": (12, True, True),
    "plain": (9, True, False),
    "idle": (9, False, False),
}


def capture(width, long=False, paired=False):
    import numpy as np
    from continuation import advance_reserved, reserve

    ref = P["GATES"][str(width)]
    b, c = ref["sources"]
    sample = ref["trials"]["blank"]["opening_bids"][1][-1]
    _, e = M["flight"](c, sample, ref["roster"])
    arms = iter(P["ARMS"])

    def expose(opening, pairs, loc, register, words, clock, bids):
        arm = next(arms)
        if arm == "C3":
            return {}

        def driver(h, other):
            return min(
                s
                for s in register(h)["doors"]
                if s not in (None, other, b)
                and not {b, None, other}.intersection(register(s)["doors"])
            )

        de, dc = driver(e, c), driver(c, e)
        motor_cells = (de, dc)
        assert de not in register(dc)["doors"] and dc not in register(de)["doors"]
        taps = set(register(de)["doors"]) | set(register(dc)["doors"])
        zone = {c, e}
        for _ in range(4):
            zone |= {v for h in zone for v in register(h)["doors"] if v is not None}
        sham = min(
            h for h in zone - taps - {b, c, e, de, dc} if opening.stock[loc(h)] == 0
        )
        e0 = [loc(e)] if opening.stock[loc(e)] == 0 else []
        quiet = reserve(opening, e0)
        advance_reserved(quiet, e0)
        assert quiet.settled and not words(opening, quiet) and quiet.stock[loc(e)] == 1
        initial = bids(quiet)
        out = {}
        programs = (
            {"long": (303, True, True), "idle": (303, False, False)}
            if long
            else PROGRAMS
        )
        end_mark = 307 if long else 16
        turns_available = 310 if long else 20
        if paired:
            programs = {"paired": (9, True, True), "idle": (9, False, False)}
            end_mark, turns_available = 313, 316
        for setting in ("vacant", "sham", "late") if arm == "blank" else ("early",):
            for program, (second, dose, tag) in programs.items():
                motor = {
                    loc(h): 3 * turns_available + 1 - int(quiet.stock[loc(h)])
                    for h in motor_cells
                }
                budget = Counter(motor)
                budget.update(
                    {
                        loc(c): 10 if paired else 6,
                        loc(e): 15 if paired else 8,
                        loc(sham): 1,
                    }
                )
                bank = reserve(quiet, budget)
                advance_reserved(bank, motor, limit=0)
                turns = Counter()
                retired = []
                signals = []
                windows = {}
                activated = heard = paid = withdrew = reset = False
                coupons = 0
                offset = 0
                suffix = ""

                def addr(s):
                    return 2 * bank.a.names[s // 2] + s % 2

                def retire(amount, h):
                    k = loc(h)
                    assert bank.stock[k] >= amount
                    bank.stock[k] -= amount
                    bank.stock[bank.a.sink] += amount

                def snapshot():
                    return {
                        "E": bytes(bank.words(loc(e))).hex(),
                        "C": bytes(bank.words(loc(c))).hex(),
                        "source_bids": bids(bank),
                    }

                def buy_turn(payer, count, phase):
                    if payer == e:
                        advance_reserved(bank, {loc(e): 3}, limit=0)
                    else:
                        advance_reserved(bank, {loc(c): 3}, limit=0)
                    for _ in range(count):
                        k = loc(payer)
                        assert PAY(bank, k) is not None
                        v = register(payer)["doors"][int(bank.words(k)[-1]) % 8]
                        ticket = [
                            payer,
                            v,
                            sum(clock(bank, payer)),
                            sum(clock(bank, v)),
                        ]
                        if payer == e and v == c:
                            signals.append([phase, *ticket])
                        else:
                            retired.append([phase, *ticket])
                            retire(1, v)

                while turns[de] < end_mark:
                    previous = bank.credit + bank.debit
                    bank.advance(limit=1)
                    fresh = bank.credit + bank.debit
                    issues = []
                    incoming = {}
                    for k in np.flatnonzero(previous != fresh):
                        slot = int(k)
                        if slot == bank.a.sink:
                            continue
                        h = addr(slot)
                        for version, w in enumerate(
                            bank.words(slot)[previous[slot] :], int(previous[slot]) + 1
                        ):
                            op = int(w) % 8
                            if op < 3:
                                issues.append((h, register(h)["doors"][op], version))
                            else:
                                incoming[register(h)["incoming"][op - 3], h] = version
                    tick = set()
                    for p, q, i in issues:
                        ticket = [p, q, i, incoming[p, q]]
                        if p in motor_cells:
                            retired.append(["clock", *ticket])
                            retire(1, q)
                            tick.add(p)
                        else:
                            assert p == c and q == e and heard and not paid
                            signals.append(["reply" + suffix, *ticket])
                            retire(1, e)
                            paid = True
                    turns.update(tick)
                    if paired and de in tick and turns[de] == 299:
                        assert reset == dose
                        coupons = 0
                        heard = paid = withdrew = reset = False
                        offset = 300
                        suffix = "2"
                    if de in tick and turns[de] == 2:
                        windows["before_switch"] = snapshot()
                        switched = (
                            c
                            if setting == "late"
                            else sham
                            if setting == "sham"
                            else None
                        )
                        if switched is not None:
                            advance_reserved(bank, {loc(switched): 1}, limit=0)
                        windows["after_switch"] = snapshot()
                        activated = True
                    if (
                        dose
                        and de in tick
                        and turns[de] in (offset + 3, offset + second)
                    ):
                        assert activated
                        first = coupons == 0
                        if tag and first:
                            bank.mask[loc(e)] |= 8
                        buy_turn(e, 3, ("request" if first else "second") + suffix)
                        coupons += 1
                        if first:
                            if tag:
                                bank.mask[loc(c)] |= 16
                            heard = True
                    if coupons == 2 and paid and not withdrew:
                        retire(1, c)
                        withdrew = True
                        windows["withdraw" + suffix] = {
                            "version": sum(clock(bank, c)),
                            **snapshot(),
                        }
                    if withdrew and not reset:
                        buy_turn(c, 2, "reset" + suffix)
                        retire(1, c)
                        reset = True
                        windows["reset" + suffix] = {
                            "version": sum(clock(bank, c)),
                            **snapshot(),
                        }
                assert activated and (heard and paid and withdrew and reset) == dose
                final = bids(bank)
                signed = words(quiet, bank)
                out[f"{setting}/{program}"] = {
                    "homes": [b, c, e, de, dc, sham],
                    "turns": [turns[de], turns[dc]],
                    "original_bids": initial,
                    "final_bids": final,
                    "windows": windows,
                    "science": signals,
                    "retired": retired,
                    "words": signed,
                    "prior": {s: bytes(quiet.words(loc(int(s)))).hex() for s in signed},
                }
        return out

    return SOURCE["MOUNT"](width, continuation=expose, pending_at_20=False)


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--long", "--paired"}:
        raise SystemExit("Keep assertions enabled.")
    long = "--long" in sys.argv
    paired = "--paired" in sys.argv
    if long and paired:
        raise SystemExit("Choose one programme.")
    raw = json.dumps(
        {str(w): capture(w, long, paired) for w in (14, 18)},
        sort_keys=True,
        separators=(",", ":"),
    ).encode()
    arch = HERE / (
        "long.json.gz" if long else "paired.json.gz" if paired else "books.json.gz"
    )
    if "--record" in sys.argv:
        with arch.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(arch.read_bytes())
    print(
        "Both native collars and all switched, sham, early, idle and held records agree with the archive."
    )
