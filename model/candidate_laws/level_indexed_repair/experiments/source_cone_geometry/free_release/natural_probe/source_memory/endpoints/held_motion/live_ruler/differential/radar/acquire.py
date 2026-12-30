"""Date two separately signed landmark returns on a single caller's receipt clock."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
CROSS = run_path(str(HERE.parent / "acquire.py"))
LIVE, CLOCK, N = (CROSS[k] for k in ("LIVE", "CLOCK", "N"))
CEILING = 96
STRIP = bytes(x & 199 for x in range(256))


def sound(cut, caller, mirrors, chart, mute=False):
    bank = N["reserve"](cut, {caller: CEILING + 1})
    blank = N["reserve"](cut, {caller: CEILING + 1})
    bank.mask[:] &= 24
    bank.mask[caller] |= 1
    pending = {caller: 1}
    answers = {mirror: 2 << i for i, mirror in enumerate(mirrors)}
    visits = [caller, *mirrors]
    stops = []
    for grant in range(CEILING + 1):
        dose = {caller: 1} if grant else {}
        N["advance_reserved"](bank, dose, limit=0)
        N["advance_reserved"](blank, dose)
        while not bank.settled and (pending or answers):
            before = {h: (int(bank.debit[h]), int(bank.credit[h])) for h in visits}
            bank.advance(limit=1)
            for h in tuple(pending):
                if bank.debit[h] > before[h][0]:
                    # There is only one live unit: this marks a unique issue.
                    assert bank.debit[h] == before[h][0] + 1
                    bank.mask[h] &= 31 ^ pending.pop(h)
            for h in tuple(answers):
                if bank.credit[h] == before[h][1]:
                    continue
                new = bank.words(h)[sum(before[h]) :]
                if any(x % 8 >= 3 and x & 8 for x in new):
                    bit = answers.pop(h)
                    if not mute:
                        pending[h] = bit
                        bank.mask[h] |= bit
        if not bank.settled:
            bank.advance()
        assert bank.settled and blank.settled
        stops.append([int(bank.debit[h] + bank.credit[h]) for h in visits])
    assert (bank.sent == blank.sent).all() and (bank.stock == blank.stock).all()
    words = LIVE["pages"](cut, bank, chart)
    ordinary = LIVE["pages"](cut, blank, chart)
    assert set(words) == set(ordinary)
    assert all(
        bytes.fromhex(a).translate(STRIP) == bytes.fromhex(ordinary[h]).translate(STRIP)
        for h, a in words.items()
    )
    start = {h: [int(cut.debit[h]), int(cut.credit[h])] for h in visits}
    return dict(caller=caller, mirrors=mirrors, start=start, stops=stops, words=words)


def run(reciprocal=False, mute=False):
    chart, _, _, specimens = CLOCK["specimens"](2)
    old = LIVE["load"](HERE.parents[2] / "books.json.gz")["2"]["records"]
    cases = {}
    for key, prep in (("268/0", "blank"), ("268/1", "268/1"), ("26/1", "26/1")):
        bank = specimens[prep][2]
        for q in (258, 440):
            old_words = old[key][str(q)]["words"]
            path, _ = LIVE["R"]["flight"](old_words, q, chart, bank.a.sink)
            trial = N["reserve"](bank, {q: 1})
            N["advance_reserved"](trial, {q: 1}, limit=0)
            for step in range(3):
                h = q if step == 0 else path[step - 1][2]
                pre = LIVE["pages"](bank, trial, chart)
                assert LIVE["R"]["flight"](pre, q, chart, bank.a.sink)[0] == path[:step]
                for caller, mirrors in (
                    ((276, [h, 428]), (428, [h, 276]))
                    if reciprocal
                    else ((h, [276, 428]),)
                ):
                    cases[f"{key}/{q}/{step}/{caller}"] = sound(
                        trial, caller, mirrors, chart, mute
                    )
                if step < 2:
                    issued = int(trial.debit[h])
                    while issued == trial.debit[h]:
                        trial.advance(limit=1)
            trial.advance()
            assert LIVE["pages"](bank, trial, chart) == old_words
            print(key, q, flush=True)
    return cases


if __name__ == "__main__":
    args = set(sys.argv[1:])
    if not __debug__ or args - {"--record", "--reciprocal", "--mute"}:
        raise SystemExit("Enable assertions.")
    name = "reciprocal" if "--reciprocal" in args else "moving"
    if "--mute" in args:
        name += "-mute"
    CLOCK["LAB"]["archive"](
        HERE / f"{name}.json.gz",
        run("--reciprocal" in args, "--mute" in args),
        "--record" in args,
    )
