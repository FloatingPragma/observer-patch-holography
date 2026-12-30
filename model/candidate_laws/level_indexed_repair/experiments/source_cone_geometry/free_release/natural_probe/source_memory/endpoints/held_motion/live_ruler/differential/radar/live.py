"""Send a second marked question from a stationary home at an actual flight cut."""

from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE / "acquire.py"))
LIVE, CLOCK, N = (A[k] for k in ("LIVE", "CLOCK", "N"))


def shot(cut, caller, mirrors, chart, dose, gate=0):
    bank = N["reserve"](cut, {caller: dose + gate + 1})
    blank = N["reserve"](cut, {caller: dose + gate + 1})
    if gate:
        for arm in (bank, blank):
            N["advance_reserved"](arm, {})
            for _ in range(gate - 1):
                N["advance_reserved"](arm, {caller: 1})
    start = {
        h: [int(bank.debit[h]), int(bank.credit[h])] for h in {caller, 276, *mirrors}
    }
    # Reserve three passive record bits for one request and two replies.
    bank.mask[:] &= 24
    bank.mask[caller] |= 1
    pending = {caller: 1}
    answers = {h: 2 << j for j, h in enumerate(mirrors)}
    N["advance_reserved"](bank, {caller: dose}, limit=0)
    N["advance_reserved"](blank, {caller: dose})
    while not bank.settled and (answers or pending):
        debits = {h: int(bank.debit[h]) for h in pending}
        marks = {h: int(bank.debit[h] + bank.credit[h]) for h in answers}
        bank.advance(limit=1)
        for h, old in debits.items():
            if bank.debit[h] > old:
                bank.mask[h] &= 31 ^ pending.pop(h)
        for h, idx in marks.items():
            if any(v % 8 >= 3 and v & 8 for v in bank.words(h)[idx:]):
                bit = answers.pop(h)
                bank.mask[h] |= bit
                pending[h] = bit
    if not bank.settled:
        bank.advance()
    assert (bank.sent == blank.sent).all() and (bank.stock == blank.stock).all()
    words = LIVE["pages"](cut, bank, chart)
    raw = LIVE["pages"](cut, blank, chart)
    keep = bytes(i & 199 for i in range(256))
    assert words.keys() == raw.keys() and all(
        bytes.fromhex(x).translate(keep) == bytes.fromhex(raw[h]).translate(keep)
        for h, x in words.items()
    )
    return dict(start=start, words=words, mirrors=mirrors)


def run(late=False):
    chart, panel, _, specimens = CLOCK["specimens"](2)
    assert panel[2] == 276
    old = LIVE["load"](HERE.parents[2] / "books.json.gz")["2"]["records"]
    data = {}
    for key, prep in (("268/0", "blank"), ("268/1", "268/1"), ("26/1", "26/1")):
        bank = specimens[prep][2]
        for q in (258, 440):
            original = old[key][str(q)]["words"]
            path, _ = LIVE["R"]["flight"](original, q, chart, bank.a.sink)
            first, second = path[0][2], path[1][2]
            (near,) = set(chart[q][0]) - ({281, 293} if q == 258 else {419, 429})
            trial = N["reserve"](bank, {q: 1})
            N["advance_reserved"](trial, {q: 1}, limit=0)
            for step in range(3):
                mirrors = [q, second if step == 2 and second != q else first]
                assert (
                    LIVE["R"]["flight"](
                        LIVE["pages"](bank, trial, chart), q, chart, bank.a.sink
                    )[0]
                    == path[:step]
                )
                if late:
                    if step == 0 and q == 440:
                        for caller, gate in ((428, 37), (276, 91)):
                            data[f"{key}/{q}/{step}/{caller}/{gate}"] = shot(
                                trial, caller, mirrors, chart, 1, gate
                            )
                else:
                    for caller in (428, near):
                        for dose in (1, 2, 4):
                            data[f"{key}/{q}/{step}/{caller}/{dose}"] = shot(
                                trial, caller, mirrors, chart, dose
                            )
                if step < 2:
                    h = path[step][0]
                    old_debit = int(trial.debit[h])
                    while trial.debit[h] == old_debit:
                        trial.advance(limit=1)
            trial.advance()
            assert LIVE["pages"](bank, trial, chart) == original
            print(key, q, flush=True)
    return data


if __name__ == "__main__":
    args = set(sys.argv[1:])
    if not __debug__ or args - {"--record", "--late"}:
        raise SystemExit("Enable assertions")
    late = "--late" in args
    CLOCK["LAB"]["archive"](
        HERE / ("late_gate.json.gz" if late else "live.json.gz"),
        run(late),
        "--record" in args,
    )
