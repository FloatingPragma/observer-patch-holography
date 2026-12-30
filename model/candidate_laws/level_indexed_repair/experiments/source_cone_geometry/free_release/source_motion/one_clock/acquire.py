"""Use the same one-clock launcher and two-exit apparatus on all source preparations."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "leg_times/acquire.py"))
load = BASE["M"]["load"]
TURNS = 10


def capture(width, doses, *, add_source_neighbours=False):
    old = load(HERE.parent / "leg_times/books.json.gz")[str(width)]
    sources = old["sources"]
    donor = BASE["LAB"]["ORIGINAL"]["rows"]["C3"]["donor"]
    formed, vacant = (old["trials"][a]["continuation"] for a in ("C3", "blank"))
    arms = iter(("C3", "blank", "direct"))

    def laboratory(opening, pairs, loc, register, words, clock, bids):
        from continuation import advance_reserved, reserve

        arm = next(arms)
        observations = {}
        for key, ref in formed.items():
            x, y, f = ref["stations"]
            _, _, o = vacant[key]["stations"]
            motor = ref["motors"][0]
            motor_grant = 3 * TURNS + 1 - int(opening.stock[loc(motor)])
            ports = register(motor)["doors"]
            members = [sources[1], x, y, o, f]
            buyers = members.copy()
            if add_source_neighbours:
                for home in register(sources[1])["doors"]:
                    assert home is not None
                    if home not in buyers:
                        buyers.append(home)
            assert x in ports and motor not in members and None not in ports

            def step(bank, log):
                before = int(bank.debit[loc(motor)])
                bank.advance(limit=1)
                if len(log) < 3 * TURNS and int(bank.debit[loc(motor)]) > before:
                    assert int(bank.debit[loc(motor)]) == before + 3
                    for station in ports:
                        j = loc(station)
                        assert bank.stock[j] > 0
                        log.append([motor, station, *clock(bank, station)])
                        bank.stock[j] -= 1
                        bank.stock[bank.a.sink] += 1

            def finish(bank, log):
                while len(log) < 3 * TURNS:
                    assert not bank.settled
                    step(bank, log)
                bank.advance()
                assert bank.settled and bank.remaining == {loc(x): 1}

            def fresh_grant(bank, at, count):
                advance_reserved(bank, {loc(at): count}, limit=0)

            funds = {loc(motor): motor_grant}
            # One unissued journal reservation keeps the scheduled instrument on its
            # native continuation, whose three-deposit retirements are checked separately.
            idle = reserve(opening, {**funds, loc(x): 1})
            advance_reserved(idle, funds, limit=0)
            idle_log = []
            finish(idle, idle_log)
            bank = reserve(opening, {**funds, loc(x): 2})
            advance_reserved(bank, funds, limit=0)
            log = []
            while len(log) < 9:
                step(bank, log)
            fresh_grant(bank, x, 1)
            shot = {
                "members": members,
                "motor": motor,
                "motor_grant": motor_grant,
                "idle": words(opening, idle),
                "idle_log": idle_log,
                "opening_x": clock(opening, x),
                "opening_sources": [clock(opening, s) for s in sources],
            }

            def received(bank, station, sender, since):
                code = 3 + register(station)["incoming"].index(sender)
                return any(int(b) % 8 == code for b in bank.words(loc(station))[since:])

            z = None
            while z is None:
                assert not bank.settled
                cursors = {s: sum(clock(bank, s)) for s in (o, f)}
                step(bank, log)
                hits = [s for s in (o, f) if received(bank, s, y, cursors[s])]
                if hits:
                    (z,) = hits
            shot.update(
                landing=z,
                cut=words(opening, bank),
                cut_log=log.copy(),
                cut_bids=bids(bank),
            )

            # Report only after the original flight has reached one of the enrolled exits.
            report = reserve(bank, {loc(z): 3, loc(y): 3})
            assert not (report.mask & 24).any()
            report.mask[loc(z)] |= 8
            fresh_grant(report, z, 3)
            reports = []
            relayed = False
            report_log = log.copy()
            while not report.settled:
                at_x = clock(report, x)[0]
                at_y = sum(clock(report, y))
                step(report, report_log)
                incoming = 3 + register(y)["incoming"].index(z)
                if not relayed and any(
                    int(b) % 8 == incoming and (int(b) // 8) & 8
                    for b in report.words(loc(y))[at_y:]
                ):
                    relayed = True
                    report.mask[loc(y)] |= 16
                    fresh_grant(report, y, 3)
                if clock(report, x)[0] > at_x:
                    reports.append(
                        [
                            at_x,
                            clock(report, x)[0],
                            bids(report),
                            [clock(report, s) for s in sources],
                        ]
                    )
            assert relayed and len(report_log) == 3 * TURNS
            shot.update(
                report=words(opening, report), report_log=report_log, x_receipts=reports
            )

            pad = Counter()
            if arm != "C3":
                pad[donor] += 3
            if arm != "direct":
                pad[sources[1]] += 1

            def purchase(who, amount):
                funds = pad.copy()
                if who is not None:
                    funds[who] += amount
                grant = {loc(s): n for s, n in funds.items()}
                survey = reserve(bank, grant)
                advance_reserved(survey, grant, limit=0)
                ledger = log.copy()
                finish(survey, ledger)
                return {"book": words(bank, survey), "retired": ledger[len(log) :]}

            watched = sorted(set(buyers).union(*(register(s)["doors"] for s in buyers)))
            zero = purchase(None, 0)
            cols = {str(n): {str(b): purchase(b, n) for b in buyers} for n in doses}
            visited = set(watched) | set(map(int, zero["book"]))
            for group in cols.values():
                for item in group.values():
                    visited.update(map(int, item["book"]))
            shot["survey"] = {
                "pad": pad,
                "watched": watched,
                "zero": zero,
                "columns": cols,
                "local": {
                    str(s): [int(bank.hand[loc(s)]), *clock(bank, s)] for s in visited
                },
            }
            observations[key] = shot
        return observations

    return {
        "donor": donor,
        **BASE["LAB"]["mount"](width, continuation=laboratory, pending_at_20=False),
    }


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--held", "--record"}:
        raise SystemExit("Enable assertions. Use --held for the reserved dose.")
    held = "--held" in sys.argv
    result = {str(w): capture(w, [192] if held else [48, 96]) for w in (14, 18)}
    data = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / ("held.json.gz" if held else "books.json.gz")
    if "--record" in sys.argv:
        with target.open("xb") as out:
            out.write(gzip.compress(data, mtime=0))
    assert gzip.decompress(target.read_bytes()) == data
    print(
        "One fixed launcher motor and all three source preparations reproduced.",
        target.name,
    )
