"""Launch the source circuit from its neighbour and time it at both ends."""

import gzip
import json
from functools import partial
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
GUIDE, retire = LAB["GUIDE"], LAB["retire"]
PAY = GUIDE["LAB"]["OLD"]["WORK"]


def send_report(bank, loc, register, c, relay, motor, word):
    from continuation import advance_reserved, reserve

    # The detector receives only C's own words and C's registered contacts.
    counting = False
    elapsed = None
    ticks = 0
    for entry in bytes.fromhex(word):
        op = entry % 8
        if op < 3 and register(c)["doors"][op] == relay:
            counting = True
        if counting and op >= 3:
            peer = register(c)["incoming"][op - 3]
            if peer == motor:
                ticks += 1
            if peer == relay:
                elapsed = ticks
                break
    assert elapsed is not None
    payer = loc(c)
    report = reserve(bank, {payer: 3})
    assert not int(report.mask[payer]) & 16
    if elapsed >= 3:
        report.mask[payer] |= 16
    advance_reserved(report, {payer: 3}, limit=0)
    for _ in range(3):
        payment = PAY(report, payer)
        assert payment
        retire(report, loc(register(c)["doors"][payment[2] % 8]))
    report.advance()
    assert report.settled
    return report


def experiment(
    start,
    ring,
    loc,
    register,
    words,
    clock,
    bids,
    *,
    emitters,
    hold=False,
    report=False,
):
    from continuation import advance_reserved, reserve

    c, first = ring[:2]
    e = 2
    (dc,) = set(register(c)["doors"]) - {first, e}
    de = 7
    assert de in register(e)["doors"] and {de, dc, e}.isdisjoint(ring)
    assert {de, dc}.isdisjoint(register(dc)["doors"] + register(de)["doors"])
    funds = [loc(e)] if start.stock[loc(e)] == 0 else []
    quiet = reserve(start, funds)
    advance_reserved(quiet, funds)
    assert quiet.settled and not words(start, quiet)
    jobs = []
    for _ in range(3):
        trial = reserve(quiet, [loc(e)])
        advance_reserved(trial, [loc(e)], limit=0)
        pay = PAY(trial, loc(e))
        assert pay
        catch = register(e)["doors"][pay[2] % 8]
        if catch == c:
            break
        retire(trial, loc(catch))
        trial.advance()
        assert trial.settled
        jobs.append(words(quiet, trial))
        quiet = trial
    assert catch == c
    panel = {}
    for mark in (2, 6):
        for arm in (
            ("replace0", "replace3", "replace4")
            if hold
            else ("occupied", "vacant", "withheld", "intercept")
        ):
            pre = reserve(quiet, [])
            if arm == "vacant":
                retire(pre, loc(c))
            power = {
                loc(h): 3 * LAB["TURNS"] + 1 - int(pre.stock[loc(h)]) for h in (de, dc)
            }
            bank = reserve(pre, {**power, loc(e): 1, loc(c): int(hold)})
            advance_reserved(bank, power, limit=0)
            n = 0
            c_marks = 0
            handling = {}
            sent = arrived = caught = False
            while not bank.settled:
                lo_e, lo_c = (sum(clock(bank, h)) for h in (e, c))
                LAB["advance_clocks"](bank, loc, register, clock, (de, dc))
                for h, lo in ((e, lo_e), (c, lo_c)):
                    for ver, raw in enumerate(bank.words(loc(h))[lo:], lo + 1):
                        op = int(raw) % 8
                        if op < 3:
                            continue
                        peer = register(h)["incoming"][op - 3]
                        if (h, peer) == (e, de):
                            n += 1
                        elif (h, peer) == (c, dc):
                            c_marks += 1
                        elif (h, peer) == (e, c):
                            assert sent and not arrived
                            retire(bank, loc(e))
                            arrived = True
                        elif (h, peer) == (c, e) and (arm == "intercept" or hold):
                            assert sent and not caught
                            retire(bank, loc(c))
                            caught = True
                            handling["caught"] = [ver, c_marks]
                if (
                    hold
                    and caught
                    and "replaced" not in handling
                    and c_marks >= handling["caught"][1] + int(arm[-1])
                ):
                    advance_reserved(bank, [loc(c)], limit=0)
                    handling["replaced"] = [sum(clock(bank, c)), c_marks]
                if n == mark and arm != "withheld" and not sent:
                    bank.mask[loc(e)] |= 8
                    advance_reserved(bank, [loc(e)], limit=0)
                    sent = True
            if arm == "vacant":
                retire(bank, loc(c))
            assert arrived == (arm == "occupied" or hold) and caught == (
                arm == "intercept" or hold
            )
            assert all(bank.stock[loc(h)] == pre.stock[loc(h)] for h in (e, c))
            fresh = words(pre, bank)
            report_words = {}
            if report:
                reported = send_report(bank, loc, register, c, first, dc, fresh[str(c)])
                report_words = words(bank, reported)
                assert [len(b) for b in bids(bank)] == [len(b) for b in bids(reported)]
                bank = reported
            probes = {}
            for h in emitters:
                shot = reserve(bank, [loc(h)])
                advance_reserved(shot, [loc(h)])
                assert shot.settled
                probes[str(h)] = words(bank, shot)
            panel[f"{mark}/{arm}"] = dict(
                prior={h: bytes(pre.words(loc(int(h)))).hex() for h in fresh},
                words=fresh,
                probes=probes,
                opening_bids=bids(pre),
                closing_bids=bids(bank),
            )
            if hold:
                panel[f"{mark}/{arm}"]["handling"] = handling
            if report:
                panel[f"{mark}/{arm}"]["report"] = report_words
    return {"guide": jobs, "clocks": [de, dc], "emitter": e, "books": panel}


if __name__ == "__main__":
    if not __debug__ or set(sys.argv[1:]) - {"--record", "--hold", "--report"}:
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    registered = GUIDE["load"](HERE.parents[2] / "books.json.gz")
    data = {}
    for width in (14, 18):
        emitters = tuple(
            map(int, registered[str(width)]["trials"]["C3"]["continuation"])
        )
        assert len(emitters) == 3
        data[width] = GUIDE["capture"](
            width,
            False,
            prepared=partial(
                experiment,
                emitters=emitters,
                hold=bool({"--hold", "--report"} & set(sys.argv)),
                report="--report" in sys.argv,
            ),
        )
    raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    target = HERE / (
        "reports.json.gz"
        if "--report" in sys.argv
        else "held.json.gz"
        if "--hold" in sys.argv
        else "remote.json.gz"
    )
    if "--record" in sys.argv:
        with target.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Both observers' clocks and the following probe flights reproduced.")
