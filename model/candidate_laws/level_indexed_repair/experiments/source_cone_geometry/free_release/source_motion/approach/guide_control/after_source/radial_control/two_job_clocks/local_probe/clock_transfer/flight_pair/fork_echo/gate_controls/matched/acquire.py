"""Fund a prompt answer after Y actually receives the standardized request."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path
from unittest.mock import patch

HERE = Path(__file__).resolve().parent
OPTICAL = run_path(str(HERE.parents[1] / "acquire.py"))
FLIGHT = OPTICAL["FLIGHT"]


def acquire(gate, width, meter=False):
    panels = []
    original_measure = FLIGHT["measure"]

    def watch(stage, paths, origin, landmarks, loc, reg, words, clock):
        import continuation

        trials = []
        panels.append(trials)
        c, p, y, f, o = landmarks
        (k,) = [h for h in reg(o)["incoming"] if h % 10**6 == 788063]
        pilot = 3 + reg(o)["incoming"].index(k)
        incoming = 3 + reg(y)["incoming"].index(o)
        original = continuation.reserve
        homes = (o, y, f, p, k)

        # The source and stock quotations operate on separate copies. Each
        # response is an actual isolated local payment with its peer's receipt.
        def quote(bank, h, steps):
            bids = []
            for n in range(steps + 2):
                g = {loc(h): n}
                fork = original(bank, g)
                continuation.advance_reserved(fork, g, limit=0)
                tickets = []
                for _ in range(steps):
                    ticket = FLIGHT["NATIVE"]["PAY"](fork, loc(h))
                    if ticket is None:
                        break
                    tickets.append(ticket)
                bids.append(tickets)
                if len(tickets) == steps:
                    break
            assert len(bids[-1]) == steps
            return bids

        active = {}
        retired = FLIGHT["retire"]

        def keep(bank, slot):
            if meter and slot == loc(y) and id(bank) in active:
                active[id(bank)]["collected"].append(sum(clock(bank, y)))
            return retired(bank, slot)

        opening = quote(stage, y, 3) if meter else None

        def equip(parent, grants):
            bank = original(parent, grants)
            if (
                parent is not stage
                or not isinstance(grants, dict)
                or grants.get(loc(y)) != 32
            ):
                return bank
            result = {}
            trials.append(result)
            tally = {"collected": []}
            active[id(bank)] = tally
            due = False
            marks = 0
            advance = bank.advance

            def step(limit=-1, reverse=False):
                nonlocal due, marks
                assert limit == 1 and not reverse
                if due:
                    # The ordinary controller has already scheduled its
                    # payments from the identified incoming event, if any.
                    due = False
                    result["cut"] = {str(h): sum(clock(bank, h)) for h in homes}
                    if meter:
                        result["meter"] = dict(
                            opening=opening,
                            collected=list(tally["collected"]),
                            funding=[
                                [v, list(ns)]
                                for (h, v), ns in bank.funding_log.items()
                                if h == loc(y) and v >= sum(clock(stage, y))
                            ],
                            source=quote(bank, c, 1),
                        )
                    result["reports"] = []
                    for amount in range(4):
                        purchase = {loc(y): amount}
                        branch = original(bank, purchase)
                        continuation.advance_reserved(branch, purchase, limit=1)
                        reports = {
                            str(h): branch.words(loc(h))[sum(clock(bank, h)) :]
                            .tobytes()
                            .hex()
                            for h in homes
                        }
                        result["reports"].append(reports)
                if marks >= gate:
                    # Enroll all four payload labels. The existing shutter
                    # inserts its fresh optical bit on this same opening.
                    bank.mask[loc(o)] |= 15
                before_o = sum(clock(bank, o))
                before_y = sum(clock(bank, y))
                value = advance(limit, reverse)
                marks += sum(int(w) % 8 == pilot for w in bank.words(loc(o))[before_o:])
                for j, w in enumerate(bank.words(loc(y))[before_y:], before_y + 1):
                    if (
                        "request" not in result
                        and int(w) % 8 == incoming
                        and int(w) & 128
                    ):
                        assert int(w) // 8 == 31
                        result["request"] = j
                        due = True
                return value

            bank.advance = step
            return bank

        with (
            patch.object(continuation, "reserve", equip),
            patch.dict(original_measure.__globals__, retire=keep),
        ):
            return original_measure(
                stage, paths, origin, landmarks, loc, reg, words, clock
            )

    with patch.dict(FLIGHT, measure=watch):
        ordinary = OPTICAL["capture"](width, "both", gate)
    groups = iter(panels)
    output = {}
    for guide, group in ordinary.items():
        for occupied, trial in group.items():
            for (name, book), record in zip(
                trial["runs"].items(), next(groups), strict=True
            ):
                assert "reports" in record
                output[f"{guide}/{occupied}/{name}"] = dict(
                    ordinary=book["words"], **record
                )
    assert next(groups, None) is None and len(output) == 32
    return output


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("gate", type=int, choices=[21, 32, 39, 73])
    cli.add_argument("--wide", action="store_true")
    cli.add_argument("--meter", action="store_true")
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions.")
    width = 18 if args.wide else 14
    trials = acquire(args.gate, width, args.meter)
    out = HERE / f"gate-{args.gate}-{width}.json.gz"
    if args.meter:
        receipts = {k: s.pop("meter") for k, s in trials.items()}
        assert trials == json.loads(gzip.decompress(out.read_bytes()))
        trials = receipts
        out = HERE / f"meter-{args.gate}-{width}.json.gz"
    raw = json.dumps(trials, sort_keys=True, separators=(",", ":")).encode()
    if args.record:
        with out.open("xb") as dst:
            dst.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(out.read_bytes()) == raw
    print(width, args.gate, "32 standardized shots with four local grant settings")
