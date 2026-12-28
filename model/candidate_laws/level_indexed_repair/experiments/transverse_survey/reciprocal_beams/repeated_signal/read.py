"""Match repeated distal arrivals and separate pilot receipts using the two books."""

from argparse import ArgumentParser
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read_beams import (  # noqa: E402
    AMP,
    CHAIN,
    N,
    after_source,
    book,
    incidence,
    load,
    one_column,
    stamp,
)


def read_window(state, emitter, catcher, pilot, raw, first_period):
    records, _, _, sent, hit, _, _ = incidence(state, book(raw))
    assert sent.keys() == hit.keys()
    inlets = sorted(t for t in sent if t[0] == emitter and records[hit[t]][0] in CHAIN)
    assert len(inlets) == 3 * N and sum(t[0] == emitter for t in sent) == 9 * N
    checked = set()
    captures = []
    routes = []
    for k, first in enumerate(inlets, 1):
        path = [emitter]
        t = first
        while True:
            assert t not in checked
            checked.add(t)
            i = hit[t]
            h, entry, _, _, _, _ = records[i]
            path.append(h)
            if h not in CHAIN:
                break
            next_record = records[i + 1]
            assert (
                next_record[0] == h
                and next_record[1] == entry + 1
                and next_record[3] < 3
            )
            t = next_record[4]
            assert sent[t] == i + 1
        routes.append(tuple(path))
        if h == catcher:
            captures.append(
                stamp((first, records[sent[first]][:3], t, records[hit[t]][:3]), k - 1)
            )
    assert routes == first_period * 3
    assert checked == set(inlets) | {t for t in sent if t[0] in CHAIN}
    assert len(captures) == 3
    for row in captures:
        row["emitterCreditFromMount"] = row["issue"][2] - state[emitter]["credit"]
        row["catcherCreditFromMount"] = row["receipt"][2] - state[catcher]["credit"]
    visits = sorted(
        (r[1], r[2], r[4]) for r in records if r[0] == catcher and r[3] >= 3
    )
    pulses = [
        (entry, credit, ticket)
        for entry, credit, ticket in visits
        if ticket[0] == pilot
    ]
    assert len(pulses) == (2 if pilot is not None else 0)
    assert len(visits) == 3 + len(pulses)
    if pilot is not None:
        assert sum(t[0] == pilot for t in sent) == 6
        assert all(
            captures[i]["receipt"][1] < entry < captures[i + 1]["receipt"][1]
            for i, (entry, _, _) in enumerate(pulses)
        )
    intervals = []
    for a, b in zip(captures, captures[1:]):
        emit = b["issue"][2] - a["issue"][2]
        catch = b["receipt"][2] - a["receipt"][2]
        assert b["shot"] - a["shot"] == N
        assert (emit, catch) == (55, 1 if pilot is None else 2)
        intervals.append(
            dict(
                emitterCredits=emit,
                catcherCredits=catch,
                shots=N,
                receiverPeriodOverEmitterPeriod=str(Fraction(catch, emit)),
            )
        )
    return dict(
        emitter=emitter,
        catcher=catcher,
        pilot=pilot,
        signals=captures,
        pilotReceipts=pulses,
        intervals=intervals,
    )


def read():
    source = load(AMP / "parity_report/recovery/held/books.json.gz")
    base = {int(h): r for h, r in source["sites"].items()}
    single = load(HERE.parent / "books.json.gz")
    repeated = load(HERE / "books.json.gz")
    results = {}
    for m in (0, 8):
        state = after_source(
            base, book(source["modes"]["location"]["runs"][str(m)]["words"])
        )
        for emitter, catcher, controller in ((47, 9, 18), (9, 47, 26)):
            routes, _ = one_column(
                state, single[f"1502/{m}"][f"open/{emitter}"], emitter, False
            )
            assert sum(r[-1] == emitter for r in routes) == 55
            assert sum(r[-1] == catcher for r in routes) == 1
            for mode, pilot in (("base", None), ("pilot", controller)):
                key = f"{m}/{emitter}/{mode}"
                results[key] = read_window(
                    state, emitter, catcher, pilot, repeated[key], routes
                )
    for emitter, shift, credit in ((47, 21, 8), (9, 3, 1)):
        for mode in ("base", "pilot"):
            a, b = (results[f"{m}/{emitter}/{mode}"] for m in (0, 8))
            assert a["intervals"] == b["intervals"]
            for x, y in zip(a["signals"], b["signals"]):
                assert x["shot"] - y["shot"] == shift
                assert (
                    x["emitterCreditFromMount"] - y["emitterCreditFromMount"] == credit
                )
                assert x["catcherCreditFromMount"] == y["catcherCreditFromMount"]
    assert repeated.keys() == results.keys()
    return results


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(read(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert raw == path.read_text()
    print(
        "24 distal signals, eight separate pilot receipts and all 16 paired intervals verified."
    )
