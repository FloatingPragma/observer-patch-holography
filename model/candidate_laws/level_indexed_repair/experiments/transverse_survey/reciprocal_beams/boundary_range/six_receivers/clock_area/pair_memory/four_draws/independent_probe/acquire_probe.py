"""Keep the four-source bank and release 47's independent unsteered units after clearance."""

from argparse import ArgumentParser
from array import array
from itertools import product
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from storage import pack  # noqa: E402

sys.path.insert(0, str(HERE.parent))
import acquire_four as four  # noqa: E402
from acquire_pair import HOMES  # noqa: E402

DOSE = 64
CALLER = 47
BUDGET = {h: 14 + 2 * (h in (15, 30)) for h in HOMES}
FINAL = {15: 3, 30: 1, 51: 3}


def prepare_history(cold, historic, masks, prior, masked):
    bank = four.prepare_first(cold, historic, masks[0])
    first = {h: int(bank.credit[h] + bank.debit[h]) for h in four.DONORS}
    stages = []
    replies = []
    for i, m in enumerate(masks[1:]):
        if i:
            before = four.checkpoint(bank)
            bank.advance()
            stages[-1]["clear"] = four.since(bank, before)
            assert bank.settled and (bank.stock[bank.a.active] == 1).all()
        start = {h: int(bank.credit[h] + bank.debit[h]) for h in four.DONORS}
        marked, separator = four.segment(bank, {h: 2 for h in four.DONORS})
        funded, source = four.segment(marked, four.grants(m, four.PAIRS, "location"))
        stage = dict(separator=separator, source=source)
        if masked:
            # Same number of actual grants at every report owner, with no query or
            # contingent early work. Clearance pays them by the ordinary service.
            bank = four.reserve(funded, BUDGET)
            four.advance_reserved(bank, BUDGET, limit=0)
            assert not bank.remaining
        else:
            bank, stage["comparison"], agree = four.report(
                funded, "truth", first, start
            )
            replies.append(not agree)
        stages.append(stage)
    if not masked:
        assert stages == prior["stages"] and sum(replies) % 2 == sum(masks) % 2
    return bank, stages


def final(bank, send):
    bank = four.reserve(bank, FINAL)
    start = four.checkpoint(bank)
    four.advance_reserved(bank, FINAL, limit=0)
    if send:
        four.pay(bank, array("i", [15]) * 3)
    four.pay(bank, array("i", [51]) * 3)
    window = four.since(bank, start)
    start = four.checkpoint(bank)
    bank.advance()
    assert (
        bank.settled and not bank.remaining and (bank.stock[bank.a.active] == 1).all()
    )
    return bank, window, four.since(bank, start)


def measure(bank):
    shots = []
    bank = four.reserve(bank, {CALLER: DOSE})
    for _ in range(DOSE):
        begin = four.checkpoint(bank)
        four.advance_reserved(bank, [CALLER])
        assert bank.settled and (bank.stock[bank.a.active] == 1).all()
        shots.append(four.since(bank, begin))
    assert not bank.remaining
    return shots


def stop_control(bank):
    # Use the same enrollment and registered target as the free-return apparatus.
    planned_reply = run_path(str(HERE.parents[4] / "free_return/acquire.py"))[
        "planned_reply"
    ]
    n, path, contact = planned_reply(bank, 13)
    prefix = four.reserve(bank, {CALLER: n})
    for _ in range(n - 1):
        four.advance_reserved(prefix, [CALLER])
    begin = four.checkpoint(prefix)
    four.advance_reserved(prefix, [CALLER], limit=0)
    four.pay(prefix, array("i", path[:contact]))
    assert prefix.stock[13] == 2 and (prefix.stock[prefix.a.active] == 2).sum() == 1
    to_contact = four.since(prefix, begin)
    before = four.checkpoint(prefix)
    held = four.since(prefix, before)
    prefix.advance()
    onward = four.since(prefix, before)
    assert prefix.settled and not prefix.remaining
    return dict(grant=n, contact=to_contact, held=held, onward=onward)


def acquire():
    historic = four.source_archive(1502)
    cold = four.Settlement(
        four.prepare(202, seed=1502, stock=4, reverse_priority=True)
    ).advance()
    prior = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    out = {}
    for masks in product(range(2), repeat=4):
        label = "".join(map(str, masks))
        entry = {}
        for masked in (False, True):
            source, stages = prepare_history(
                cold, historic, masks, prior[label], masked
            )
            if masked:
                entry["maskedStages"] = stages
            for choice in (
                (("quiet", False),) if masked else (("off", False), ("on", True))
            ):
                name, send = choice
                bank, window, clear = final(source, send)
                if not masked and send == bool(sum(masks) % 2):
                    assert window == prior[label]["final"]
                row = dict(final=window, clear=clear, flights=measure(bank))
                if label == "0000" and name == "off":
                    row["control"] = stop_control(bank)
                entry[name] = row
        out[label] = entry
    return out


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opts = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    result = pack(acquire())
    target = HERE / "books.json.gz"
    if opts.record:
        target.write_bytes(gzip.compress(result, mtime=0))
    assert gzip.decompress(target.read_bytes()) == result
    print(
        "Reproduced the two final interventions, masked comparison funding, free probes and held return."
    )
