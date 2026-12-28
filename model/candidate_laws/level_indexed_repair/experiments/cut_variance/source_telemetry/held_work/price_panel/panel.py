"""Ask the native payer for each of three different tasks on independent copies."""

import argparse
import ctypes
from dataclasses import replace
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
HELD = HERE.parent
CUT = HELD.parents[1]
sys.path.insert(0, str(CUT.parent / "source_cone_geometry/pulse_diamond"))
from read import after_source, book, incidence, load  # noqa: E402

MASKS = (0, 4, 8, 12)
PAYEES = (22, 24, 2)
HOME = 11


def archive(seed):
    p = CUT / "nested_sources" if seed == 1501 else CUT
    return load(p / f"books-202-{seed}.json.gz")


def acquire():
    import numpy as np
    sys.path.insert(0, str(HELD))
    from measure import Settlement, advance_reserved, checkpoint, grants, prepare, reserve, since
    from engine import FIELDS, View, native

    result = {}
    action = np.asarray([HOME], dtype=np.int32)
    for seed in (1499, 1500, 1501):
        old = archive(seed)
        a = prepare(202, seed=seed, stock=4, reverse_priority=True)
        cold = Settlement(replace(a, mask=np.zeros_like(a.mask))).advance()
        for mask in MASKS:
            donors = grants(mask, old["sourcePairs"], "location")
            source = reserve(cold, donors)
            advance_reserved(source, donors)
            ref = book(old["modes"]["location"]["runs"][str(mask)]["words"])
            assert book(since(source, checkpoint(cold))) == {
                h: bytes(x & 7 for x in row) for h, row in ref.items()
            }
            assert source.settled and source.stock[HOME] == 1
            for extra in ([0, 1] if seed == 1499 else [0]):
                for payee in PAYEES:
                    bank = reserve(source, {HOME: 3})
                    start = checkpoint(bank)
                    if extra:
                        advance_reserved(bank, [HOME], limit=0)
                    assert np.array_equal(start, checkpoint(bank))
                    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))
                    refusals = []
                    for _ in range(6):
                        cut = int(bank.credit[HOME] + bank.debit[HOME])
                        status = native().mounted(ctypes.byref(view), bank.a.sink, bank.a.bea,
                                                  bank.front.shape[1], action.ctypes.data, 1)
                        if status == 8:
                            assert bank.credit[HOME] + bank.debit[HOME] == cut
                            refusals.append([cut, int(bank.credit[HOME])])
                            advance_reserved(bank, [HOME], limit=0)
                            assert bank.funding_log[HOME, cut][-1] == 1
                        elif status:
                            raise RuntimeError(f"unhandled payment status {status}")
                        elif int(bank.near[HOME, int(bank.words(HOME)[-1]) & 7]) == payee:
                            break
                    else:
                        raise AssertionError("funded task did not arrive within three turns")
                    result[f"{seed}/{mask}/{extra}/{payee}"] = dict(
                        refusals=refusals, words=since(bank, start))
    return result


def verify(doc):
    panels = {}
    seen = set()
    for seed in (1499, 1500, 1501):
        old = archive(seed)
        sites = {int(h): v for h, v in old["sites"].items()}
        for mask in MASKS:
            source = book(old["modes"]["location"]["runs"][str(mask)]["words"])
            state = after_source(sites, source)
            row = state[HOME]
            assert row["near"] == list(PAYEES)
            opening_stock = 4 + row["credit"] - row["debit"]  # 11 receives no source grant
            assert opening_stock == 1
            entry = row["credit"] + row["debit"]
            for extra in ([0, 1] if seed == 1499 else [0]):
                prices = []
                task_tickets = []
                for payee in PAYEES:
                    key = f"{seed}/{mask}/{extra}/{payee}"
                    seen.add(key)
                    arm = doc[key]
                    words = book(arm["words"])
                    records, _, _, sent, received, _, _ = incidence(state, words)
                    assert sent.keys() == received.keys()
                    assert all(origin == HOME for origin, _, _ in sent)
                    after_source(state, words)  # checks the complete paid door sequence
                    assert all((w & 7) < 3 for w in words[HOME])
                    tickets = sorted(sent, key=lambda t: records[sent[t]][1])
                    peers = [records[received[t]][0] for t in tickets]
                    assert peers[-1] == payee and payee not in peers[:-1]
                    # One free issue per spare opening unit. Each later issue
                    # needs a grant at the preceding local entry, with payees held.
                    refusal_cuts = [[entry + i, row["credit"]] for i in range(extra, len(tickets))]
                    assert arm["refusals"] == refusal_cuts
                    price = len(refusal_cuts)
                    steps = 1 + ((row["near"].index(payee) - row["hand"]) % 3)
                    assert len(tickets) == steps and price == steps - extra
                    prices.append(price)
                    t = tickets[-1]
                    task_tickets.append([list(t), list(records[sent[t]][1:3]),
                                         payee, list(records[received[t]][1:3])])
                assert sorted(prices) == [1-extra, 2-extra, 3-extra]
                panels[f"{seed}/{mask}/{extra}"] = dict(prices=prices, minimum=min(prices),
                                                          taskTickets=task_tickets)
    assert set(doc) == seen
    return panels


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    cli.add_argument("--read-only", action="store_true")
    args = cli.parse_args()
    if not __debug__ or args.record and args.read_only:
        cli.error("enable assertions and select one action")
    path = HERE / "panel.json"
    doc = json.loads(path.read_text())["arms"] if args.read_only else acquire()
    data = json.dumps(dict(arms=doc, panels=verify(doc)), sort_keys=True, separators=(",", ":")) + "\n"
    if args.record:
        path.write_text(data)
    assert data == path.read_text()
