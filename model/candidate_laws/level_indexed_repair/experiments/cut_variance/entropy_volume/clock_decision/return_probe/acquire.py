"""Native 45-to-66 requests with receipt-triggered direct and relayed returns."""

import argparse
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
CUT = HERE.parents[2]
sys.path[:0] = [str(CUT / "shared_echo"), str(CUT)]
from echo import Settlement, advance_reserved, events, np, prepare, reserve  # noqa: E402
from acquire import grants, paid_words, settle  # noqa: E402

PLACES = (2, 3, 6, 7, 10, 11, 14, 15)
CALLER, ECHO = 45, 66
FUNDING = [26] * 11 + [144] * 10
CODES = {7: 4, 8: 8, 9: 16}


def archive(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def paid(route):
    return {
        home: bytes(w & 7 for w in bytes.fromhex(words))
        for home, words in route.items()
    }


def four_dates(request, remote_trigger, response, home_hit):
    a, b, c, d = request[1], remote_trigger[1], response[1], home_hit[1]
    assert request[4:] == remote_trigger[4:] and response[4:] == home_hit[4:]
    assert remote_trigger[0] < response[0] and request[0] < home_hit[0]
    return dict(
        request=request[4],
        reply=response[4],
        caller=[a, d],
        responder=[b, c],
        elapsed=d - a,
        waiting=c - b,
    )


def run(clear, reference, codes, endpoint_books, funded_rank=None):
    extra = [ECHO] * 3 if funded_rank else []
    # A reservation sizes the journal. Only FUNDING is admitted at launch.
    bank = reserve(clear, FUNDING + extra)
    advances = FUNDING
    enrolled = sorted(codes)
    first_ordinal = int(clear.sent[CALLER, clear.near[CALLER].tolist().index(ECHO)])
    assert not np.any(bank.mask & 28)
    triggers = {}
    armed_at = {}
    last_credit = int(clear.credit[ECHO])
    while len(triggers) < len(enrolled):
        advance_reserved(bank, advances, limit=1)
        advances = []
        if bank.credit[ECHO] != last_credit:
            last_credit = int(bank.credit[ECHO])
            for e in events(bank, clear, ECHO):
                if e[2] != "receive" or e[3] != CALLER:
                    continue
                n = e[4][2] - first_ordinal
                if n not in codes or n in triggers:
                    continue
                bank.mask[ECHO] |= codes[n]
                triggers[n] = e
                armed_at[n] = int(bank.credit[ECHO])
        assert not bank.settled or len(triggers) == len(enrolled)
    # A funded gate uses a single enrolled ticket. The additional funding is
    # admitted at the first half-visit boundary following that receipt.
    assert not funded_rank or enrolled == [funded_rank]
    if funded_rank:
        for home, prefix in paid(paid_words(clear, bank)).items():
            assert prefix == reference[home][: len(prefix)]
        arming_entry = int(bank.credit[ECHO] + bank.debit[ECHO])
    advance_reserved(bank, extra)
    assert bank.settled and not bank.remaining
    ends = events(bank, clear, ECHO)
    homes = events(bank, clear, CALLER)
    for h in (CALLER, ECHO):
        endpoint_books[str(h)] = paid_words_for(bank, clear, h).hex()
    if not extra:
        assert paid(paid_words(clear, bank)) == reference
    out = {}
    for n, trigger in triggers.items():
        code = codes[n]
        (request,) = [e for e in homes if e[2] == "send" and e[4] == trigger[4]]
        # Until the gate, both endpoint histories agree with the original
        # unlabelled experiment, including this exact request on both sides.
        for h, page in ((ECHO, trigger), (CALLER, request)):
            prefix_length = page[0] - int(clear.credit[h] + clear.debit[h])
            suffix = paid_words_for(bank, clear, h)
            assert (
                bytes(x & 7 for x in suffix[:prefix_length])
                == reference[str(h)][:prefix_length]
            )
        later = [
            e for e in ends if e[0] > trigger[0] and e[2] == "send" and e[3] == CALLER
        ]
        if later:
            reply = later[0]
            (receipt,) = [e for e in homes if e[2] == "receive" and e[4] == reply[4]]
            assert (reply[5] & code) == code
            direct = four_dates(request, trigger, reply, receipt)
        else:
            direct = None
        returns = [e for e in homes if e[2] == "receive" and code and e[5] & code]
        first = returns[0] if returns else None
        if funded_rank:
            assert direct is not None
            # All three doors were funded by the next paying half-visit.
            assert direct["responder"][1] == armed_at[n]
            next_three = [e for e in ends if e[0] > arming_entry and e[2] == "send"][:3]
            assert len(next_three) == len({e[3] for e in next_three}) == 3
            assert reply in next_three
        out[str(n)] = dict(
            enteredAt=trigger[0],
            sourceReceipt=trigger[1],
            armedAtResponderCredit=armed_at[n],
            sourceTicket=trigger[4],
            callerIssue=request[1],
            direct=direct,
            firstMarkedAtCaller=first,
        )
    return out


def paid_words_for(bank, clear, h):
    return bytes(bank.words(h)[int(clear.credit[h] + clear.debit[h]) :])


def acquire():
    out = {}
    mats = CUT / "entropy_volume/material_probe"
    for seed in (1500, 1501):
        prior = archive(
            (CUT if seed == 1500 else CUT / "nested_sources")
            / f"books-202-{seed}.json.gz"
        )
        raw = archive(mats / f"paired-{seed}.json.gz")
        setup = prepare(202, seed=seed, stock=4, reverse_priority=True)
        root = Settlement(replace(setup, mask=setup.mask & np.uint8(3))).advance()
        out[seed] = {}
        for m in PLACES:
            opening = settle(root, grants(m, prior["sourcePairs"], "location"))
            assert paid(paid_words(root, opening)) == paid(
                prior["modes"]["location"]["runs"][str(m)]["words"]
            )
            old = paid(raw[str(m)]["11+10"])
            books = {
                key: {}
                for key in ("ordinary", "swapped", "silent", "funded8", "funded9")
            }
            ordinary = run(opening, old, CODES, books["ordinary"])
            swapped = run(opening, old, {7: 16, 8: 8, 9: 4}, books["swapped"])
            silent = run(opening, old, {7: 0, 8: 0, 9: 0}, books["silent"])
            for n in CODES:
                x, y, z = [item[str(n)] for item in (ordinary, swapped, silent)]
                assert x["direct"] == y["direct"] == z["direct"]
                assert z["firstMarkedAtCaller"] is None
                first_x, first_y = x["firstMarkedAtCaller"], y["firstMarkedAtCaller"]
                assert (first_x[:5] if first_x else None) == (
                    first_y[:5] if first_y else None
                )
            funded = {
                str(n): run(opening, old, {n: CODES[n]}, books[f"funded{n}"], n)[str(n)]
                for n in (8, 9)
            }
            out[seed][m] = dict(passive=ordinary, funded=funded, endpointBooks=books)
            print(
                seed,
                m,
                [
                    (v["direct"]["elapsed"], v["direct"]["waiting"])
                    for v in funded.values()
                ],
                flush=True,
            )
    return out


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification needs assertions")
    data = json.dumps(acquire(), indent=2, sort_keys=True) + "\n"
    path = HERE / "returns.json"
    if args.record:
        path.write_text(data)
    else:
        assert path.read_text() == data
