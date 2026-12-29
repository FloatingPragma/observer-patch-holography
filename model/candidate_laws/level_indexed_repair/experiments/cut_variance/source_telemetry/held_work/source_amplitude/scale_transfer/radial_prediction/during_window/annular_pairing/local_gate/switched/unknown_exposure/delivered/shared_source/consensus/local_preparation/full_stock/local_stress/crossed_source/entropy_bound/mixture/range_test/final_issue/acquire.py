"""Probe a surveyed source before and after one enrolled boundary payment."""

from argparse import ArgumentParser
from array import array
import gzip
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent


def turn(bank, region):
    """Encode one actual turn of caller 229, with the inward payment followed to first exit."""
    hands = {}
    script = []
    final_index = None
    for _ in range(3):
        current = 229
        while True:
            side = hands.get(current, int(bank.hand[current]))
            receiver = int(bank.near[current, side])
            script.append(current)
            hands[current] = (side + 1) % 3
            if receiver not in region:
                if current in region:
                    assert final_index is None
                    final_index = len(script) - 1
                break
            current = receiver
    assert final_index is not None
    return script, final_index


def shorter(data, removed):
    result = dict(data)
    for h in removed:
        word = result[str(h)]
        assert word
        if len(word) == 2:
            del result[str(h)]
        else:
            result[str(h)] = word[:-2]
    return result


def run(parent, law):
    baseline = run_path(str(parent / "acquire.py"))
    tools = baseline["study"](law)
    _, relay, setup, rig, fields, _, _ = tools
    reserve = setup["radial"]["reserve"]
    fund = relay["fund"]
    region = next(c[2][8][0] for c in rig["cases"]() if c[0] == "1500/0/annulus")
    with gzip.open(relay["SURVEY"] / "books.json.gz", "rt") as f:
        archive = json.load(f)
    data = {}
    for arm, m, base, _, _, _, _, sites in setup["prefix"]["prepared_frames"]():
        if arm != "annulus" or m not in (10, 11):
            continue
        row = archive[f"1500/{m}/annulus"]["calls"]["229/open"]
        bank = reserve(base, {229: 288})
        origin = fund(bank, {229: 144})
        setup["move"](bank, {229: 144}, ring=region)
        assert rig["since"](bank, origin) == row[0]
        second = fund(bank, {229: 144})
        setup["move"](bank, {229: 3 * (93 - 48)}, ring=region)
        pre = rig["point"](bank)
        acts, final = turn(bank, region)
        payer, receiver = (116, 153) if m == 10 else (74, 105)
        assert acts[final] == payer
        path = array("i", acts)
        paid = reserve(bank, {})
        rig["pay"](paid, path)
        all_words = rig["since"](paid, pre)
        # Verify all recovered words through the enrolled cuts against the individual
        # local prefixes of the published uninterrupted second block.
        for arm_bank in (bank, paid):
            prefix = rig["since"](arm_bank, second)
            assert all(row[1][h].startswith(word) for h, word in prefix.items())
        full = int(paid.credit[receiver])
        final_pay = [
            e
            for e in baseline["events"](paid, bank, payer)
            if e[2:4] == ["send", receiver]
        ]
        final_receipt = [
            e
            for e in baseline["events"](paid, bank, receiver)
            if e[2:4] == ["receive", payer]
        ]
        assert len(final_pay) == len(final_receipt) == 1
        assert final_pay[0][4:] == final_receipt[0][4:] and final_receipt[0][1] == full
        before = reserve(bank, {})
        rig["pay"](before, array("i", acts[:final] + acts[final + 1 :]))
        rest_words = rig["since"](before, pre)
        assert rest_words == shorter(all_words, (payer, receiver))
        assert before.stock[payer] == paid.stock[payer] + 1
        assert before.stock[receiver] == paid.stock[receiver] - 1
        restored = reserve(before, {})
        rig["pay"](restored, array("i", [payer]))
        assert rig["since"](restored, pre) == all_words
        for field in fields:
            if field != "tape":
                assert np.array_equal(getattr(restored, field), getattr(paid, field)), (
                    field
                )
        assert (
            restored.remaining == paid.remaining
            and restored.funding_log == paid.funding_log
        )
        arms = {}
        for label, start in (
            ("93", bank),
            ("94", paid),
            ("hold", before),
            ("rescue", restored),
        ):
            out = baseline["run_probe"](start, False, True, tools)
            # Retain the independently identifiable endpoint records and bilateral dates.
            ends = {h: baseline["origin"](start, h) for h in (45, 66)}
            arms[label] = dict(
                origins=ends,
                words={str(h): out["words"][str(h)] for h in ends},
                direct=out["direct"],
                absorbed=out["absorbed"],
                issuedRequests=out["issuedRequests"],
                parkedActive=int((start.stock[start.a.active] - 1).sum()),
                catcherCount=relay["receipts"](
                    start,
                    receiver,
                    origin,
                    set(sites[receiver]["near"]) & region,
                    sites,
                ),
                originalProbeGrants=out["grants"],
            )
            print(m, label, out["direct"]["caller"], out["issuedRequests"], flush=True)
        assert arms["94"] == arms["rescue"]
        data[str(m)] = dict(
            arms=arms,
            markedPayer=payer,
            markedRecipient=receiver,
            payerEvent=final_pay[0],
            recipientEvent=final_receipt[0],
            fullTurn=all_words,
            withheldTurn=rest_words,
            issueNumberInTurn=final + 1,
            totalIssuesInTurn=len(acts),
            fundingAt229=[144, 144],
        )
        if len(data) == 2:
            break
    return data


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--law", type=Path)
    parser.add_argument("--parent", type=Path, default=HERE.parent)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable verification assertions.")
    law = args.law or next(p for p in HERE.parents if p.name == "level_indexed_repair")
    data = json.dumps(
        run(args.parent, law.resolve()), sort_keys=True, separators=(",", ":")
    ).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(data, mtime=0))
    assert gzip.decompress(path.read_bytes()) == data
