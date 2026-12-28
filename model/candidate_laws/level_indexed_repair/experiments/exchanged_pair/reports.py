"""Compare the installed observer journals and live clock reports through the two held receipts."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

from numpy import array_equal

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[1]
sys.path.insert(0, str(LAW))
from engine import Settlement, prepare
from continuation import advance_reserved, reserve

SEED = 1777
HOMES = (0, 8)
TARGETS = {0: (205, 101, (5, 0, 34)), 8: (189, 93, (7, 0, 32))}
ARCHIVE = HERE / "witnesses.json.gz"


def digest(value):
    return sha256(
        json.dumps(value, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


def direct_state(bank):
    return {
        name: getattr(bank, name).tolist()
        for name in ("first", "direct", "offer", "ack")
    }


def acquire(parent, sources):
    run = reserve(parent, sources)
    advance_reserved(run, sources, limit=0)
    events = {u: [] for u in HOMES}
    forward = None
    while not run.settled:
        before = run.credit + run.debit
        known, pages, masks, issues = (
            getattr(run, field).copy() for field in ("known", "page", "mask", "sent")
        )
        advance_reserved(run, limit=1)
        after = run.credit + run.debit
        for u in (*HOMES, 25):
            # 25 is a witness that the value at 8 was communicated by a paid
            # issue. Only its specific receipt inside 8's local prefix is used.
            if after[u] == before[u] or (u in TARGETS and before[u] >= TARGETS[u][0]):
                continue
            if u == 25:
                if after[u] != before[u] + 1:
                    continue
                x = int(run.words(u)[before[u]]) & 7
                if x < 3 or int(run.priority[u, x - 3]) != 8 or issues[8, 1] + 1 != 32:
                    continue
                assert forward is None and run.sent[8, 1] == 32 and run.near[8, 1] == 25
                forward = dict(
                    ticket=[8, 1, 32],
                    receiver=25,
                    entry=int(after[25]),
                    credit=int(run.credit[25]),
                    carried=known[8].tolist(),
                    merged=run.known[25].tolist(),
                )
                continue
            assert after[u] == before[u] + 1
            word = int(run.words(u)[before[u]])
            op = word & 7
            v = int(run.priority[u, op - 3] if op >= 3 else run.near[u, op])
            payer = v if op >= 3 else u
            recipient = u if op >= 3 else v
            side = run.near[payer].tolist().index(recipient)
            ticket = (payer, side, int(run.sent[payer, side]))
            assert run.sent[payer, side] == issues[payer, side] + 1
            row = dict(
                kind="receipt" if op >= 3 else "issue",
                entry=int(after[u]),
                credit=int(run.credit[u]),
                peer=v,
                ticket=ticket,
                word=word,
                heldStock=int(run.stock[u]),
                nextDoor=int(run.hand[u]),
                issuedCounts=run.sent[u].tolist(),
                carriedClock=known[payer].tolist(),
                carriedPages=pages[payer].tolist(),
                carriedMask=int(masks[payer]),
                retainedClock=run.known[u].tolist(),
                retainedPages=run.page[u].tolist(),
                retainedMask=int(run.mask[u]),
            )
            if u in (0, parent.a.bea):
                idx = int(u == parent.a.bea)
                row["ownFrontThroughCredit"] = run.front[idx, : run.credit[u]].tolist()
                if {u, v} == {0, parent.a.bea}:
                    # This includes values at BOTH ends of the installed
                    # handshake; it is a separate check on that contact.
                    row["directApparatusAfterContact"] = direct_state(run)
            events[u].append(row)
    return run, events, forward


def compare():
    examples = json.loads(gzip.decompress(ARCHIVE.read_bytes()))
    (source,) = [r for r in examples if r["seed"] == SEED]
    assert tuple(source["grants"]) == HOMES
    parent = Settlement(prepare(level=0, seed=SEED, placement=1, stock=4)).advance()
    (baseline,) = [
        r for r in json.loads((HERE / "results.json").read_bytes()) if r["seed"] == SEED
    ]
    assert parent.fingerprint() == baseline["opening"] and parent.a.bea == 11
    both, joint, forward_pair = acquire(parent, HOMES)
    outcomes = {}
    for u in HOMES:
        single, lone, forward_one = acquire(parent, [u])
        assert array_equal(parent.near, single.near) and array_equal(
            single.near, both.near
        )
        assert array_equal(parent.priority, single.priority) and array_equal(
            single.priority, both.priority
        )
        end, credit, target = TARGETS[u]
        for run, log in ((both, joint[u]), (single, lone[u])):
            assert (log[-1]["entry"], log[-1]["credit"], log[-1]["ticket"]) == (
                end,
                credit,
                target,
            )
        # Compare the full installed journal API, with source funding, only
        # up to the named local event. Keep its measurement scope separate
        # from taking the neutral forwarding register's live value at payment.
        both_journal = list(both.journal(u))[: end + 1]
        one_journal = list(single.journal(u))[: end + 1]
        assert both_journal == one_journal and len(both_journal) == end + 1
        same_front = "latestForeignCredit" in both_journal[-1]
        assert same_front == (u == 0)
        parent_size = int(parent.credit[u] + parent.debit[u])
        for run, archived in [
            (both, source["both"]),
            (
                single,
                next(c["single"] for c in source["singleControls"] if c["source"] == u),
            ),
        ]:
            assert (
                run.words(u)[parent_size:end].tobytes().hex()
                == archived["local"][str(u)]["words"][: 2 * (end - parent_size)]
            )
        rows = []
        for a, b in zip(joint[u], lone[u], strict=True):
            different = [k for k in a if a[k] != b[k]]
            assert different == (
                ["carriedClock", "retainedClock"]
                if u == 8 and a["entry"] >= 185
                else []
            )
            rows.append(
                dict(
                    entry=a["entry"],
                    credit=a["credit"],
                    kind=a["kind"],
                    ticket=a["ticket"],
                    jointCarried=a["carriedClock"],
                    singleCarried=b["carriedClock"],
                    jointRetained=a["retainedClock"],
                    singleRetained=b["retainedClock"],
                    differingFields=different,
                    jointFullReadoutSHA256=digest(a),
                    singleFullReadoutSHA256=digest(b),
                )
            )
        outcomes[str(u)] = dict(
            publicJournalEqual=True,
            publicJournalSHA256=digest(both_journal),
            fullPublicEntriesComparedIncludingOpening=len(both_journal),
            clockFrontInstalled=same_front,
            liveLocalRows=rows,
        )
        if u == 8:
            assert forward_pair["carried"] == [100, 99] and forward_one["carried"] == [
                99,
                98,
            ]
            assert (
                forward_pair["carried"] == joint[u][2]["carriedClock"]
                and forward_one["carried"] == lone[u][2]["carriedClock"]
            )
            outcomes[str(u)]["receiptOfForwardedReportAt25"] = {
                "joint": forward_pair,
                "single": forward_one,
            }
    return dict(
        seed=SEED,
        placement=1,
        clockOwners=[0, 11],
        opening=parent.fingerprint(),
        acquisitionSHA256=sha256(ARCHIVE.read_bytes()).hexdigest(),
        commonFields="Contact, word and mask, event entry and own credit, next door, stocks, outgoing counts, carried and retained original pages. Compared on unchanged contacts/order. The installed public journals include the local funding record.",
        instrumentation="The two owners retain a per-credit foreign front. Every working station accepts, merges and forwards the two owners' clock reports. All sampled report values are on actual payments; the third station 25 confirms the forwarded payload. At a direct 0/11 contact the extra apparatus fields are jointly checked, without giving either owner a remote funding log.",
        readings=outcomes,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = compare()
    serialized = json.dumps(data, indent=2, ensure_ascii=False) + "\n"
    target = HERE / "reports.json"
    if args.write:
        target.write_text(serialized)
    else:
        assert target.read_text() == serialized
    print(
        "0's four full live readings agree; 8's later five clock reports distinguish the sources."
    )
