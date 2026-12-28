"""Exact physical-address prefix on the implicit complete sphere, compared with the patch."""

import argparse
from collections import Counter, defaultdict
import json
import sys
import numpy as np

from run import FACE, FAMILIES, HERE, PATH

sys.path.insert(0, str(HERE.parent))
from patch_addresses import M, LEVEL, address, vertices, opposite_side

VISITED = sorted(set(FACE + PATH))
BY_ADDRESS = {address(u): u for u in range(M.sink)}


def other(station, side):
    home, lane = station
    neighbor, back = opposite_side(LEVEL, home, side)
    return (neighbor, 1 - lane), back


def audit_geometry():
    table = {}
    collar = set()
    for u in VISITED:
        a = address(u)
        collar.add(a[0])
        assert a[0] % 257 != 139
        ordered = []
        for side in range(3):
            b, back = other(a, side)
            collar.add(b[0])
            assert b[0] % 257 != 139
            assert other(b, back) == (a, side)
            assert address(int(M.near[u, side])) == b
            x, y = vertices(a[0]), vertices(b[0])
            assert x[side] == y[(back + 1) % 3] and x[(side + 1) % 3] == y[back]
            ordered.append(BY_ADDRESS[b])
        patch = M.priority[u].tolist()
        whole = sorted(ordered, key=address)
        table[u] = dict(
            home=str(a[0]),
            lane=a[1],
            drainResidue=a[0] % 257,
            doors=ordered,
            patchPriority=patch,
            physicalPriority=whole,
        )
    return table, collar


def arm(sign, family, setting):
    # Sparse maps allocate only visited sites. A working site absent from the
    # maps has one resident, zero credits and a blank book.
    direction = 1 if sign == "positive" else -1
    hands = {}
    steps = [(u, FACE[(i + direction) % len(FACE)]) for i, u in enumerate(FACE)]
    for u, v in steps + list(zip(PATH[1:-1], PATH[2:])):
        hands[address(u)] = next(
            s for s in range(3) if other(address(u), s)[0] == address(v)
        )
    masks = defaultdict(int, {address(u): int(M.mask[u]) for u in M.sources})
    early, late = FAMILIES[family]
    if setting != "blank":
        masks[address(11)] = 4
        if setting == "together":
            masks[address(early)] = 3
        else:
            masks[address(early)], masks[address(late)] = (
                (1, 2) if setting == "forward" else (2, 1)
            )
    credits, ordinals = Counter(), Counter()
    pages, reported = defaultdict(dict), defaultdict(Counter)
    first_side, offer, confirmation = {}, {}, []
    source, reader_a, reader_b = address(11), address(4), address(13)
    records = []
    changed_words = []
    receiver_logs = {4: [], 13: []}
    while credits[reader_a] < 2:
        side = hands[source]
        target, _ = other(source, side)
        assert target[0] % 257 != 139 and 0 <= target[0] < 20 * 4**LEVEL
        hands[source] = (side + 1) % 3
        first_side.setdefault(source, side)
        ordinals[source, side] += 1
        credits[target] += 1
        mask = masks[source]
        u, v = BY_ADDRESS[source], BY_ADDRESS[target]
        assert v in VISITED
        records.append(
            [u, credits[source], side, ordinals[source, side], v, credits[target], mask]
        )
        priority = sorted(other(target, k)[0] for k in range(3))
        patch_slot = M.priority[v].tolist().index(u)
        whole_slot = priority.index(source)
        if whole_slot != patch_slot:
            changed_words.append(
                dict(
                    ticket=len(records),
                    receiver=v,
                    credit=credits[target],
                    patchSlot=patch_slot,
                    wholeSlot=whole_slot,
                    patchByte=8 * mask + 3 + patch_slot,
                    wholeByte=8 * mask + 3 + whole_slot,
                )
            )
        before = masks[target]
        masks[target] |= mask
        bits = masks[target]
        if before != bits and bits.bit_count() == 2:
            assert bits not in pages[target]
            pages[target][bits] = (v, credits[target])
        for pair, page in pages[source].items():
            pages[target].setdefault(pair, page)
        for author, num in reported[source].items():
            reported[target][author] = max(reported[target][author], num)
        if target in (reader_a, reader_b):
            reporter = reader_a if target == reader_b else reader_b
            reported[target][target] = credits[target]
            receiver_logs[v].append(
                [
                    credits[target],
                    reported[target][reporter],
                    first_side[source] if source == reporter else None,
                ]
            )
            if target == reader_b and source == reader_a:
                offer = pages[source].copy()
            if target == reader_a and source == reader_b:
                confirmation = [
                    (k, w, cc, credits[target])
                    for k, (w, cc) in offer.items()
                    if (w, cc) == pages[target].get(k)
                ]
        source = target
        assert len(records) <= 17

    def labels(pair):
        return [i for i in range(5) if (1 << i) & pair]

    final_pages = [[*labels(k), w, c] for k, (w, c) in pages[reader_a].items()]
    assert pages[reader_a] == pages[reader_b]
    return dict(
        tickets=records,
        changedWords=changed_words,
        receiverLogs=receiver_logs,
        commonPages=final_pages,
        confirmations=[[labels(k), w, c, a] for k, w, c, a in confirmation],
    )


def check():
    table, collar = audit_geometry()
    archive = json.loads((HERE / "readings.json").read_bytes())
    rows = {}
    for family in FAMILIES:
        for setting in ("forward", "swapped", "together", "blank"):
            for sign in ("positive", "negative"):
                projected = arm(sign, family, setting)
                for seed in (1499, 1501):
                    actual = archive[f"{seed}-{family}-{setting}"][sign]
                    assert actual["tickets"] == projected["tickets"]
                    assert actual["commonPages"] == projected["commonPages"]
                    for u in (4, 13):
                        received = [
                            e for e in actual[f"journal{u}"] if e["kind"] == "credit"
                        ]
                        for e, (cr, mark, side) in zip(
                            received, projected["receiverLogs"][u], strict=True
                        ):
                            assert (e["clock"]["credit"], e["latestForeignCredit"]) == (
                                cr,
                                mark,
                            )
                            assert e.get("peerFirstGateway") == (
                                [0, 1, 7][side] if side is not None else None
                            )
                    acknowledgments = [
                        [
                            a["sources"],
                            next(i for i in VISITED if M.address(i) == a["writer"]),
                            a["writerCredit"],
                            a["AdaAcknowledgementCredit"],
                        ]
                        for a in actual["acknowledged"]
                    ]
                    assert acknowledgments == projected["confirmations"]
                rows[f"{family}-{setting}-{sign}"] = projected
    # The complete-level branch of the ordinary small-screen placement uses
    # five root faces and dyadic fractions. Extend that formula explicitly,
    # independently of the bounded-202 CLI branch and compact-index choices.
    rng = np.random.default_rng(1)
    faces = rng.choice(20, 5, replace=False).tolist()
    fractions = rng.random(5).tolist()
    standard = []
    for face, f in zip(faces, fractions):
        n, d = f.as_integer_ratio()
        standard.append(face * 4**LEVEL + n * 4**LEVEL // d)
    assert set(standard).isdisjoint(collar)
    assert set(standard).isdisjoint({address(u)[0] for u in M.sources})
    return dict(
        level=LEVEL,
        fullTriangleCount=str(20 * 4**LEVEL),
        visited=table,
        testedPhysicalHomesWithNeighbours=len(collar),
        extrapolatedWholeBackgroundHomes=[str(h) for h in standard],
        backgroundSourcePhysicalAddresses=[
            (str(address(k)[0]), 0, int(M.mask[k])) for k in M.sources
        ],
        arms=rows,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    out = check()
    dest = HERE / "whole.json"
    raw = json.dumps(out, separators=(",", ":")) + "\n"
    if args.record:
        dest.write_text(raw)
    else:
        assert dest.read_text() == raw
    print(
        len(out["visited"]),
        "visited stations;",
        out["testedPhysicalHomesWithNeighbours"],
        "physical homes with collar",
    )
    for sign in ("positive", "negative"):
        row = out["arms"][f"far-forward-{sign}"]
        print(
            sign,
            len(row["tickets"]),
            "transfers;",
            len(row["changedWords"]),
            "changed receipt bytes;",
            row["confirmations"],
        )
