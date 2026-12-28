"""Compare all previously enrolled one-unit gates using only the two public books."""

import argparse
from array import array
from collections import Counter, defaultdict
import gzip
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
SOURCE = HERE.parents[1]


def decode(arm):
    return {int(h): bytes.fromhex(words) for h, words in arm.items()}


def read_walk(sites, sink, arm):
    words = decode(arm["source"])
    prefix = decode(arm["atAdmission"])
    pos = Counter({h: len(w) for h, w in prefix.items()})
    extra = Counter({4: 1, 6: 1})
    outgoing = Counter()
    for h, seq in prefix.items():
        assert words[h].startswith(seq)
        for w in seq:
            op = w & 7
            if op < 3:
                assert (sites[h]["hand"] + outgoing[h]) % 3 == op
                outgoing[h] += 1
                extra[h] -= 1
            else:
                extra[h] += 1
    assert not -extra and extra.total() == 2
    extra = +extra
    # The incoming payment to observer 1 opened the admission gate on the
    # even paying half. The next permits are on odd homes. Empty halves add no
    # record. Per-receiver priority fixes any shared receipt order.
    lane = 1
    absorbed = []
    walk = []
    while extra:
        before = len(absorbed)
        payments = []
        receipts = defaultdict(list)
        for h in sorted(h for h in extra if h % 2 == lane):
            for _ in range(min(3, extra[h])):
                w = words[h][pos[h]]
                pos[h] += 1
                side = w & 7
                assert side == (sites[h]["hand"] + outgoing[h]) % 3
                outgoing[h] += 1
                peer = sites[h]["near"][side]
                ticket = (h, side, peer)
                payments.append(ticket)
                extra[h] -= 1
                if peer == sink:
                    absorbed.append((h, side))
                else:
                    assert peer % 2 != lane
                    slot = sites[peer]["priority"].index(h)
                    receipts[peer].append((slot, w >> 3))
            if not extra[h]:
                del extra[h]
        for h, received in receipts.items():
            for slot, label in sorted(received):
                assert words[h][pos[h]] == (label << 3) + 3 + slot
                pos[h] += 1
                extra[h] += 1
        if before == 1:
            assert len(payments) <= 1
            walk.extend(payments)
        lane = 1 - lane
    assert len(absorbed) == 2 and dict(pos) == {h: len(w) for h, w in words.items()}
    assert walk[-1][2] == sink
    assert all(a[2] == b[0] for a, b in zip(walk, walk[1:]))
    return walk, absorbed, outgoing


def first_visits(walk, sink):
    first = {}
    for i, (payer, _, _) in enumerate(walk):
        first.setdefault(payer, i)
    # Reverse each committed payment from the common final counters. At a
    # specified holder, stocks are already fixed. Counting remaining payments
    # per home gives the exact counter offsets and their residues modulo 3
    # give the ready-door offsets. Equality compares bytes, without hashing.
    left = array("I", [0]) * sink
    turns = bytearray(sink)
    revisions = {}
    for i in range(len(walk) - 1, -1, -1):
        payer = walk[i][0]
        left[payer] += 1
        turns[payer] = (turns[payer] + 1) % 3
        if first[payer] == i:
            revisions[payer] = (left.tobytes(), bytes(turns), len(walk) - i)
    return revisions


def read():
    raw = [
        (SOURCE / f).read_bytes()
        for f in ("books.json.gz", "matched_work/books.json.gz")
    ]
    source, enrollment = (json.loads(gzip.decompress(file)) for file in raw)
    result = dict(sha256=[sha256(file).hexdigest() for file in raw], openings={})
    for seed, base in sorted(source.items()):
        gates = enrollment[seed]
        candidates = set(gates["enrolled"])
        report = result["openings"][seed] = dict(enrolled=len(candidates))
        if not candidates:
            assert seed == "1502" and all(
                not a["eligible"] for a in base["arms"].values()
            )
            continue
        sites = {int(h): row for h, row in base["sites"].items()}
        sink = base["sink"]
        both = [read_walk(sites, sink, base["arms"][k]) for k in ("4", "6")]
        walks, exits, counts = zip(*both, strict=True)
        assert counts[0] == counts[1]
        visits = [first_visits(walk, sink) for walk in walks]
        for key, d in zip(("4", "6"), visits, strict=True):
            assert set(d) == set(gates["encountered"][key])
        assert candidates == visits[0].keys() & visits[1].keys() - {45, 66}
        common_suffix = 0
        for a, b in zip(reversed(walks[0]), reversed(walks[1])):
            if a != b:
                break
            common_suffix += 1
        differing_hands = []
        differing_counts = []
        for h in sorted(candidates):
            old, new = (v[h] for v in visits)
            same_suffix = old[2] == new[2] and old[2] <= common_suffix
            assert (old[0] == new[0]) == (old[1] == new[1]) == same_suffix
            if old[1] != new[1]:
                differing_hands.append(h)
            if old[0] != new[0]:
                differing_counts.append(h)
        report.update(
            remainingFlightLengths=[len(w) for w in walks],
            lastCommonSteps=common_suffix,
            firstRemainingHolders=[w[0][0] for w in walks],
            sourceExits=exits,
            differentHands=differing_hands,
            differentCounts=differing_counts,
        )
        print(
            seed,
            len(candidates),
            report["remainingFlightLengths"],
            common_suffix,
            "different",
            len(differing_hands),
            flush=True,
        )
    selection = sorted(
        (h, seed)
        for seed, r in result["openings"].items()
        for h in r.get("differentHands", ())
    )
    result["firstContrastingHolder"] = selection[0] if selection else None
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    result = json.dumps(read(), sort_keys=True, indent=2) + "\n"
    out = HERE / "readings.json"
    if args.record:
        out.write_text(result)
    else:
        assert out.read_text() == result
