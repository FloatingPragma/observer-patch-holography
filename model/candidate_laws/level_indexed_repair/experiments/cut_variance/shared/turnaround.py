"""Held change of incoming service priority at a two-ended gravity-source detector."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from acquire import Settlement, grants, prepare, settle, switches  # noqa: E402

PAIR = (192, 239)


def read(paid, home, near, priority, credit, sent, peer_opening):
    """Date the two original opposite tickets locally, preserving each ledger's order."""
    related = []
    all_peers = []
    peer = PAIR[1] if home == PAIR[0] else PAIR[0]
    sent_counts = list(sent)
    received = 0
    for word in paid:
        side = word & 7
        if side < 3:
            station = near[side]
            sent_counts[side] += 1
            if station == peer:
                related.append([home, side, sent_counts[side], credit, word >> 3])
        else:
            credit += 1
            station = priority[side - 3]
            if station == peer:
                received += 1
                peer_side, peer_sent = peer_opening
                related.append(
                    [peer, peer_side, peer_sent + received, credit, word >> 3]
                )
        all_peers.append([side < 3, station])
    return dict(contact=related, allPeers=all_peers)


def schedule(ports, blobs):
    observations = {}
    for h, other in (PAIR, PAIR[::-1]):
        p, q = ports[h], ports[other]
        j = q["near"].index(h)
        observations[h] = read(
            blobs[h],
            h,
            p["near"],
            p["priority"],
            p["credit"],
            p["sent"],
            (j, q["sent"][j]),
        )
    first, second = [observations[h]["contact"] for h in PAIR]
    assert [(v[:3], v[4]) for v in first] == [(v[:3], v[4]) for v in second]
    return observations


def verify():
    archive = json.loads(
        gzip.decompress((HERE.parent / "books-202-1500.json.gz").read_bytes())
    )
    bank = Settlement(
        prepare(202, seed=1500, stock=4, reverse_priority=False)
    ).advance()
    pairs = switches(bank)
    assert [list(p) for p in pairs] == archive["sourcePairs"]
    old_ports = {h: archive["sites"][str(h)] for h in PAIR}
    ports = {
        h: dict(
            near=bank.near[h].tolist(),
            priority=bank.priority[h].tolist(),
            sent=bank.sent[h].tolist(),
            credit=int(bank.credit[h]),
        )
        for h in PAIR
    }
    records = []
    for mask in range(16):
        old = archive["modes"]["location"]["runs"][str(mask)]["words"]
        expected = schedule(old_ports, {h: bytes.fromhex(old[str(h)]) for h in PAIR})
        native = settle(bank, grants(mask, pairs, "location"))
        blobs = {
            h: native.words(h)[bank.credit[h] + bank.debit[h] :].tobytes() for h in PAIR
        }
        held = schedule(ports, blobs)
        assert expected[192]["contact"][0][0] == (192 if mask == 5 else 239)
        for h in PAIR:
            assert [r[:3] for r in held[h]["contact"]] == [
                r[:3] for r in expected[h]["contact"]
            ]
        records.append(
            dict(
                setting=mask,
                words={h: blobs[h].hex() for h in PAIR},
                at192=held[192]["contact"],
                at239=held[239]["contact"],
                localPeerOrderChanged={
                    h: held[h]["allPeers"] != expected[h]["allPeers"] for h in PAIR
                },
            )
        )
    return dict(
        level=202, seed=1500, sourcePairs=pairs, opening=ports, observations=records
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification requires assertions")
    result = verify()
    raw = json.dumps(result, indent=2, sort_keys=True) + "\n"
    path = HERE / "turnaround.json"
    if args.record:
        path.write_text(raw)
    else:
        assert raw == path.read_text()
    print("Both observers confirmed all sixteen held door-order predictions.")
