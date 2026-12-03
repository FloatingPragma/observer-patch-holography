"""Verify the bounded transport's local seals against the archived component records."""

import numpy as np

from .capacity import ABSENT
from .local_seal import local_seal_run


def _arm(peers, loads, receipts, withheld):
    run = local_seal_run(peers, loads, withheld=withheld)
    if any(run.post_seal_entries):
        raise ValueError("a locally sealed book acquired a fresh disclosure")
    n = len(loads)
    # The audit sees the archived rosters. The sender and reader receive only
    # their own preparation and the reports delivered through enrolled slots.
    packets_by_kind = [0] * 4
    sealed = []
    for owner in range(n):
        reached = np.flatnonzero(receipts[owner] != ABSENT)
        expected = {}
        degree = int(np.count_nonzero(peers[owner] >= 0))
        for origin in reached.tolist():
            values = [int(loads[origin]), *peers[origin].tolist()]
            for kind, value in enumerate(values):
                if kind and withheld == (origin, kind - 1):
                    continue
                expected[4 * origin + kind] = value
                packets_by_kind[kind] += degree
        if run.books[owner] != expected:
            raise ValueError(f"disclosure book differs from the native records at owner {owner}")
        cut = int(run.seal_versions[owner])
        blocked = withheld is not None and receipts[owner, withheld[0]] != ABSENT
        if blocked != (cut == -1):
            raise ValueError(f"incorrect local closure decision at owner {owner}")
        if not blocked:
            if cut != run.last_arrival_versions[owner]:
                raise ValueError(f"seal differs from the last required disclosure at owner {owner}")
            sealed.append(cut)
        # Every learned entry is broadcast once by every non-isolated sender.
        if run.broadcasts[owner] != (len(expected) if degree else 0):
            raise ValueError(f"incorrect broadcast accounting at owner {owner}")
    if packets_by_kind != list(run.directed_by_kind) or sum(packets_by_kind) != run.directed_packets:
        raise ValueError("directed packet counts disagree with enrolled gateway traffic")
    # Fixed-width representation of (origin, kind, value), with closed encoded
    # as address n. Accounting uses the address space, not a component roster.
    width = (n - 1).bit_length() + 2 + max(n, 2).bit_length()
    return {
        "withheld_owner_slot": list(withheld) if withheld is not None else None,
        "sealed_readers": len(sealed), "unsealed_readers": n - len(sealed),
        "seal_cut_by_owner": list(run.seal_versions),
        "earliest_seal": min(sealed, default=None), "last_seal": max(sealed, default=None),
        "receiver_zero_seal": int(run.seal_versions[0]),
        "owner_broadcasts": sum(run.broadcasts), "directed_packets_by_kind": packets_by_kind,
        "broadcasts_after_sender_seal": sum(run.broadcasts_after_seal),
        "directed_packets": sum(packets_by_kind), "fixed_width_bits_per_packet": width,
        "transmitted_payload_and_header_bits": width * sum(packets_by_kind),
        "last_send": int(run.last_send_cut), "drained_quiet_cut": int(run.quiet_cut),
    }


def compare_seals(peers, loads, receipts):
    enrolled = np.flatnonzero((peers >= 0).any(axis=1))
    return {"all_disclosures": _arm(peers, loads, receipts, None),
            "withheld_disclosure": _arm(peers, loads, receipts, (int(enrolled[0]), 0)) if len(enrolled) else None}
