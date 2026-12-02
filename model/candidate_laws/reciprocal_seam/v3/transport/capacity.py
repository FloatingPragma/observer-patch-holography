"""Minimum independent directed-gateway capacities for immutable origin entries."""

from collections import Counter
from numbers import Integral

import numpy as np


SUBSETS = tuple(range(1, 8))
# Columns give the number of entries confined to each nonempty slot set.
CONFINED = np.array([[int(m != 0 and m & s == m) for s in SUBSETS]
                     for m in range(8)], dtype=np.int64)
WIDTH = np.array([s.bit_count() for s in SUBSETS])
FIRST_SLOT = np.array([-1, 0, 1, 0, 2, 0, 1, 0])
ABSENT = 65535


def minimum_capacity(mask_counts):
    """Hall bound for one receiver and one version (arbitrary integer counts)."""
    counts = tuple(mask_counts)
    if (len(counts) != 8 or counts[0] != 0 or
            any(isinstance(v, bool) or not isinstance(v, Integral) or v < 0 for v in counts)):
        raise ValueError("expected eight nonnegative integer counts and no empty eligibility")
    return max((sum(int(counts[m]) for m in SUBSETS if m & s == m) + s.bit_count() - 1)
               // s.bit_count() for s in SUBSETS)


def _histogram(counter):
    return {str(k): int(counter[k]) for k in sorted(counter)}


def _fixed_witness(receiver, versions, slots, origins, peak, width):
    if peak == 0:
        return None
    counts = np.bincount(versions * 3 + slots, minlength=3 * width)
    version, slot = divmod(int(counts.argmax()), 3)
    inside = origins[(versions == version) & (slots == slot)]
    return {"receiver": receiver, "version": version, "ingress": slot, "entries": peak,
            "first_origin_examples": [int(v) for v in inside[:3]]}


def sphere_capacity(peers, loads, receipts):
    """Check all local Bellman equations and both exact capacity optima."""
    peers, loads, receipts = map(np.asarray, (peers, loads, receipts))
    n = len(loads)
    if (n == 0 or peers.shape != (n, 3) or loads.shape != (n,) or receipts.shape != (n, n)
            or receipts.dtype != np.uint16 or peers.dtype.kind != "i"
            or loads.dtype.kind not in "ui" or np.any((loads < 0) | (loads > 2))
            or np.any((peers < -1) | (peers >= n))):
        raise ValueError("invalid native comparison arrays")
    unreachable = int(ABSENT) + 1
    fixed_by_owner, flexible_by_owner = Counter(), Counter()
    fixed_witness = flexible_witness = None
    total_remote = scheduled_batches = flexible_unit_failures = fixed_unit_failures = 0
    for receiver, row in enumerate(receipts):
        active = peers[receiver] >= 0
        neighbors = peers[receiver, active]
        if (len(np.unique(neighbors)) != len(neighbors) or receiver in neighbors
                or any(receiver not in peers[neighbor] for neighbor in neighbors)):
            raise ValueError(f"invalid enrolled gateways at receiver {receiver}")
        present = row != ABSENT
        if (row[receiver] != int(loads[receiver]) * 4 + 3 or
                not np.array_equal((row[present] >> 2) & 3, loads[present])):
            raise ValueError(f"self or origin load mismatch at {receiver}")
        versions = (row >> 4).astype(np.int32)
        earliest = np.full(n, unreachable, dtype=np.int32)
        masks = np.zeros(n, dtype=np.int32)
        for slot in np.flatnonzero(active):
            offered = receipts[peers[receiver, slot]]
            times = np.where(offered == ABSENT, unreachable, (offered >> 4).astype(np.int32) + 1)
            np.minimum(earliest, times, out=earliest)
            masks |= ((times == versions) & present).astype(np.int32) << int(slot)
        earliest[receiver] = 0
        if not np.array_equal(earliest, np.where(present, versions, unreachable)):
            raise ValueError(f"earliest arrival or absence mismatch at {receiver}")
        remote = present.copy()
        remote[receiver] = False
        origins = np.flatnonzero(remote)
        t, slot, eligible = versions[remote], (row[remote] & 3).astype(np.int32), masks[remote]
        if not np.array_equal(slot, FIRST_SLOT[eligible]):
            raise ValueError(f"recorded predecessor or native slot priority mismatch at {receiver}")
        total_remote += len(origins)
        if len(t) == 0:
            fixed_by_owner[0] += 1
            flexible_by_owner[0] += 1
            continue
        width = int(t.max()) + 1
        ingress_counts = np.bincount(t * 3 + slot, minlength=width * 3).reshape(-1, 3)
        eligible_counts = np.bincount(t * 8 + eligible, minlength=width * 8).reshape(-1, 8)
        confined = eligible_counts @ CONFINED
        bounds = (confined + WIDTH - 1) // WIDTH
        fixed, flexible = int(ingress_counts.max()), int(bounds.max())
        if flexible > fixed:
            raise ValueError("recorded slot assignment violates matching bound")
        scheduled_batches += int(np.any(ingress_counts, axis=1).sum())
        fixed_unit_failures += int((ingress_counts.max(axis=1) > 1).sum())
        flexible_unit_failures += int((bounds.max(axis=1) > 1).sum())
        fixed_by_owner[fixed] += 1
        flexible_by_owner[flexible] += 1
        if fixed_witness is None or fixed > fixed_witness["entries"]:
            fixed_witness = _fixed_witness(receiver, t, slot, origins, fixed, width)
        if flexible_witness is None or flexible > flexible_witness["capacity"]:
            version, subset = divmod(int(bounds.argmax()), 7)
            if minimum_capacity(eligible_counts[version]) != flexible:
                raise ValueError("reported witness does not attain the capacity bound")
            s = SUBSETS[subset]
            confined_here = origins[(t == version) & ((eligible & s) == eligible)]
            flexible_witness = {
                "receiver": receiver, "version": version, "slot_mask": s,
                "eligible_mask_counts": eligible_counts[version].tolist(),
                "confined_entries": int(confined[version, subset]), "capacity": flexible,
                "first_origin_examples": [int(v) for v in confined_here[:3]],
            }
    return {
        "receivers": n, "self": n, "remote_readings": total_remote, "absent": n*n-n-total_remote,
        "nonempty_receiver_versions": scheduled_batches,
        "recorded_ingress": {"peak": max(fixed_by_owner), "receivers_by_peak": _histogram(fixed_by_owner),
                             "versions_over_one": fixed_unit_failures, "witness": fixed_witness},
        "any_predecessor": {"peak": max(flexible_by_owner), "receivers_by_peak": _histogram(flexible_by_owner),
                            "versions_over_one": flexible_unit_failures, "witness": flexible_witness},
    }


def selected_capacity(key, offsets, versions, slots):
    """Capacity seen by one receiver, counting each recorded ingress at its version."""
    if not (len(offsets) == len(versions) == len(slots) and len(versions) > 0):
        raise ValueError("inconsistent selected journal columns")
    remote = versions != 0
    if (int((~remote).sum()) != 1 or np.any(slots[~remote] != 3)
            or np.any(versions < 0) or np.any((slots[remote] < 0) | (slots[remote] > 2))):
        raise ValueError("invalid version or ingress")
    t, s = versions[remote].astype(np.int64), slots[remote].astype(np.int64)
    counts = np.bincount(t * 3 + s, minlength=3 * (int(versions.max()) + 1)).reshape(-1, 3)
    version, slot = divmod(int(counts.argmax()), 3)
    selected = offsets[remote][(t == version) & (s == slot)]
    # Every active neighbor supplies its own home reading at version one.
    degree = int(counts[1].sum()) if len(counts) > 1 else 0
    shell = counts.sum(axis=1)
    if len(t) and degree not in (1, 2, 3):
        raise ValueError("remote readings require one to three enrolled suppliers")
    return {"journal": key, "self": 1, "remote_readings": len(t),
            "last_arrival": int(versions.max()), "recorded_ingress_peak": int(counts.max()),
            "versions_over_one": int((counts.max(axis=1) > 1).sum()),
            "enrolled_suppliers": degree, "largest_shell": int(shell.max()),
            "largest_shell_version": int(shell.argmax()),
            "any_ingress_lower_bound": (int(shell.max()) + degree - 1) // degree if degree else 0,
            "witness": {"version": version, "ingress": slot,
                        "first_origin_offsets": [int(v) for v in selected[:3]]}}
