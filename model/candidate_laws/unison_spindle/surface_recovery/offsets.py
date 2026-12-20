"""Infer reciprocal appointments and relative local report numbers from a mixed collection."""

import argparse
from collections import Counter
import json
from pathlib import Path

import numpy as np

from ...chime import sphere
from ...unison_weave.continuity import endpoints
from ..registration import split
from . import common


def panel(root):
    openings, loads, keys = [], [], []
    records = split.deliveries(root, keys=common.KEYS, manifests=common.MANIFESTS)
    for j, (_, info, tape, _, _) in enumerate(records):
        slot, side = endpoints(info)
        values = (tape['lo']-tape['hi'])[:14, slot]*side
        openings.append(values.transpose(1, 2, 0))
        words = sphere._codes(info).astype(int).reshape(320, -1, 3)[:, :14]
        loads.append((words//3 % 3-words//27).transpose(0, 2, 1))
        keys.append(480*j+slot)
    return tuple(np.concatenate(v) for v in (openings, loads, keys))


def hide(data, length):
    openings, loads, keys = data
    rng = np.random.default_rng([27903, length])
    starts = rng.integers(15-length, size=len(openings))
    order = rng.permutation(len(openings))

    def fragments(array):
        index = starts[:, None, None]+np.arange(length)
        return np.take_along_axis(array, index, axis=2)[order].reshape(-1, length)

    differences = fragments(openings)
    if np.any(differences == 0) or np.any(np.diff(np.sort(abs(differences))) == 0):
        raise ValueError('unresolved difference order')
    observed = (differences > 0, np.argsort(np.argsort(abs(differences))))
    sealed = (keys[order].ravel(), starts[order], fragments(loads))
    return observed, sealed


def encode(positive, ranks, selection, signed):
    """The order on the overlap discards all ranks outside that overlap."""
    order = ranks[:, selection].argsort(axis=1)
    width = order.shape[1]
    result = order@(16**np.arange(width))
    if signed:
        result = (result << width)+(positive[:, selection]@(2**np.arange(width)))
    return result


def overlap(offset):
    """If the second fragment starts later, drop the first offset entries here."""
    return slice(max(0, offset), min(0, offset) or None)


def candidates(observed, signed):
    positive, ranks = observed
    limit = 14-positive.shape[1]
    found = []
    for offset in range(-limit, limit+1):
        a = encode(positive, ranks, overlap(offset), signed)
        b = encode(~positive, ranks, overlap(-offset), signed)
        order = np.argsort(b)
        start = np.searchsorted(b[order], a)
        count = np.searchsorted(b[order], a, side='right')-start
        left = np.repeat(np.arange(len(a)), count)
        # Expand each equal-key range in the sorted second list.
        prior = count.cumsum()-count
        right = order[(start-prior)[left]+np.arange(len(left))]
        keep = left//3 < right//3
        found.append(np.column_stack((left[keep], right[keep], np.full(keep.sum(), offset))))
    return np.vstack(found)


def integrate(n, forced, limit):
    """One additive constant per connected component. Test all cycles."""
    graph = [[] for _ in range(n)]
    for i, j, delta in forced:
        graph[i//3].append((j//3, delta))
        graph[j//3].append((i//3, -delta))
    component = np.full(n, -1)
    value = np.zeros(n, int)
    for i in range(n):
        if component[i] >= 0:
            continue
        component[i] = i
        pending = [i]
        while pending:
            x = pending.pop()
            for y, delta in graph[x]:
                proposed = value[x]+delta
                if component[y] == -1:
                    component[y], value[y] = i, proposed
                    pending.append(y)
                elif value[y] != proposed:
                    raise ValueError('incompatible clock offsets on a cycle')
    smallest, largest = np.zeros(n, int), np.zeros(n, int)
    np.minimum.at(smallest, component, value)
    np.maximum.at(largest, component, value)
    lo, hi = value-smallest[component], value+limit-largest[component]
    if np.any(lo > hi):
        raise ValueError('incompatible offset range')
    return component, lo, hi


def completions(active):
    """Enumerate residual assignments when every local offset has been fixed."""
    if not len(active):
        return 1
    labels, counts = np.unique(active[:, :2], return_counts=True)
    if len(labels) % 2:
        return 0
    first = labels[counts.argmin()]
    total = 0
    for i, j, _ in active[(active[:, :2] == first).any(axis=1)]:
        remaining = active[~np.isin(active[:, :2], [i, j]).any(axis=1)]
        if len(np.unique(remaining[:, :2])) == len(labels)-2:
            total += completions(remaining)
    return total


def recover(observed, signed, *, components=None):
    n, length = observed[0].shape
    if length not in (10, 11) or n % 3:
        raise ValueError('need aligned triples of local fragments')
    active = candidates(observed, signed)
    initial = len(active)
    forced = np.empty((0, 3), int)
    occupied = np.zeros(n, bool)
    rounds = []
    while True:
        counts = np.bincount(active[:, :2].ravel(), minlength=n)
        if np.any((counts == 0) != occupied):
            raise ValueError('unpaired local appointment')
        take = (counts[active[:, :2]] == 1).any(axis=1)
        links = active[take]
        if len(links):
            ends = links[:, :2].ravel()
            if len(np.unique(ends)) != len(ends):
                raise ValueError('inconsistent forced neighbors')
            forced = np.vstack((forced, links))
            occupied[ends] = True
            active = active[~occupied[active[:, :2]].any(axis=1)]
            continue
        rounds.append(len(forced))
        component, lo, hi = integrate(n//3, forced, 14-length)
        i, j, d = active.T
        a, b = i//3, j//3
        valid = np.where(component[a] == component[b], lo[b]-lo[a] == d,
                         (lo[b]-hi[a] <= d) & (d <= hi[b]-lo[a]))
        if components is not None:
            count = len(np.unique(component))
            if count < components:
                raise ValueError('incompatible number of independent preparations')
            if count == components:
                # Once the number of pieces is exhausted, no further pairing
                # can join two of them without joining different preparations.
                valid &= component[a] == component[b]
        if valid.all():
            break
        active = active[valid]
    sizes = Counter(np.bincount(component)[np.unique(component)].tolist())
    result = dict(options=initial, forced=rounds, unresolved_options=len(active),
                  unresolved_pairs=n//2-len(forced), component_sizes=dict(sizes),
                  offsets_fixed_by_window=int((lo == hi).sum()))
    if result['unresolved_pairs'] <= 10 and np.array_equal(lo, hi):
        result['pairing_completions'] = completions(active)
    return forced, result


def unblind(pairs, sealed):
    key, onset, changes = sealed
    i, j, d = pairs.T
    np.testing.assert_array_equal(key[i], key[j])
    np.testing.assert_array_equal(onset[j//3]-onset[i//3], d)
    comparisons, mismatches = 0, 0
    overlaps = 0
    for offset in np.unique(d):
        a = changes[i[d == offset], overlap(offset)]
        b = changes[j[d == offset], overlap(-offset)]
        np.testing.assert_array_equal(a, -b)
        overlaps += a.size
        comparisons += a[:, :-1].size
        mismatches += int(np.count_nonzero(a[:, :-1]+b[:, 1:]))
    return dict(correct_pairs_and_offsets=len(pairs), changes_checked=overlaps,
                shifted_domain=comparisons,
                shifted_mismatches=mismatches)


def study(root):
    data = panel(root)
    tests = {}
    for length in (11, 10):
        observed, sealed = hide(data, length)
        tests[str(length)] = {}
        for use_sign in (True, False):
            pairs, result = recover(observed, use_sign)
            result.update(unblind(pairs, sealed))
            if len(pairs) and result['unresolved_pairs']:
                joined, constrained = recover(observed, use_sign, components=len(common.KEYS))
                constrained.update(unblind(joined, sealed))
                result['given_count'] = constrained
            tests[str(length)]['signed' if use_sign else 'order_only'] = result
    return dict(manifests=common.MANIFESTS, tests=tests)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('shared', type=Path)
    parser.add_argument('--out', type=Path, required=True)
    args = parser.parse_args()
    args.out.write_bytes((json.dumps(study(args.shared), indent=2, allow_nan=False)+'\n').encode())
