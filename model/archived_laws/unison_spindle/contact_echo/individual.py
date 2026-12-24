"""Identify individual relay choices from earlier loads and one local input."""

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ProcessPoolExecutor
from dataclasses import asdict, dataclass
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from ...chime import sphere
from ..registration import split
from . import panel, routes


@dataclass(frozen=True, order=True)
class Leg:
    source: int
    peer: int
    middle: int
    target: int
    slot: int
    gate: int

    def base(self, past):
        """One number computed before the next three appointments."""
        total = int(past[self.source])+int(past[self.peer])
        if total % 2:
            return total//2+int(past[self.middle])

    def setting(self, past):
        base = self.base(past)
        if base is not None:
            return (base+1)//2

    def input(self, current):
        """Read just the partner's incoming load in one local word."""
        return int(current[self.target, self.slot])//9 % 3


def decide(threshold, reading):
    """+1 means peer wins the launch, -1 source wins, 0 undecided."""
    if threshold is None:
        return 0
    return (reading > threshold)-(reading < threshold)


def pass_mark(c, leg, past, comparisons):
    """Disclose just the second opening sign. Both values pass if the sum is odd."""
    base = leg.base(past)
    if base is None:
        return None
    gate = c.after[leg.gate][c.order[leg.gate].index(leg.peer)]
    bit = int(c.order[gate][1-int(comparisons[gate])] == leg.middle)
    if (base+bit) % 2:
        return (base+bit)//2


def legs(c):
    """Two first slots, next slot against a first, then the latter's next slot."""
    result = []
    for g in c.orders[0][0][0]:
        for j in (0, 1):
            source, peer = c.order[g][::(1-2*j)]
            h = c.after[g][1-j]
            middle = sum(c.order[h])-peer
            m = c.order[h].index(middle)
            if c.slots[m, h] != 0:
                continue
            k = c.after[h][m]
            target = sum(c.order[k])-middle
            if c.distance[source, target] != 3:
                continue
            slot = int(c.slots[c.order[k].index(target), k])
            result.append(Leg(source, peer, middle, target, slot, int(g)))
    return sorted(result)


def directions(c):
    found = defaultdict(list)
    for leg in legs(c):
        found[leg.source, leg.target].append(leg)
    return [(u, v) for (a, b), group in found.items() for u in group
            for v in found.get((b, a), ())]


def check_choice(c, leg, past, current, flips, sign):
    """Compare with the withheld winner and enumerate every compatible local history."""
    a, b = leg.source, leg.peer
    m = int(past[a])+int(past[b])
    d = int(past[leg.middle])
    v = leg.input(current)
    compatible = {2*x-1 for x in (0, 1) for y in (0, 1)
                  if ((m+x)//2+d+y)//2 == v}
    if not compatible or sign != (next(iter(compatible)) if len(compatible) == 1 else 0):
        raise ValueError('decision disagrees with possible allocations')
    if sign:
        winner = c.order[leg.gate][1-int(flips[leg.gate])]
        if (b if sign > 0 else a) != winner:
            raise ValueError('wrong remote decision')


def enabled(c, u, v, past, flips):
    """Would changing the first assignment disable the second on this prefix?"""
    settings = flips.copy()
    settings[u.gate] ^= 1
    alternatives = []
    for layers in c.orders:
        loads = past.copy()
        sphere._pass(loads, layers, settings)
        alternatives.append(loads)
    other, again = alternatives
    np.testing.assert_array_equal(other, again)
    if 0 not in other or 2 not in other:
        return 'stopped'
    if v.setting(other) is not None:
        return 'still_odd'
    return 'enabled'


def record(info, tape):
    c, words, flips = routes.inputs(info, tape['lo']-tape['hi'])
    pairs = directions(c)
    counts, examples = Counter(pairs=len(pairs)), []
    for t in range(1, min(49, len(flips))):
        past = words[:, t-1, 2]//3 % 3
        current = words[:, t]
        close = current[:, 2]//3 % 3
        for u, v in pairs:
            counts['trials'] += 1
            r = u.setting(past)
            if r is None:
                continue
            counts['odd'] += 1
            x = decide(r, u.input(current))
            check_choice(c, u, past, current, flips[t], x)
            if not x:
                continue
            counts['first'] += 1
            if 0 not in close or 2 not in close:
                counts['terminal'] += 1
                continue
            s = v.setting(close)
            if s is None:
                counts['even'] += 1
                continue
            category = enabled(c, u, v, past, flips[t])
            counts[category] += 1
            # The entire question, including the gate check, precedes the reply.
            mark = pass_mark(c, v, close, flips[t+1])
            incoming = v.input(words[:, t+1])
            y = decide(s, incoming)
            check_choice(c, v, close, words[:, t+1], flips[t+1], y)
            if category == 'enabled':
                predicted = (1 if v.base(close) % 2 == 0 else -1)
                counts['prefix_agrees'] += int(x == predicted)
                if y and y != predicted:
                    raise ValueError('unexpected conclusive sign')
                if mark is not None:
                    value = incoming-mark
                    if value not in (0, 1):
                        raise ValueError('invalid passed value')
                    answer = 2*value-1
                    gate = v.gate
                    winner = c.order[gate][1-int(flips[t+1, gate])]
                    if (v.peer if answer > 0 else v.source) != winner:
                        raise ValueError('wrong passed decision')
                    counts['peer' if answer > 0 else 'source'] += 1
                    counts['same'] += int(x == answer)
                elif y:
                    raise ValueError('a conclusive reading must also pass')
            if not y:
                continue
            counts[category+'_returned'] += 1
            if category == 'enabled':
                counts['strict_same'] += int(x == y)
                counts[f'slots_{u.slot}_{v.slot}'] += 1
                examples.append(dict(t=t, out=asdict(u), back=asdict(v),
                                     thresholds=[r, s], readings=[u.input(current), incoming],
                                     signs=[x, y]))
    return counts, examples


def part(root, name, pins):
    return {k:record(info, tape) for k, info, tape, _, _ in
            split.deliveries(root/name, keys=panel.RELAYS[name], manifests=pins)}


def run(root, workers):
    source = Path(__file__).with_name('relay.json')
    book = json.loads(source.read_bytes())
    with ProcessPoolExecutor(max_workers=workers) as pool:
        jobs = [pool.submit(part, root, name, book['manifests'][name]) for name in panel.RELAYS]
        data = {k:v for job in jobs for k, v in job.result().items()}
    cases = {k:events for k, (_, events) in data.items() if events}
    digest = sha256(json.dumps(cases, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
    example = next(iter(cases), None)
    counts = sum((v for v, _ in data.values()), Counter())
    return dict(manifests=book['manifests'], kernel=book['kernel'], receivers=book['receivers'],
                starts=len(data), counts=counts, histories=len(cases), cases_sha256=digest,
                example=example, first=cases[example][0] if example else None), cases


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--workers', type=int, default=1, choices=range(1, 5))
    parser.add_argument('--out', type=Path)
    parser.add_argument('--cases', type=Path)
    args = parser.parse_args()
    result, cases = run(args.root, args.workers)
    if args.cases:
        args.cases.write_bytes(json.dumps(cases, sort_keys=True, separators=(',', ':')).encode())
    body = json.dumps(result, indent=2, allow_nan=False)
    if args.out:
        args.out.write_bytes((body+'\n').encode())
    else:
        print(body)
