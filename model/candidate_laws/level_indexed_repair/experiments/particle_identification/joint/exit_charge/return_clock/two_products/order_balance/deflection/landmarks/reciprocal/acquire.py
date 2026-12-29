"""Acquire the crossed two-way comparison on a continuing ordinary landmark bank."""

from collections import Counter
from dataclasses import replace
import gzip
import json
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "acquire.py"))
CONT, S, SERVICE = (LAB[k] for k in ("CONT", "S", "SERVICE"))


def acquire(level, i, plan, old, width=None):
    cold, ids, sites, _ = CONT["mounting"](level, width)
    by_index = {j: u for u, j in ids.items()}
    roster = {}

    def chart(u):
        return [by_index.get(int(v)) for v in cold.near[ids[u]]]

    def words(bank, start):
        pages = SERVICE["delta"](bank, start)
        for name in pages:
            u = int(name)
            incoming = [by_index[int(v)] for v in cold.priority[ids[u]] if v >= 0]
            roster[name] = [chart(u), incoming]
        return pages

    def pay(bank, seq):
        start = SERVICE["counts"](bank)
        assert SERVICE["mounted"](bank, [ids[u] for u in seq]) == 0
        return words(bank, start)

    def phase(bank, donors):
        grants = [ids[u] for u in donors]
        child = S.reserve(bank, grants)
        start = SERVICE["counts"](child)
        S.advance_reserved(child, grants)
        assert child.settled
        return child, words(child, start)

    # Each source pays the outer door, then turns to the neighbour. Every
    # intervening door is paid as well. Far relays may be shared in sequence.
    stages = []
    for paths in plan:
        p, q, first = paths
        launches = []
        for path, near in ((p, q[-1]), (q, p[-1])):
            u = path[0]
            k, h = chart(u).index(path[1]), chart(u).index(near)
            assert k != h
            launches.append([u] * (1 + (h - k) % 3))
        guides = [p[1:-1], q[1:-1]]
        guide = guides[first] + guides[1 - first]
        stages.append((launches, guide, paths))

    hands = cold.a.hand.copy()
    origins, turn, primer, prime_received = {}, {}, [], Counter()
    for launches, _, (p, q, first) in stages:
        for seq, path in zip(launches, (p, q), strict=True):
            u = path[0]
            assert u not in origins
            origins[u] = chart(u).index(path[1])
            turn[u] = (origins[u] + len(seq)) % 3
        for path in [p, q] if first == 0 else [q, p]:
            for u, v in zip(path[1:-1], path[2:], strict=True):
                k = chart(u).index(v)
                if u not in origins:
                    origins[u] = turn[u] = k
                while turn[u] != k:
                    primer.append(u)
                    prime_received[chart(u)[turn[u]]] += 1
                    turn[u] = (turn[u] + 1) % 3
                turn[u] = (k + 1) % 3
    assert not set(origins) & set(sites[:12])
    for u, k in origins.items():
        hands[ids[u]] = k
    cold = type(cold)(replace(cold.a, hand=hands)).advance()
    output = {}
    for second, early, on in product(range(2), repeat=3):
        a, prior = phase(cold, [sites[7 - i]] * (2 * second))
        b, prep = phase(a, [sites[6 + i]] * (1 + early))
        bank, science = phase(b, [sites[i]] * (2 * on))
        ref = old["cases"][f"{second}/{early}/{on}"]
        assert [prior, prep, science] == [ref[k] for k in ("prior", "prep", "science")]
        all_ports = set(origins) | set(prime_received)
        # Reserve one resident for relays. A centrally admitted turn may
        # fill a previously vacant return relay or return source instead.
        fwd = set(stages[0][1]) | {p[0] for p in plan[0][:2]}
        fills = []
        for u in sorted(all_ports):
            wanted = max(0, int(u in origins) - prime_received[u])
            if u in fwd:
                wanted = 1
            if int(bank.stock[ids[u]]) < wanted:
                assert bank.stock[ids[u]] == 0 and wanted == 1
                fills.append(u)
        filled, quiet = phase(bank, fills)
        assert not quiet
        for off in (0, 1):
            for fast in [0] if off else [0, 1]:
                drivers = [p[0] for p in plan[0][:2]]
                counts = {
                    ids[u]: len(s) for u, s in zip(drivers, stages[0][0], strict=True)
                }
                allocated = Counter(counts)
                allocated.update(ids[u] for u in primer)
                live = S.reserve(filled, allocated)
                if not off:
                    S.advance_reserved(live, counts, limit=0)
                phases = []
                capacity = {}
                for d, (launches, guide, _) in enumerate(stages):
                    firsts = [seq[0] for seq in launches]
                    tails = [u for seq in launches for u in seq[1:]]
                    if d == 1:
                        adjustments = []
                        for u in primer:
                            S.advance_reserved(live, [ids[u]], limit=0)
                            adjustments.append(pay(live, [u]))
                        phases.append(adjustments)
                        for path in plan[1][:2]:
                            u = path[0]
                            trial = S.reserve(live, [])
                            cap0 = SERVICE["counts"](trial)
                            assert SERVICE["mounted"](trial, [ids[u]] * 2) == 0
                            assert SERVICE["mounted"](trial, [ids[u]]) == 8
                            capacity[str(u)] = words(trial, cap0)
                    if off:
                        # Run the planned address list one at a time: no observer
                        # can pay even its first issue without the pilot releases.
                        start = SERVICE["counts"](live)
                        for u in firsts + tails + guide:
                            assert SERVICE["mounted"](live, [ids[u]]) == 8
                        assert not words(live, start)
                        phases.append({})
                        break
                    start = SERVICE["counts"](live)
                    assert pay(live, firsts)
                    assert pay(live, guide if fast else tails)
                    assert pay(live, tails if fast else guide)
                    phases.append(words(live, start))
                output[f"{second}/{early}/{on}/{off}/{fast}"] = dict(
                    prior=prior,
                    prep=prep,
                    science=science,
                    fills=fills,
                    phases=phases,
                    capacity=capacity,
                )
    return dict(cycle=old["cycle"], primer=primer, roster=roster, trials=output)


def main():
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    plans = json.loads((HERE / "routes.json").read_text())
    old = json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))
    result = {}
    for label, plan in plans.items():
        lvl, i = map(int, label.split("/"))
        group = old[str(lvl)]["rows"][str(i)]
        row = acquire(lvl, i, plan, group, 10 if lvl == 202 else None)
        if lvl == 202:
            assert row == acquire(lvl, i, plan, group, 12)
        result[label] = row
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("Replayed the reciprocal pilots, prompt guides and withheld sources.")


if __name__ == "__main__":
    main()
