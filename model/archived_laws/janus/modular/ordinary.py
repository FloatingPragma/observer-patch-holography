"""Certify the sector multiplicities from the actual transitions, then read native views."""

from collections import Counter, defaultdict
from itertools import product
import json
from math import prod

from .. import law, network
from ..fields.readings import NEAR, OPP
from ..entropy.check import times, plus

PORTS = range(12)
COUNT = {"S": 4, "A": 20, "B": 20}
# Conditional probabilities per word for one given request in units of 1/40.
MASS = {"S": (20, 0), "A": (10, 2), "B": (10, -2)}


def signed(q, w):
    return q if w == 1 else OPP[q]


def turn(p, r):
    assert r != OPP[p]
    if r == p:
        return "S"
    return "A" if r in NEAR[p] else "B"


def turns(rows):
    axes = [signed(q, w) for x, q, y, w in rows]
    return "".join(turn(p, r) for p, r in zip(axes, axes[1:]))


def transition_check():
    # A single directed contact suffices by the verified transport of each symbol.
    peer = int(network.levels()[0][0].across[0, 0])
    step = {}
    first = defaultdict(lambda: (0, 0))
    for p in PORTS:
        table = defaultdict(lambda: (0, 0))
        for q, u in product(PORTS, repeat=2):
            page = law.service(0, 0, peer, p, q, u)
            assert page.q == q and page.x * page.y == page.w
            table[page] = plus(table[page], law.weight(q, u))
            first[page] = plus(first[page], law.weight(q, u))
        labels = Counter()
        for row, m in table.items():
            t = turn(p, signed(row.q, row.w))
            assert m == MASS[t]
            labels[t] += 1
        assert labels == COUNT
        step[p] = table
    assert len(first) == 48 and set(first.values()) == {(120, 0)}
    counts = Counter()
    word_masses = {}
    # Public triple counts are a composition of exact channels, not extra runs.
    for a in first:
        for b, x in step[signed(a.q, a.w)].items():
            for c, y in step[signed(b.q, b.w)].items():
                key = turns([a, b, c])
                mass = times(x, y)
                assert word_masses.setdefault(key, mass) == mass
                counts[key] += 1
    assert counts == {
        i + j: 48 * COUNT[i] * COUNT[j] for i, j in product(COUNT, repeat=2)
    }
    return dict(
        local_services=12**3,
        first_words=len(first),
        counts=dict(counts),
        triple_words=sum(counts.values()),
        mass_denominator=48 * 480**2,
        triple_word_mass=word_masses,
    )


def check_views():
    results = []
    paired = Counter()
    repeated = Counter()
    for run in json.loads((law.RECORDS / "books.json").read_text())["runs"]:
        n, seed = run["n"], run["seed"]
        level = {20: 0, 80: 1}[n]
        contacts = network.levels()[level][0].across.tolist()
        pages, books, _, versions = law.run(level, law.opening(n, seed), order=2)
        assert network.digest(pages, books) == run["digest"]
        final = books[run["receiver"]][-1]
        assert json.loads(json.dumps([final[h] for h in range(n)])) == run["seals"]
        traces = Counter(turns(own) for own, _ in final.values())
        for own, _ in final.values():
            (_, e, _, w1), (_, q, _, _), (_, f, _, w3) = own
            if f in (e, OPP[e]):
                cls = "aligned" if q in (e, OPP[e]) else "oblique"
                failed = w1 != w3 * (1 if e == f else -1)
                if cls == "aligned":
                    assert not failed
                repeated[cls + "_" + ("miss" if failed else "match")] += 1
        paired.update({k: v for k, v in traces.items() if "S" not in k})
        compact = []
        for h, (history, clock) in enumerate(zip(books, versions, strict=True)):
            assert clock == list(range(1, len(history) + 4))
            prior = set()
            record = []
            for seals in history:
                cache = {}

                def include(author, rows):
                    for k, page in enumerate(rows):
                        assert cache.setdefault((author, k), page) == page

                for origin, (own, heard) in seals.items():
                    include(origin, own)
                    for author, prefix in zip(contacts[origin], heard, strict=True):
                        include(author, prefix)
                assert prior <= cache.keys()
                prior = set(cache)
                owners = Counter(j for j, k in cache)
                labels = []
                for j, length in owners.items():
                    prefix = tuple(cache[j, k] for k in range(length))
                    assert prefix == final[j][0][:length]
                    labels.append(turns(prefix))
                turn_counts = Counter("".join(labels))
                # Edges grow multiplicatively over independent authored prefixes.
                dim = 48 ** len(owners) * prod(
                    COUNT[t] ** k for t, k in turn_counts.items()
                )
                assert dim == 48 ** len(owners) * 4 ** sum(
                    turn_counts.values()
                ) * 5 ** (turn_counts["A"] + turn_counts["B"])
                record.append(
                    [len(owners), turn_counts["S"], turn_counts["A"], turn_counts["B"]]
                )
            compact.append(record)
        assert all(r[-1] == compact[0][-1] for r in compact)
        results.append(
            dict(
                size=n,
                seed=seed,
                digest=run["digest"],
                receiver=run["receiver"],
                last_version=versions[run["receiver"]][-1],
                seals_and_collections=sum(map(len, books)),
                final_turn_pairs=dict(traces),
                views=compact,
            )
        )
    return dict(
        columns="per home, versions 4 onward, distinct authors and S,A,B counts",
        runs=results,
        total_views=sum(r["seals_and_collections"] for r in results),
        two_oblique_turns=dict(paired),
        ordinary_returns=dict(repeated),
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Use enabled assertions")
    print(
        json.dumps(
            dict(transition=transition_check(), books=check_views()),
            separators=(",", ":"),
            sort_keys=True,
        )
    )
