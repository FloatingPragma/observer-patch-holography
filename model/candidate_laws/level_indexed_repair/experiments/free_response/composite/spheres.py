"""Do identical paid arms force the same readings on complete spheres?"""

from collections import Counter
import gzip
import json
from pathlib import Path
import runpy
import sys

HERE = Path(__file__).resolve().parent
levels = runpy.run_path(str(HERE / "levels.py"))
prices = runpy.run_path(str(HERE / "prices.py"))
study = runpy.run_path(str(HERE / "reunion.py"))
NAMES = study["NAMES"]


def template(group):
    contacts = study["contacts"]
    edges, _ = study["design"]["route"](group, contacts)
    role = dict(zip(edges, NAMES, strict=True))
    result = {}
    for u, v in edges.items():
        doors = contacts(u)
        k = doors.index(v)
        result[role[u]] = "".join(role.get(j, "-") for j in doors[k:] + doors[:k])
    return result


def embed(graph, pattern, w, u):
    """Propagate the orientation from a directed W,U contact."""
    sites = {"W": w, "U": u}
    for label, sequence in pattern.items():
        if label not in sites or sites[label] not in graph:
            return
        doors = graph[sites[label]]
        if not all(j in graph for j in doors):
            return
        anchor = next(k for k, s in enumerate(sequence) if s in sites)
        if sites[sequence[anchor]] not in doors:
            return
        turn = doors.index(sites[sequence[anchor]]) - anchor
        for j, s in enumerate(sequence):
            if s != "-" and sites.setdefault(s, doors[(turn + j) % 3]) != doors[(turn + j) % 3]:
                return
    occupied = set(sites.values())
    if len(occupied) != len(pattern):
        return
    for s, i in sites.items():
        if len(occupied.intersection(graph[i])) != 3 - pattern[s].count("-"):
            return
    # A shorter path between the two opposite lanes would have length 1 or 3.
    d = sites["D"]
    if d in graph[w] or any(j in graph[d] for i in graph[w] for j in graph[i]):
        return
    return sites


def survey(doors, pattern):
    vectors, size = prices["kernel"](doors)
    assert size == len(doors) - prices["rank"](doors)
    graph = {2 * i + b: levels["contacts"](doors, 2 * i + b) for i in doors for b in (0, 1)}
    counts, chosen = Counter(), {}
    for w in sorted(i for i in graph if i % 2 == 0):
        for u in graph[w]:
            sites = embed(graph, pattern, w, u)
            if sites is None:
                continue
            if not any(vectors[w // 2]):
                counts["zero"] += 1
                continue
            target = [(sites[k] // 2, {"W": 1, "X": 2, "P": 1, "Q": 1, "T": 1}.get(k, 0))
                      for k in NAMES if sites[k] % 2 == 0]
            count, match = prices["solve"](vectors, target)
            total = 3 ** (size - 1)
            kind = "forced" if count == total else "choice" if count else "excluded"
            counts[kind] += 1
            if kind in chosen:
                continue
            meters = {}
            if match is not None:
                meters["fit"] = match
            if count < total:
                for i, t in target[1:]:
                    for value in {0, 1, 2} - {t}:
                        _, other = prices["solve"](vectors, [target[0], (i, value)])
                        if other is not None:
                            meters["other"] = other
                            break
                    if "other" in meters:
                        break
                assert "other" in meters
            edges = {sites[k]: sites[pattern[k][0]] for k in NAMES}
            chosen[kind] = sites, edges, {label: prices["evaluate"](vectors, m)
                                          for label, m in meters.items()}
    return graph, counts, chosen


def acquire(level, graph, edges, priority):
    from dataclasses import replace
    import numpy as np
    sys.path.insert(0, str(HERE.parents[2]))
    from engine import Settlement, prepare

    mesh = prepare(level, stock=1, reverse_priority=bool(priority))
    assert list(mesh.names) == list(range(20 * 4**level))
    assert set(np.flatnonzero(mesh.active[:-1])) == set(graph)
    for i, near in graph.items():
        assert mesh.near[i].tolist() == [j if j in graph else mesh.sink for j in near]
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    for i, j in edges.items():
        stock[i] = 1
        hand[i] = graph[i].index(j)
    stock[next(iter(edges))] += 2
    bank = Settlement(replace(mesh, stock=stock, hand=hand,
                              mask=np.zeros_like(mesh.mask), sources=[]))
    bank.advance(reverse=bool(priority))
    assert bank.settled and not bank.stock[mesh.sink]
    return {str(i): bank.words(i).tobytes().hex()
            for i in map(int, np.flatnonzero(bank.credit + bank.debit))}


def inspect(graph, sites, edges, priority, meters, raw):
    w, d = sites["W"], sites["D"]
    roster = {str(i): (graph[i], sorted((j for j in graph[i] if j in graph), reverse=bool(priority)))
              for i in set(map(int, raw)) | edges.keys()}
    row = dict(grants=[w, w], books=raw)
    # Use the small-sphere contacts in place of the Level 202 chart.
    books = study["replay"](row, edges, roster, priority, {}, chart=graph.__getitem__)
    arrivals = study["readout"](books, d, roster)
    assert arrivals[0] == (sites["Q"], 0)
    assert {u for u, _ in arrivals[1:3]} == {sites["P"], sites["T"]}
    assert [k < 3 for k in books[d][:6]] == [False, True, False, False, True, True]
    tickets = study["past"](books, roster, d)
    assert sum(tickets.values()) == 34
    held = Counter({w: 2})
    for (i, j), n in tickets.items():
        held[j] += n
        held[i] -= n
    assert {i: v for i, v in held.items() if v} == {d: 2}
    expected = {sites[k]: 1 for k in "PQT"}
    expected[d] = 2
    for label, price in meters.items():
        assert price[w // 2] == 1
        assert all(sum(price.get(j // 2, 0) for j in graph[i]) % 3 == 0
                   for i in graph if i % 2)
        ledger = Counter({w: 2})
        for (i, j), n in tickets.items():
            value = n * price[j // 2] if j % 2 == 0 else 0
            ledger[j] += value
            ledger[i] -= value
        assert (study["sparse"](ledger) == expected) == (label == "fit")
    return tickets


def verify(native=False, record=False):
    path = HERE / "small_range.json.gz"
    data = {} if native else json.loads(gzip.decompress(path.read_bytes()))
    patterns = [template(group) for group in study["design"]["layouts"]()]
    assert len(patterns) == 6 and all(p == patterns[0] for p in patterns)
    guide = next(iter(study["design"]["layouts"]()))
    base, (d, *_) = study["design"]["route"](guide, study["contacts"])
    large = study["book"](HERE / "range.json.gz")
    entries = large["data"]["0/0"]["cases"][0]["books"]
    books = {int(i): bytes.fromhex(code) for i, code in entries.items()}
    reference = study["past"](books, large["rosters"][0], d)
    labels = dict(zip(base, NAMES, strict=True))
    expected = {(labels[i], labels[j]): n for (i, j), n in reference.items()}
    used = set()
    for level in range(1, 5):
        graph, counts, chosen = survey(levels["geometry"](level), patterns[0])
        for kind, (sites, edges, meters) in chosen.items():
            for priority in (0, 1):
                key = f"{level}/{kind}/{priority}"
                used.add(key)
                if native:
                    data[key] = acquire(level, graph, edges, priority)
                tickets = inspect(graph, sites, edges, priority, meters, data[key])
                roles = {u: label for label, u in sites.items()}
                assert {(roles[i], roles[j]): n for (i, j), n in tickets.items()} == expected
        print(level, counts["zero"], counts["excluded"], counts["choice"], counts["forced"])
    assert data.keys() == used
    if native:
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        if record:
            with path.open("xb") as out:
                out.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"], ["--record"]):
        raise SystemExit("Enable assertions. Use --native or --record.")
    verify(bool(sys.argv[1:]), "--record" in sys.argv)
