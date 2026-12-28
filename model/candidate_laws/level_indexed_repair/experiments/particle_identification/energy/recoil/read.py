"""Enumerate all single-unit funding histories using endpoint pages and local clocks."""

from collections import Counter, defaultdict
import gzip
from graphlib import TopologicalSorter
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent


def follow(arm, near, priority):
    events, prior, tx, rx = {}, {}, {}, {}
    counts, seen = Counter(), Counter()
    for site, text in arm["pages"].items():
        u = int(site)
        credit = 0
        for i, word in enumerate(bytes.fromhex(text), start=1):
            assert word < 6
            node = u, i
            prior[node] = [(u, i - 1)] if i > 1 else []
            if word < 3:
                v = near[u][word]
                counts[u, word] += 1
                key = (u, word, counts[u, word])
                tx[key] = node
                events[node] = ("pay", key, v, credit)
            else:
                p = priority[u][word - 3]
                k = near[p].index(u)
                seen[p, k] += 1
                key = (p, k, seen[p, k])
                rx[key] = node
                credit += 1
                events[node] = ("receive", key, u, credit)
    assert tx.keys() == rx.keys()
    for key, receive in rx.items():
        prior[receive].append(tx[key])
    # A current holding is a station integer or a named, issued ticket.
    states = [(tuple(arm["donors"]), tuple((d,) for d in arm["donors"]))]
    ambiguity = []
    for site, index in TopologicalSorter(prior).static_order():
        kind, ticket, v, clock = events[site, index]
        next_states = []
        for positions, paths in states:
            choices = [
                j
                for j, z in enumerate(positions)
                if z == (site if kind == "pay" else ticket)
            ]
            assert choices
            if len(choices) > 1:
                ambiguity.append([site, index, clock])
            for j in choices:
                new = list(positions)
                route = list(paths)
                if kind == "pay":
                    new[j] = ticket
                else:
                    new[j] = site
                    route[j] = (*route[j], site)
                next_states.append((tuple(new), tuple(route)))
        states = next_states
    assert all(
        Counter(ps) == Counter({int(u): v for u, v in arm["occupiedTraps"].items()})
        for ps, _ in states
    )
    for _, paths in states:
        assert sum(len(path) - 1 for path in paths) == len(tx)
    # Verify the separately recorded work-order witness, without using it for funding assignments.
    actual = {(u, k, n): (v, c) for step in arm["visits"] for u, k, n, c, v in step}
    assert actual == {key: (events[a][2], events[a][3]) for key, a in tx.items()}
    return states, sorted(set(tuple(x) for x in ambiguity)), len(tx), events


def run():
    raw = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    near = {int(u): v for u, v in raw["physicalNeighbours"].items()}
    priority = {int(u): v for u, v in raw["priority"].items()}
    atlas = raw["atlas"]
    which, terminal = {}, {}
    for name, guide in atlas.items():
        for i, p in guide["ports"].items():
            terminal[p["trap"]] = (name, int(i))
            for d in (*p["donors"], p.get("longDonor")):
                if d is not None:
                    which[d] = (name, int(i))
    result = {}
    for name, arm in raw["arms"].items():
        states, amb, work, observed = follow(arm, near, priority)
        starts = [which[d] for d in arm["donors"]]
        destinations = sorted({tuple(terminal[u] for u in ps) for ps, paths in states})
        assert all(Counter(d) == Counter(starts) for d in destinations)
        if name != "long/0,2":
            assert len(states) == 1 and not amb
            expect = []
            for g, i in starts:
                forward = sorted((j - i) % 6 or 6 for group, j in starts if group == g)
                expect.append((g, (i + forward[0]) % 6))
            assert destinations == [tuple(expect)]
        else:
            assert len(states) == len(destinations) == 2
            assert amb == [(atlas["A"]["ports"]["2"]["ring"], 3, 2)]
        gates = {
            int(p["gate"]) for guide in atlas.values() for p in guide["ports"].values()
        }
        clocks = {
            str(u): [(v[0], v[3]) for (h, n), v in observed.items() if h == u]
            for u in sorted(gates)
            if str(u) in arm["pages"]
        }
        result[name] = dict(
            starts=starts,
            terminals=destinations,
            assignments=len(states),
            paths=[paths for ps, paths in states],
            ambiguousAt=amb,
            totalPayments=work,
            gateClocks=clocks,
        )
        if name.startswith("separate"):
            pi, donor = name.split("/")[1:]
            for g, i, k in (("A", 0, donor[0]), ("B", int(pi[-1]), donor[1])):
                solo = raw["arms"][f"solo/{g}/{i}/{k}"]
                assert all(
                    arm["pages"][home] == page for home, page in solo["pages"].items()
                )
                assert work == 22
        if name.startswith("same"):
            assert work == 6 + 5 * len(starts)
    for variant in ("0,2", "0,4"):
        short = result[f"same/{variant}/00"]
        long = result[f"long/{variant}"]
        assert long["totalPayments"] == short["totalPayments"] + 2
    return dict(exposures=len(result), arms=result)


if __name__ == "__main__":
    result = run()
    serialized = json.loads(json.dumps(result))
    f = HERE / "results.json.gz"
    if sys.argv[1:] == ["--write"]:
        f.write_bytes(
            gzip.compress(
                json.dumps(serialized, separators=(",", ":")).encode(), mtime=0
            )
        )
    else:
        assert json.loads(gzip.decompress(f.read_bytes())) == serialized
    for key in (
        "solo/A/0/0",
        "same/0,2/00",
        "same/0,4/00",
        "same/0,2,4/000",
        "separate/0,2/00",
        "long/0,2",
        "long/0,4",
    ):
        r = result["arms"][key]
        print(
            key, r["totalPayments"], r["assignments"], r["terminals"], r["ambiguousAt"]
        )
