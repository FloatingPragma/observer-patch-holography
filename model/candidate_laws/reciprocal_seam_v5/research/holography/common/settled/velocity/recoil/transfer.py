"""Prepare the equal-price line by two measured crossings from initially zero readings."""

import argparse
import json
from pathlib import Path

import numpy as np

from . import line, experiment as e, source, reader

SEED = 202612171823
N = 2**40
OUTPUT = line.HERE / "transfer.json"


def plan(name):
    world = name == "world"
    homes = line.register()[name]["homes"].copy()
    n = len(homes)
    fill, tag, pair, out1, out2 = range(n, n+5)
    if world:
        homes.reverse()
        homes.extend([1600534000+x for x in (775, 773, 762, 546, 553)])
        links, _ = source.local()

        def rank(i, j):
            a, b = homes[i], homes[j]
            t, field = links[a][b]
            assert links[b][a] == (t, -field)
            return t
    else:
        homes.extend([2560, 3328, 3331, 768, 0])
        graph, ranks = line.v.sphere(4)

        def rank(i, j):
            a, b = homes[i], homes[j]
            assert graph.has_edge(a, b)
            return ranks[frozenset((a, b))]

    assert len(set(homes)) == n+5
    near = fill if world else 0
    links_on_line = [(j, j+1) for j in range(n-1)]
    edges = links_on_line+[(tag, pair), (near, tag), (0, fill), (n-1, out1), (n-1, out2)]
    ordered = sorted(edges, key=lambda x: rank(*x))
    assert ordered.index((tag, pair)) < ordered.index((near, tag))
    visits = []
    for i, j in ordered:
        if i == tag and j == pair:
            visits.append([i, j, -3, 1, 1])
        else:
            visits.append([i, j, 0, 1, int(j not in (out1, out2))])

    def hop(i, j):
        edge = (i, j) if (i, j) in ordered else (j, i)
        return [ordered.index(edge), j]

    moves = []
    for drain in (out1, out2):
        moves.append(hop(n-1, drain))
        moves.extend(hop(i, j) for i, j in reversed(links_on_line))
        if drain == out1:
            moves.append(hop(fill, 0))
        else:
            moves.append(hop(tag, near))
            if near != 0:
                moves.append(hop(near, 0))
    return dict(homes=homes, stock=[1]*n+[1, 0, 6, 0, 0], visits=visits, moves=moves,
                ranks=[rank(i, j) for i, j in ordered],
                indices=[ordered.index(edge) for edge in links_on_line])


def expected(plan):
    """Independent sharp primary and transfer probability from each measured pair."""
    word = plan["stock"].copy()
    fields, weights, stops = [], [], []
    for i, j, flux, a, b in plan["visits"]:
        terms = source.law.write(word[i], word[j], 0)
        kept = [v for v in terms if (v.flux, source.law.LOADS[v.left], source.law.LOADS[v.right])
                == (flux, a, b)]
        assert len({(v.left, v.right) for v in kept}) == 1
        weights.append(sum(abs(v.amplitude)**2 for v in kept))
        fields.append(flux)
        word[i], word[j] = kept[0].left, kept[0].right
    for k, dest in plan["moves"]:
        i, j = plan["visits"][k][:2]
        assert dest in (i, j) and word[dest] == 0 and word[i+j-dest] in (1, 5)
        change = source.law.Q[word[j]]-source.law.Q[word[i]]
        d = ((fields[k]+change)**2-fields[k]**2)/216
        g = np.pi/4
        w = np.hypot(g, d)
        weights.append(float((g*np.sin(2*w)/w)**2))
        fields[k] += change
        word[i], word[j] = word[j], word[i]
        if dest == 1:
            stops.append(fields.copy())
    return dict(word=word, fields=fields, weights=weights, stops=stops)


def prepare(root=None):
    records = {name: plan(name) for name in ("world", "sphere")}
    real = (line.run(root, {"transfers": list(records.values())}) if root is not None
            else [None]*len(records))
    jobs = []
    for (name, data), actual in zip(records.items(), real, strict=True):
        target = expected(data)
        if actual is None:
            actual = target
        for key in ("word", "fields", "stops"):
            assert actual[key] == target[key]
        np.testing.assert_allclose(actual["weights"], target["weights"], rtol=0, atol=2e-14)
        ids = data["indices"]
        n = len(ids)+1
        word = actual["word"]
        assert word == [5]+[1]*(n-1)+[0, 0, 4, 1, 1]
        assert [[row[i] for i in ids] for row in actual["stops"]] == [[-1]*(n-1), [-2]*(n-1)]
        entry = dict(tag=word[0], background=word[1], initial=[actual["fields"][i] for i in ids],
                     order=sorted(range(n-1), key=lambda k: data["ranks"][ids[k]]))
        assert entry == line.job(name, n, order="opposite" if name == "world" else "sealed")
        jobs.append(entry)
        data["terminal"] = word
        data["outgoing"] = actual["fields"]
        data["weights"] = actual["weights"]
    return records, jobs


def experiment(root=None):
    rng = np.random.default_rng(SEED)
    records, jobs = prepare(root)
    stream = line.collider(root, jobs) if root is not None else map(line.oph, jobs)
    for (key, row), steps, job in zip(records.items(), stream, jobs, strict=True):
        if root is not None:
            np.testing.assert_allclose(steps, line.oph(job), rtol=0, atol=3e-14)
        u = np.eye(len(steps[0]))
        for step in steps:
            u = step @ u
        phase, motion = e.answers(u)
        times = list(range(1, 6) if key == "world" else range(5, 44))
        # One multinomial per stop. First failure and final location
        # are mutually exclusive outcomes. No trial is discarded.
        keep = np.cumprod(row.pop("weights"))
        lost = -np.diff(np.round(np.r_[1, keep], 12))

        def sample(prob):
            cdf = np.round(np.cumsum(prob)*keep[-1], 12)
            all_rates = np.r_[lost, np.diff(np.r_[0, cdf])]
            assert min(all_rates) >= 0 and abs(sum(all_rates)-1) < 1e-10
            return rng.multinomial(N, all_rates).tolist()

        row["services"] = times
        row["motion"] = [sample(motion[t]) for t in times]
        row["delays"] = [sample(rate) for rate in phase]
    return dict(openings=line.register(), trials=N, seed=SEED, shots=records)


def read(row):
    n = len(row["indices"])+1
    count = len(row["visits"])+len(row["moves"])
    data = np.array(row["motion"]+row["delays"])
    if data.shape != (len(row["services"])+e.STOPS, count+n) or np.any(data < 0):
        raise ValueError("Check every preparation stage and terminal location")
    if np.any(data.sum(axis=1) != N):
        raise ValueError("Missing launch failures")
    accepted = data[:, count:].sum(axis=1)
    if min(accepted) < N//10:
        raise ValueError("Preparation under ten percent")
    y = data[:, count:]/accepted[:, None]
    error = 4/np.sqrt(accepted.min())+1e-9
    lag = reader.lag(y[-e.STOPS:, 0], error+reader.LEAK)
    return dict(rate=accepted.sum()/(N*len(data)), p=y, radius=error, gap=reader.gap(lag, n))


def render(doc):
    head = json.dumps({k: v for k, v in doc.items() if k != "shots"}, indent=1)
    rows = []
    for key, row in doc["shots"].items():
        fields = []
        for k, v in row.items():
            value = json.dumps(v)
            if k in ("motion", "delays"):
                value = "[\n"+",\n".join("    "+json.dumps(x) for x in v)+"\n   ]"
            fields.append(f'   "{k}": '+value)
        rows.append(f'  "{key}": {{\n'+",\n".join(fields)+"\n  }")
    return head[:-2]+',\n "shots": {\n'+",\n".join(rows)+"\n }\n}\n"


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("collider", type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    doc = experiment(args.collider)
    if args.write:
        OUTPUT.write_text(render(doc), encoding="utf-8", newline="\n")
    elif render(doc) != OUTPUT.read_text(encoding="utf-8"):
        raise ValueError("Check the two-transfer preparation")
    for name, row in doc["shots"].items():
        data = read(row)
        pos = data["p"][len(row["services"])-1]
        print(name, data["rate"], pos @ np.arange(len(pos)), data["radius"], data["gap"])
