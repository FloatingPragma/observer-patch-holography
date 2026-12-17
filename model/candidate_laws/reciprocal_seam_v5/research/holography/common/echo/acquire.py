"""Produce fresh terminal and intervening detector trials with the registered v5 law."""

import json
import sys
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ..... import dynamics as law
from ...receivers import stream

HERE = Path(__file__).resolve().parent
BASE = 1597150000
SHOTS = 2**46
LABELS = {3: (5, 4), 4: (5, 1), 0: (2, 1), 1: (4, 1), -4: (1, 5)}
RUNS = [(1104, 3), (1104, 4), (1104, -4), (1112, 4), (1112, 1), (1112, 0)]
# All three panels have identical appointments and detector settings.
BANKS = ("matched", "reversed", "scrambled")


def setup():
    run = stream.read_verified("manifest.json", stream.PIN, stream.ROOT)
    key = "catalogue/central.json"
    h = run["files"][stream.SLICE + "/" + key]["sha256"]
    entries = stream.read_verified(key, h, stream.ROOT)
    net = nx.Graph()
    for r in entries:
        if r["depth"]:
            a, b = [k - BASE for k in r["owners"]]
            assert a < b
            net.add_edge(a, b, dep=r["depth"], flux=r["flux"])
    sites = sorted(nx.node_connected_component(net, 1118))
    order = sorted(
        (net[a][b]["dep"], min(a, b), max(a, b)) for a, b in net.subgraph(sites).edges()
    )
    assert len(order) == 16 and len(sites) == 15
    trees = []
    for rev in (False, True):
        sub = nx.Graph()
        sub.add_nodes_from(sites)
        for _, i, j in sorted(order, reverse=rev):
            if not nx.has_path(sub, i, j):
                sub.add_edge(i, j)
        trees.append([k for k, (_, a, b) in enumerate(order) if sub.has_edge(a, b)])
        assert nx.is_tree(sub) and sub.degree(1104) == sub.degree(1112) == 1
    assert set.union(*map(set, trees)) == set(range(16))
    flux = [net[a][b]["flux"] for _, a, b in order]
    blind = np.random.default_rng(20261217172).integers(-4, 5, len(order)).tolist()
    return {
        "sha256": stream.PIN,
        "records": h,
        "sites": sites,
        "order": order,
        "trees": trees,
        "shots": SHOTS,
        "runs": RUNS,
    }, dict(zip(BANKS, [flux, [-x for x in flux], blind], strict=True))


def native(reg, index, fields, sender, contrast):
    sites = reg["sites"]
    edges = [
        (sites.index(a), sites.index(b))
        for k in reg["trees"][index]
        for _, a, b in [reg["order"][k]]
    ]
    flux = [fields[k] for k in reg["trees"][index]]
    tag, bg = LABELS[contrast]
    assert law.CHARGE_THIRDS[bg] - law.CHARGE_THIRDS[tag] == contrast
    word = [bg] * len(sites)
    word[sites.index(sender)] = tag
    [((after, links, records), z)] = law.primary(word, edges, flux).items()
    assert (
        len(records) == len(edges)
        and z == 1
        and after == tuple(word)
        and links == tuple(flux)
    )
    s = law.Sector(edges, dict(enumerate(after)), links)
    assert len(s.words) == len(sites)
    where = [sites[w.index(tag)] for w in s.words]
    assert where[0] == sender
    steps = [expm(-1j * s._generator(layer)) for layer in s.layers]
    visit = next(
        i
        for i, layer in enumerate(s.layers, 1)
        if any(sites.index(sender) in edges[k] for k in layer)
    )
    times = [np.eye(len(sites))]
    period = len(steps)
    for j in range(visit + 13 * period):
        times.append(steps[j % period] @ times[-1])
    # Work directly with sharp sectors, without a path-distance formula.
    first = {}
    echo = {}
    for site in sites:
        if site == sender:
            continue
        i = where.index(site)
        f = next(t for t, u in enumerate(times) if abs(u[i, 0]) ** 2 > 1e-12)
        first[site] = (f, float(abs(times[f][i, 0]) ** 2))
        yes = np.zeros(len(sites), dtype=complex)
        yes[i] = times[f][i, 0]
        no = times[f][:, 0] - yes
        prior = 0.0
        for stop in range(f, len(times)):
            if (stop - visit) % period == 0:
                both = float(abs(yes[0]) ** 2)
                if both > 1e-13:
                    echo[site] = [
                        stop,
                        prior,
                        both,
                        float(both + abs(no[0]) ** 2),
                        float(abs(times[stop][0, 0]) ** 2),
                    ]
                    break
                prior = both
            gate = steps[stop % period]
            yes = gate @ yes
            no = gate @ no
        assert site in echo
    late = [
        [float(abs(times[visit + t * period][where.index(k), 0]) ** 2) for k in sites]
        for t in range(9, 14)
    ]
    return first, echo, late


def shots(rng, p):
    assert -1e-12 <= p <= 1 + 1e-12
    return int(rng.binomial(SHOTS, min(1, max(0, p))))


def train():
    reg, banks = setup()
    rng = np.random.default_rng(20261217173)
    readings = {}
    for key, fields in banks.items():
        entries = []
        for h in range(2):
            counts = []
            for sender, j in RUNS[:2]:
                first, _, _ = native(reg, h, fields, sender, j)
                counts.append([[s, t, shots(rng, p)] for s, (t, p) in first.items()])
            entries.append(counts)
        readings[key] = entries
    return {"registration": reg, "cohorts": readings}


def held():
    reg, banks = setup()
    data = {}
    rng = np.random.default_rng(20261217174)
    for key, fields in banks.items():
        entries = []
        for h in range(2):
            cases = []
            for sender, j in RUNS:
                _, echo, late = native(reg, h, fields, sender, j)
                cases.append(
                    {
                        "echo": [
                            [s, t, *[shots(rng, p) for p in probs]]
                            for s, (t, *probs) in echo.items()
                        ],
                        "later": [[shots(rng, p) for p in row] for row in late],
                    }
                )
            entries.append(cases)
        data[key] = entries
    return data


def seal():
    return {
        k: stream.digest(HERE / k)
        for k in (
            "PLAN.md",
            "acquire.py",
            "solve.py",
            "forward.py",
            "train.json",
            "forecast.json",
        )
    }


if __name__ == "__main__":
    stage = sys.argv[1]
    if stage == "train":
        data = train()
    elif stage == "seal":
        data = seal()
    elif stage == "held":
        assert seal() == json.loads((HERE / "seal.json").read_text())
        data = held()
    else:
        raise ValueError(stage)
    with (HERE / (stage + ".json")).open("x") as target:
        target.write(json.dumps(data, separators=(",", ":")) + "\n")
    print(stage, stream.digest(Path(target.name)))
