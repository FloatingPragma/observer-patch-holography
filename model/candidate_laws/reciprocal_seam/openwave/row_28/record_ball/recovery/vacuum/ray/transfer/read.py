"""Apply a local clock and a fixed colour reader to the catalogue receivers."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import asin, pi, sin, sqrt
from pathlib import Path

import networkx as nx
import numpy as np

from ....reference import read as ref
from .. import read as ray

HERE = Path(__file__).resolve().parent
ball = ref.ball
ATOL = 2e-14
# Index in the aperture, orientation held by the clock reader, and peer.
HANDS = [(54, 1597173411, 1597173409), (0, 1597173328, 1597173331)]
# Settled loads and charges in shot zero, in the order of each clock.
STOCK = {
    1597173411: (2, -3),
    1597173409: (1, 0),
    1597173328: (1, -3),
    1597173331: (2, -3),
}


def archive(root, prior, g, access):
    directory = root / prior["run"]
    assert ray.marker.digest(directory / "manifest.json") == prior["manifest"]
    manifest = json.loads((directory / "manifest.json").read_bytes())

    def table(name, width, dtype="u1"):
        f = directory / "material" / name
        assert (
            f.stat().st_size
            == manifest["files"][f"{prior['run']}/material/{name}"]["bytes"]
        )
        return np.memmap(f, dtype=dtype, mode="r").reshape(-1, width)

    keys = table("keys.u64", 1, "<u8").ravel()
    rows = table("rows.u8", 48)
    e = table("electric.i8", 8, "i1")
    ordered = sorted(g)
    ids = keys.searchsorted(ordered)
    assert all(keys[ids] == ordered)
    assert [
        k for k, status in zip(ordered, rows[ids, 2], strict=True) if status == 2
    ] == access["blocked"]
    assert all(rows[keys.searchsorted(access["docks"]), 1] == 0)
    for x, entry in STOCK.items():
        i = keys.searchsorted(x)
        assert keys[i] == x and (rows[i, 1], e[i, 6]) == entry


def clock(edges, chart, hand):
    i, x, y = hand
    assert edges[i] == tuple(sorted((x, y)))
    used = set()
    for raw in chart["declared_faces_by_offset"]:
        f = list(map(int, raw))
        used.update(tuple(sorted(pair)) for pair in zip(f, f[1:] + f[:1]))
    assert (
        edges[i] not in used
        and int(chart["chart_edges_and_initial_outward_thirds"][i][2]) == 0
    )
    assert sorted((STOCK[x][0], STOCK[y][0])) == [1, 2]
    u = ball.exchange(pi / 2)

    def rates(single):
        a, b = (single, 6) if STOCK[x][0] == 1 else (6, single)
        z = ball.swap_term(a, b, 0)
        rates = []
        for n in range(4):
            phase = np.diag([1, 1, np.exp(-1j * n * z.flux**2 / 108), 1])
            amp = (u.conj().T @ phase @ u)[2, 1]
            p = abs(amp) ** 2
            assert abs(p - sin(n * z.flux**2 / 216) ** 2) < ATOL
            rates.append(p if n and z.flux else 0.0)
        return np.array(rates)

    def numbers(p):
        return [float(f"{t:.14g}") for t in p]

    sharp = rates(4 if STOCK[x][1] != STOCK[y][1] else 5)
    mixed = sum(rates(k) for k in range(1, 6)) / 5
    assert min(np.diff(mixed)) > 0.003
    return dict(owner=x, peer=y, link=i, shot_zero=numbers(sharp), rates=numbers(mixed))


def route(g, path, edge, docks):
    """Test a stock-independent shift of +2 using restored endpoint paths."""
    u, v = edge
    _, a, b, j = path["sites"]
    weak = path["reserve"][-1]
    lft = min(set(g[u]) - {v})
    assert set(path["sites"] + path["reserve"] + docks) <= set(g)
    short = g.copy()
    short.remove_edge(u, v)

    # Vacate the two endpoints that will take a +1 across the test link.
    def walk(graph, start, finish):
        distance = nx.single_source_shortest_path_length(graph, finish)
        result = [start]
        while result[-1] != finish:
            last = result[-1]
            result.append(
                min(x for x in graph[last] if distance.get(x) == distance[last] - 1)
            )
        return result

    traces = [
        walk(short, docks[0], lft),
        walk(short, docks[1], u),
        walk(short, weak, v),
    ]
    rear = g.subgraph(set(g) - {lft, u})
    traces.extend([walk(rear, b, v) + [u, lft], walk(rear, j, v) + [u]])
    word = []
    for chain in traces:
        assert len(chain) == len(set(chain))
        hops = list(zip(chain, chain[1:]))
        word.extend(hops + hops[-2::-1])
    # Every endpoint charge pair, with independent labels on intermediate stocks.
    for s, t in np.ndindex(7, 7):
        nodes = set().union(*map(set, traces))
        incoming = dict.fromkeys(nodes, 6)
        incoming.update({docks[0]: 0, docks[1]: 0, weak: 5, j: 1, b: 2, u: s, lft: t})
        occupied = incoming.copy()
        tags = {k: k for k in incoming}
        field = defaultdict(int)

        def run(steps):
            for p, q in steps:
                assert g.has_edge(p, q)
                e = tuple(sorted((p, q)))
                sign = 1 if p < q else -1
                m = ball.swap_term(occupied[p], occupied[q], sign * field[e])
                tags[p], tags[q] = tags[q], tags[p]
                occupied[p], occupied[q] = m.left, m.right
                field[e] = sign * m.flux

        run(word)
        assert field[edge] == 2
        assert (tags[u], tags[lft], tags[v]) == (j, b, weak)
        assert all(tags[z] == z for z in nodes - set(docks + [u, v, lft, j, b, weak]))
        run(reversed(word))
        assert (
            occupied == incoming
            and all(p == q for p, q in tags.items())
            and not any(field.values())
        )
    return dict(
        docks=docks,
        spectator=lft,
        lengths=[len(c) - 1 for c in traces],
        exchanges=len(word),
        word_sha256=sha256(json.dumps(word).encode()).hexdigest(),
    )


def amplitudes(f, midpoint=2, selective=True, fire=True):
    """Columns A,B,R. Arms C,W and W,C carry charges +1,-3 and -3,+1."""
    v = ref.ports()[0]
    w = ref.parent.channel.phases()[5]
    result = np.zeros((2, 3), complex)
    for k in range(3):
        z = ball.swap_term(k + 1, 5, f + midpoint)
        back = ball.swap_term(z.left, z.right, z.flux)
        assert z.flux == f + midpoint - 4 and back.flux == f + midpoint
        angle = pi / 4 if selective else pi / 2
        u = ball.exchange(angle)[1:3, 1:3]
        if selective:
            u = u.conj().T @ np.diag([v[k, k], w]) @ u
        phase = np.exp(
            -1j
            * int(fire)
            * np.array([float(back.flux) ** 2, float(z.flux) ** 2])
            / 108
        )
        result[:, k] = (u.conj().T @ np.diag(phase) @ u)[:, 0]
    assert np.allclose(np.sum(abs(result) ** 2, axis=0), 1, atol=ATOL, rtol=0)
    return result


def blocks(f, tester="j", **kwargs):
    psi = ref.prepare()
    if tester == "b":
        psi = psi.swapaxes(1, 2)
    kept, rejected = [ref.home(psi * col) for col in amplitudes(f, **kwargs)]
    np.testing.assert_allclose(kept + rejected, np.eye(3) / 3, atol=ATOL, rtol=0)
    return kept, rejected


def odd(loss):
    d = ball.exchange(pi / 2) @ np.kron(np.diag([1, 1j]), np.eye(2))
    return float((d @ np.kron(loss, loss) @ d.conj().T)[1, 1].real)


def report(f):
    kept, rejected = blocks(f)
    p = sin(float(f) / 27) ** 2
    loss = rejected[:2, :2] * 1.5
    other = blocks(f, "b")[1][:2, :2] * 1.5
    np.testing.assert_allclose(loss, np.diag([p / 2, 0]), atol=ATOL, rtol=0)
    np.testing.assert_allclose(other, np.diag([0, p / 2]), atol=ATOL, rtol=0)
    assert odd(loss) < 1e-27
    balanced = odd((loss + other) / 2)
    assert abs(balanced / (p * p / 16) - 1) < 1e-9
    unfiltered = blocks(f, selective=False)[1]
    np.testing.assert_allclose(unfiltered, p * np.eye(3) / 3, atol=ATOL, rtol=0)
    assert abs(odd(unfiltered[:2, :2] * 1.5) / (p * p / 4) - 1) < 1e-9
    np.testing.assert_allclose(blocks(f, fire=False)[1], 0, atol=ATOL, rtol=0)
    raw = ref.read_home(kept)
    ratios = [x["to_reference"] / x["from_reference"] for x in raw.values()]
    np.testing.assert_allclose(ratios, [1 - p, 1, 1 - p / 2], atol=5e-10, rtol=0)

    def sig(x):
        return float(f"{x:.12g}")

    prob = float(rejected.trace().real)
    inferred = 27 * asin(sqrt(3 * prob))
    assert abs(inferred / abs(float(f)) - 1) < 1e-10
    return dict(
        field=str(f),
        per_trial=sig(prob),
        per_active=sig(loss.trace().real),
        retained=raw,
        odd=0,
        mixed_odd=sig(balanced),
        inferred_magnitude=sig(inferred),
    )


def audit(root=None):
    prior = ray.audit(root)
    assert json.loads(json.dumps(prior)) == json.loads(
        (ray.HERE / "record.json").read_bytes()
    )
    chart = json.loads((ray.marker.FIELD / "manifest.json").read_bytes())
    edges, _ = ray.marker.history(chart, prior["pulse"], False)
    path = ball.path(None)
    assert path["manifests"][prior["run"]] == prior["manifest"]
    g = ball.pilot.geometry()[6]
    access = json.loads((HERE / "access.json").read_bytes())
    if root:
        archive(root, prior, g, access)
    g.remove_nodes_from(access["blocked"])
    g = g.subgraph(nx.node_connected_component(g, path["sites"][1]))
    clocks = [clock(edges, chart, h) for h in HANDS]
    assert clocks[0]["rates"] == clocks[1]["rates"]
    assert clocks[0]["shot_zero"][2] > 0 and max(clocks[1]["shot_zero"]) == 0
    for c in clocks:
        for n, value in enumerate(c["rates"]):
            for error in [-0.001, 0.001]:
                assert (
                    min(range(4), key=lambda z: abs(value + error - c["rates"][z])) == n
                )
    tests = []
    for i, t, col in [(51, 2, 0), (1, 3, 1)]:
        f = Q(prior["observed"][t][col])
        assert all(Q(line[col]) == 0 for line in prior["observed"][:t])
        assert clocks[col]["owner"] in edges[i]
        tests.append(
            dict(
                edge=i,
                pair=edges[i],
                count=t,
                clock=clocks[col],
                route=route(g, path, edges[i], access["docks"]),
                signal=report(f),
            )
        )
    assert np.max(abs(blocks(Q(0))[1])) < ATOL
    false = float(blocks(Q(0), midpoint=1)[1].trace().real)
    assert abs(false - sin(1 / 27) ** 2 / 3) < ATOL
    scale = (
        tests[1]["signal"]["inferred_magnitude"]
        / tests[0]["signal"]["inferred_magnitude"]
    )
    assert abs(scale - 1 / 9) < 1e-10
    return dict(
        release=prior["release"],
        manifest=prior["manifest"],
        run=prior["run"],
        ray=ray.marker.digest(ray.HERE / "record.json"),
        reference=ray.marker.digest(ref.HERE / "record.json"),
        ports=path["ports"],
        access=ray.marker.digest(HERE / "access.json"),
        stocks=sorted(STOCK.items()),
        stations=tests,
        ratio=round(scale, 10),
        blank=0,
        miscentred_blank=round(false, 14),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    out = json.dumps(audit(args.mounted), indent=2) + "\n"
    path = HERE / "record.json"
    if args.write:
        path.write_text(out)
    assert path.read_text() == out
    print("Verified both local hands, routes and detector frequencies.")
