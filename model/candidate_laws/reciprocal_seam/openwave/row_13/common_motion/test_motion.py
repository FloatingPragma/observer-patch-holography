"""Independent mode replay from the opening impulses through terminal exchange."""

from fractions import Fraction as F
from itertools import product
import json
from pathlib import Path
import networkx as nx
import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_13.common_motion import move

HERE = Path(__file__).resolve().parent


def read(name):
    return json.loads((HERE / name).read_bytes())


@pytest.fixture(scope="module")
def setup():
    pre = read("../gradient_release/impulses.json")
    post = read("../uniform_release/word.json")
    drive = read("drives.json")
    data, g = move.support.source()
    result = read("result.json")
    assert data["sphere_sha256"] == result["archive_sha256"]
    f, _ = move.launch.complete()
    edges = sorted(g.edges)
    order = [f.edges.index(e) for e in edges]
    C = f.c[order]
    # Invert the delivery tree on balanced charges. All pulse columns below
    # are in the sorted seam order of the recorded bare swaps.
    inc = np.array([[int(i == a) - int(i == b) for a, b in edges] for i in range(80)])
    tree = move.source.opening_tree(g)
    active = [i for i, e in enumerate(edges) if tree.has_edge(*e)]
    paths = np.zeros((80, 105))
    paths[1:, active] = np.linalg.inv(inc[1:, active]).T
    assert np.array_equal(paths, np.rint(paths))
    projection = np.linalg.pinv(inc)
    write = f.write[:, order]
    np.testing.assert_allclose(write @ projection, 0, atol=1e-13)

    def amplitudes(record):
        # Return one row per delivery site, all referenced to the last slot.
        v = np.zeros((80, 26), complex)
        for k, slot in enumerate(record["post"]):
            powers = 10 - k
            v[record.get("sites", record.get("addresses"))] += (
                np.array(slot) @ C.T @ write.T
            ) * f.phase**powers
        return v

    opening = np.zeros(80)
    opening[[0, 9]] = -3
    opening[[3, 16, 7, 8, 6, 11]] = 1
    # Before-services pulse k is made k steps before the transfer, so
    # to release it traverses 10+k intervals.
    baseline = -(opening @ paths @ write.T) * f.phase**10
    for k, slot in enumerate(pre["impulses"]):
        baseline -= (
            opening[pre["sites"]] @ np.array(slot) @ C.T @ write.T
        ) * f.phase ** (10 + k)
    old = (paths @ write.T) * f.phase**10 + amplitudes(post)
    new = (paths @ write.T) * f.phase**10 + amplitudes(drive)
    return data, g, result, f, projection, write, baseline, old, new


def adjacency(words):
    # Use the four ternary coordinates to identify detector settings.
    labels = np.array(list(product(range(3), repeat=4)))
    x, y = np.where(np.count_nonzero(labels[:, None] != labels, axis=2) == 1)
    assert len(x) == 648
    assert np.all(np.count_nonzero(words[x] != words[y], axis=1) == 2)
    return x, y


@pytest.mark.parametrize("family", ["neutral", "positive"])
@pytest.mark.parametrize("case", ["together", "apart"])
def test_transport(setup, family, case):
    data, g, result, f, projection, write, baseline, old, new = setup
    spec = data[family]
    report = result[family][case]
    scale = result["unit"]
    words = np.array([z["q"] for z in spec["rows"]])
    start = spec["sites"]
    end = report["end"]
    occupied = np.eye(80)[start]
    pre = words @ occupied
    post = words @ np.eye(80)[end]
    assert all(i != j for i, j in zip(start[:9], end[:9]))
    assert len(set(end)) == 10 and 1 not in end
    assert all(nx.is_connected(g.subgraph(end[i : i + 3])) for i in (0, 3, 6))
    assert np.array_equal(
        words, np.array(list(move.support.sharp_words(int(family == "positive"))))
    )
    assert nx.number_connected_components(g.subgraph(end[:9])) == report["pieces"]
    assert (report["pieces"] == 1) == (case == "together")
    # Move ten distinct stocks, including the silent uppers. Track the
    # current of all 81 words without using transfer() or endpoint().
    edges = sorted(g.edges)
    holders = list(range(80))
    impulses = np.zeros((81, 105))
    for k in report["bare_swaps"]:
        a, b = edges[k]
        i, j = holders[a], holders[b]
        impulses[:, k] += pre[:, j] - pre[:, i]
        holders[a], holders[b] = j, i
    assert [holders[x] for x in end] == start
    assert np.array_equal(pre[:, holders], post)

    tree = move.source.opening_tree(g)
    assert all(tree.has_edge(*edges[k]) for k in report["bare_swaps"])
    inc = np.array([[int(i == a) - int(i == b) for a, b in edges] for i in range(80)])
    assert np.array_equal(impulses @ inc.T, post - pre)

    def steady(q):
        return ((q @ projection.T) ** 2).sum(axis=1) / 18

    def cost(z):
        return abs(z) ** 2 @ (2 * f.nu)

    start_price = steady(pre)
    finish = steady(post)
    expected = finish - start_price
    np.testing.assert_allclose(
        start_price, [float(F(z["gradient"])) for z in spec["rows"]], rtol=0, atol=1e-12
    )
    assert abs(finish.mean() - report["steady"] / scale) < 1.1e-12
    assert sum(expected > 1 / 150) == report["above_allowance"] > 0
    assert sum(expected < 0) == report["below_zero"] > 0
    assert abs(expected.max() - report["maximum_steady_change"] / scale) < 1.1e-12
    source = baseline + pre @ old
    release = float(F(spec["release"]))
    assert abs((start_price + cost(source)).mean() - release) < 1e-12
    assert (18 * cost(source)).max() <= float(F(spec["residual_radius"])) ** 2 + 1e-12
    # A net work limit does not fund the intermediate pulses. At the end
    # of slot zero a reverse triangle estimate applies for every launch wait.
    drive = read("drives.json")
    C = f.c[[f.edges.index(e) for e in edges]]
    kick = (post - pre)[:, drive["sites"]] @ np.array(drive["post"][0]) @ C.T
    first = np.sqrt(cost((impulses + kick) @ write.T))
    assert ((first - np.sqrt(cost(source))) ** 2).mean() > 300_000
    x, y = adjacency(words)
    # Detector pulse on the changed charge word relative to the idle one.
    final_pulses = (post[y] - post[x]) @ new
    assert np.linalg.norm(final_pulses) > 0
    # Triangle bounds on rotating modal amplitudes give a separate
    # certificate for all waits, including unobserved intermediate phases.
    pulse = (post - pre) @ new

    def length(z):
        return np.linalg.norm(z, axis=1)

    r = (
        length(source[x] - source[y])
        + length(pulse[x] - pulse[y])
        + length(final_pulses)
    )
    assert r @ r / 162 < report["exchange_deficit_upper"] / scale
    assert (
        finish + (np.sqrt(cost(source)) + np.sqrt(cost(pulse))) ** 2
    ).mean() < report["released_upper"] / scale
    # A naked path transposition leaves a transverse displacement, a
    # distinguishable control for the near-unit detector visibility.
    plain = np.zeros((len(x), 105))
    for n, (u, v) in enumerate(zip(x, y, strict=True)):
        i, j = np.flatnonzero(post[v] != post[u])
        route = nx.shortest_path(tree, i, j)
        for a, b in zip(route, route[1:]):
            plain[n, edges.index(tuple(sorted((a, b))))] = (post[v, i] - post[u, i]) * (
                1 if a < b else -1
            )
    uncompensated = plain @ write.T * f.phase**10
    for before, after in [(0, 0), (1, 13), (67, 150), (1024, 383)]:
        incoming = source * f.phase**before
        bare = finish + cost(incoming + impulses @ write.T)
        assert bare.mean() >= report["bare_lower"] / scale - 1e-12 > release + 1 / 150
        shifted = incoming * f.phase**10 + (post - pre) @ new
        work = finish + cost(shifted)
        assert work.mean() <= report["released_upper"] / scale + 1e-12
        assert (work.mean() < release + 1 / 150) == (case == "together")
        # The length of the two-angle interference signal is the absolute
        # coherent overlap. Free propagation also acts on the idle arm.
        idle = shifted * f.phase ** (after + 10)
        mark = idle[x] + uncompensated - idle[y]
        assert (-np.expm1(-0.5 * (abs(mark) ** 2).sum(axis=1))).sum() / 81 > 1e-3
        diff = idle[x] + final_pulses - idle[y]
        deficit = (-np.expm1(-0.5 * (abs(diff) ** 2).sum(axis=1))).sum() / 81
        assert 0 < deficit <= report["exchange_deficit_upper"] / scale < 1e-6


def test_disconnected_witnesses(setup):
    _, g, result, _, projection, *_ = setup
    # Independent finite 81-dimensional dual check on all low-price positive
    # split layouts. The largest uniform-vector component is constrained by
    # the spectral gap of the four-coordinate exchange graph.
    floor = result["floor"]
    scale = result["unit"]
    L = floor["penalty"]
    uniform = np.ones((81, 81)) / 81
    q = np.array(list(move.support.sharp_words(1)))
    x, y = adjacency(q)
    lap = 8 * np.eye(81)
    lap[x, y] -= 1
    assert np.isclose(np.linalg.eigvalsh(lap)[1], 3)
    assert len(floor["splits"]) == 7
    for r in floor["splits"]:
        s = r["sites"]
        assert not nx.is_connected(g.subgraph(s[:9]))
        prices = ((q @ projection[:, s].T) ** 2).sum(axis=1) / 18
        assert abs(prices.mean() - r["mean"] / scale) < 1.1e-12
        assert abs(prices.var() - r["variance_upper"] / scale) < 1.1e-12
        # The tight bound uses a Lagrange multiplier directly, without
        # expanding the cross term or a pointwise square-root inequality.
        lo = (
            np.linalg.eigvalsh(np.diag(prices) + L * (np.eye(81) - uniform))[0]
            - L * 1e-6 / 3
        )
        assert lo > floor["positive"] / scale
    for family in ["positive", "neutral"]:
        assert (
            floor[family]
            > result[family]["allowed_upper"]
            > result[family]["together"]["released_upper"]
        )
