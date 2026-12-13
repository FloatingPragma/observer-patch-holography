"""A terminal reference can reveal the neutral uppers that a filled camera hides."""

from itertools import combinations, pairwise
import networkx as nx
import numpy as np

from ...research.common_source.motion import COUNTS
from ...research.free_records.box import cli
from ...research.repair_geometry import camera, geometry, probe
from ...research.tie_code.study import Q
from ...source import RELEASE
from ..joint_field import protected

TOL = 2e-12
REFERENCE = 1553016908


def meter(ids):
    def arm(labels, setting):
        return probe.measure(tuple(ids), labels, (0, 0), setting)

    vv = arm((0, 0), "identical")
    uu = arm((4, 4), "identical")
    even = arm((0, 4), "even")
    odd = arm((0, 4), "odd")
    uv = arm((4, 0), "sharp")
    vu = arm((0, 4), "sharp")
    for p in (vv, uu):
        np.testing.assert_allclose(p, even, atol=TOL, rtol=0)
    for p in (uv, vu):
        np.testing.assert_allclose(p, (even + odd) / 2, atol=TOL, rtol=0)
    assert max(abs(even[:3] - odd[:3])) < TOL and odd[-1] - even[-1] > 0.8
    return dict(
        owners=ids,
        waits=list(probe.WAITS),
        VV=vv.tolist(),
        UU=uu.tolist(),
        UV_even=even.tolist(),
        UV_odd=odd.tolist(),
        VU=vu.tolist(),
        UV=uv.tolist(),
    )


def routing(row):
    # Slot 10 is a new, held vacancy beyond 9. Permute endpoints by swaps,
    # restoring each intermediate holder irrespective of its label.
    edges = [tuple(e) for e in row["edges"]] + [(9, 10)]
    tree = nx.Graph(edges)
    assert nx.is_tree(tree) and tree.degree(7) == tree.degree(8) == 1
    assert (
        edges[0] == (6, 8)
        and edges[2] == (6, 7)
        and row["priorities"][0:3:2] == [2, 14]
    )
    sides = []
    for i, j in edges:
        g = tree.copy()
        g.remove_edge(i, j)
        sides.append(nx.node_connected_component(g, i))

    def move(source, target, tokens, charge, flux):
        path = nx.shortest_path(tree, tokens.index(source), target)
        steps = list(pairwise(path))
        for i, j in steps + steps[-2::-1]:
            tokens[i], tokens[j] = tokens[j], tokens[i]
            k = edges.index((i, j)) if (i, j) in edges else edges.index((j, i))
            flux[k] += (charge[j] - charge[i]) * (1 if edges[k] == (i, j) else -1)
            charge[i], charge[j] = charge[j], charge[i]
        return len(steps) + len(steps[-2::-1])

    sizes = []
    for neutral in combinations(range(10), 2):
        for lower in combinations(sorted(set(range(10)) - set(neutral)), 2):
            # A fresh blank reference and a control using the other neutral.
            for reference in (False, True):
                for selected in neutral:
                    other = 10 if reference else sum(neutral) - selected
                    tokens = list(range(11))
                    charge = [
                        0 if i in (*neutral, 10) else -3 if i in lower else 1
                        for i in tokens
                    ]
                    flux = [sum(charge[i] for i in part) for part in sides]
                    size = sum(
                        move(s, t, tokens, charge, flux)
                        for s, t in [(other, 7), (lower[0], 6), (selected, 8)]
                    )
                    assert tokens[6:9] == [lower[0], other, selected]
                    assert charge[6:9] == [-3, 0, 0] and flux[0] == flux[2] == 0
                    assert flux == [sum(charge[i] for i in part) for part in sides]
                    sizes.append(size)
    return dict(trials=len(sizes), maximum_swaps=max(sizes))


def lifts(data, terms):
    # For every original word these copies are mutually disjoint. The equal
    # superposition of the columns at each word is the normalized lift.
    words, stride, _, flux = data
    u = np.where(words == 4)[1].reshape(len(words), 2)
    names = []
    for count in range(3):
        copies = np.repeat(words[:, None, :], 2 if count == 1 else 1, axis=1)
        if count == 0:
            copies[copies == 4] = 0
        if count == 1:
            copies[np.arange(len(words))[:, None], np.arange(2), u] = 0
        assert (np.sum(copies == 4, axis=-1) == count).all()
        charges = np.asarray(Q)[copies]
        assert (charges == np.asarray(Q)[words][:, None, :]).all()
        codes = copies @ stride
        assert len(np.unique(codes)) == codes.size
        for j, ((a, b), (_, _, flip)) in enumerate(terms):
            moved = codes + (copies[:, :, b] - copies[:, :, a]) * (
                stride[a] - stride[b]
            )
            np.testing.assert_array_equal(
                np.sort(moved, axis=1), np.sort(codes[flip], axis=1)
            )
            np.testing.assert_array_equal(
                flux[:, j] + charges[:, 0, b] - charges[:, 0, a], flux[flip, j]
            )
        names.append(copies)
    return names


def arrivals(row, owners, witness, calibration):
    data = camera.sector(row)
    gates = list(camera.gates(row, data))
    copies = lifts(data, list(zip(row["edges"], gates, strict=True)))
    # The unrevealed source adds both companion classes. No initial class mark.
    v = camera.inputs(row, owners, witness, data).sum(axis=1) / 2
    phase = np.exp(-1j * (data[3] ** 2).sum(axis=1) / 108)
    base = calibration["VV"][-1]
    single = calibration["VU"][-1]
    radius = np.asarray(row["distances"])
    assert row["centre"] == 4 and radius[4] == 0
    records = []
    for k in range(max(COUNTS) + 1):
        if k in COUNTS:
            prob = abs(v) ** 2
            assert abs(prob.sum() - 1) < TOL
            # Read positions only on terminal copies. Weight each eligible site
            # by 1/2, including sites outside the region of interest.
            pick = prob @ (data[0] == 4) / 2
            assert abs(pick.sum() - 1) < TOL
            arms = []
            for count, bank in enumerate(copies):
                loads = prob @ np.mean(bank != 0, axis=1)
                assert abs(loads.sum() - (8 + count)) < TOL
                direct = prob @ np.mean(bank == 4, axis=1)
                np.testing.assert_allclose(
                    loads - 1 + 2 * pick, direct, atol=TOL, rtol=0
                )
                assert abs(direct.sum() - count) < TOL
                # On the reference arm the selected site's reduced input is a
                # mixture. For a single upper its partner carries the other name.
                detected = np.where(bank == 4, single, np.where(bank == 0, base, 0))
                joint = prob @ np.mean(detected, axis=1) / 2
                restored = 2 * (joint - base * pick) / (single - base)
                np.testing.assert_allclose(restored, direct, atol=TOL, rtol=0)
                assert abs(joint.sum() - (base + count * (single - base) / 2)) < TOL
                arms.append(
                    dict(
                        uppers=count,
                        return_with_vacancy=float(joint.sum()),
                        return_with_internal_neutrals=calibration[
                            ("VV", "UV_even", "UU")[count]
                        ][-1],
                        sharp_load=loads.tolist(),
                        load_one_and_neutral=direct.tolist(),
                        pick_and_return=joint.tolist(),
                        reconstructed_cumulative=[
                            float(restored[:9][radius <= r].sum()) for r in range(4)
                        ],
                    )
                )
            records.append(dict(count=k, pick=pick.tolist(), arms=arms))
        if k < max(COUNTS):
            v *= phase
            for j in row["layers"][k % len(row["layers"])]:
                a, b, s = gates[j]
                v = a[:, 0] * v + (b[:, 0] * v)[s]
    return records


def read(mounted=False):
    owners, panel, chart = geometry.charts(mounted)
    verified = protected.camera(mounted)
    assert verified["manifest"] == chart["manifest_sha256"]
    # The last edge of the alternative path touches the companion.
    _, _, x, y = verified["receipts"][0][-2]
    assert x[0] == REFERENCE
    layouts = []
    calibration = None
    for row, w in zip(chart["layouts"], panel["witnesses"], strict=True):
        assert row["keys"][9] == y[0] and REFERENCE not in row["keys"]
        trial = meter([row["keys"][i] for i in (7, 6, 8)])
        if calibration is not None:
            assert trial == calibration
        calibration = trial
        layouts.append(
            dict(
                owners=row["keys"],
                routes=routing(row),
                records=arrivals(row, owners, w, calibration),
            )
        )
    return dict(
        release=RELEASE,
        manifest_sha256=chart["manifest_sha256"],
        footprint_ids=chart["footprints"],
        reference_contacts=[x, y],
        meter=calibration,
        layouts=layouts,
    )


if __name__ == "__main__":
    cli(read, __file__)
