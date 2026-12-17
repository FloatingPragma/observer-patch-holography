"""Independent sign instruments, pulse programmes and hidden-route controls."""

from itertools import permutations

import numpy as np

from . import destinations, fringes, side_signs
from .test_motion import same, saved


def test_records_and_control_counts():
    r = fringes.run()
    same(r, saved("fringecheck"))
    assert r["word_census"] == [
        [1, 84660, 1176, []],
        [2, 49339, 47, []],
        [3, 28915, 2, [5854, 10782]],
        [4, 16922, 0, []],
    ]
    _, _, source, shots, _ = fringes.read()
    # Amplitudes without the common phase, in units of (1-i)/2.
    # Compute the probability of two specified local signs x,y in
    # quarters using their overlaps with both alternatives.
    for bank, (u, v) in enumerate(((1, 1j), (1j, 1), (1, 1))):
        for k, (a, b) in enumerate(((1, 1j), (1j, 1))):
            ans = [
                round(abs(a * x / u + b * y / v) ** 2 / 2)
                for x in (1, -1)
                for y in (1, -1)
            ]
            assert ans == source["probabilities_quarters"][bank][k]
            assert ans[0] + ans[1] == ans[0] + ans[2] == 2
    # Readout after one more local contact, recombined or marked.
    for name, (l, h) in zip(
        ("none", "first", "second", "both"),
        ((0, 0), (1, 0), (0, 1), (1, 1)),
        strict=True,
    ):
        assert source["receiver_quarters"][name] == [
            [(l + h) ** 2, (l - h) ** 2],
            [l + h, l + h],
        ]
    for row in shots["runs"]:
        for comp in row["checks"]:
            Q = np.array(comp["leaf_quarters"])
            assert np.array_equal(Q[:, :, 0] - Q[:, :, 1], 4 * np.eye(12, dtype=int))
            assert (Q[:, :, 2] == Q[:, :, 3]).all()
            assert (Q[:, :, 0] == 1).sum() == 24


def test_local_detection_from_raw_shots():
    _, _, rec, _, _ = fringes.read()
    local = rec["local"]
    lhs, rhs = local["sites"]
    # Use only local shot words, without the generated pair order.
    for k, r in enumerate(local["traces"]):
        signs = r["input"] ^ (side_signs.ALL if k else 0)
        for i, raw in r["examples"]:
            bits = np.frombuffer(bytes.fromhex(raw), dtype="<u8")
            q = bits[: len(lhs), None] ^ bits[None, len(lhs) :]
            pairs = np.argwhere(q == np.uint64(signs))
            assert [[lhs[a], rhs[b]] for a, b in pairs] == [r["identified"][i]]
            # A single flipped sign destroys an exact 64-shot match.
            assert not (q == np.uint64(signs ^ 1)).any()


def test_repetition_with_direct_port_matching():
    _, data, plan = destinations.read()
    raw = saved("beams")
    names = data["names"]
    ports, adj = data["ports"], data["adjacent"]
    # Build a dictionary from the two holders' own offers, independently
    # of the ordered direction arrays and of the paired chart computation.
    steps = {
        int(x): {
            int(p): int(names[k])
            for p, k in zip(ports[i], adj[i], strict=True)
            if k >= 0
        }
        for i, x in enumerate(names)
    }
    same_layer = [
        tuple(stops)
        for _, stops, _ in plan["reports"]
        if data["versions"][np.searchsorted(names, stops[0])] % 2 == 0
    ]
    # Both possible locations must stay distinct at every step.
    votes = []
    for pair in same_layer:
        i = np.searchsorted(names, pair[0])
        if data["ab"][i] @ [1, -1] > 0:
            pair = pair[::-1]
        count = np.zeros(4, dtype=int)
        for a, b in raw["instructions"]:
            x, y = pair
            for n, setting in enumerate([a, b] * 4):
                u, v = steps[x].get(setting[0]), steps[y].get(setting[1])
                if u is None or v is None or len({x, y, u, v}) < 4:
                    break
                x, y = u, v
                if n % 2:
                    count[n // 2] += 1
        votes.append(count)
    votes = np.stack(votes)
    assert votes.sum(axis=0).tolist() == [84660, 49339, 28915, 16922]
    assert (votes == 12).sum(axis=0).tolist() == [1176, 47, 2, 0]
    assert votes[votes[:, 2] == 12, 3].tolist() == [7, 8]


def test_range_alone_and_angular_moments():
    # The two-return range omits the common axial layer shift.
    legs = np.array([[1, 1], [1, -1], [0, 0]])
    codes = [(0, 0), (0, 1), (1, 0), (1, 1), (2, 2)]
    physical = []
    for u, v in permutations(codes, 2):
        a, b = legs[list(u)] - legs[list(v)]
        dsq = (a * a + b * b) @ [3, 1]
        if dsq == 8:
            assert a[0] == b[0]
            physical.append((a[0], (a[1] + b[1]) // 2, (b[1] - a[1]) // 2))
    A = np.asarray(physical)
    assert np.array_equal(A, fringes.VELOCITY)
    assert np.linalg.matrix_rank(A) == 3
    # Weight 5/36 on each of the four transverse axes and 2/36 on
    # each of the other eight directions. Reinsert the physical scale.
    w = np.where(A[:, 0] == 0, 5, 2)
    assert w.sum() == 36 and not (w @ A).any()
    assert np.array_equal((A.T * w) @ A, np.diag([16, 48, 48]))
    assert not np.array_equal(A.T @ A, np.diag([16 / 3, 16, 16]))
    row = saved("beams")["runs"][0]["checks"][0]
    for k in (2, 3):
        assert (A[0] - A[k]) ** 2 @ [3, 1, 1] == 8
    assert row["leaf_quarters"][0][2] == [1, 1, 1, 1]
    assert row["leaf_quarters"][0][3] == [0, 0, 0, 0]


def test_each_trial_traced_to_a_different_receiving_bridge():
    # Apply the return bookings as a permutation *to every site*, in
    # inverse order. This determines the preimages of both receiver slots.
    _, d, plan = destinations.read()
    _, _, rec, tests, _ = fringes.read()
    names = d["names"].tolist()
    ids = {u: i for i, u in enumerate(names)}
    for obj in tests["runs"]:
        for trial in obj["checks"]:
            for column, ref in enumerate(trial["settings"]):
                pre = list(names)

                def swap(a, b, pre=pre):
                    i, j = ids[a], ids[b]
                    assert i in d["adjacent"][j] and j in d["adjacent"][i]
                    pre[i], pre[j] = pre[j], pre[i]

                while ref:
                    ref, _, edges = plan["reports"][ref]
                    for a, b, _, _ in edges:
                        swap(a, b)
                for walk in reversed(rec["connections"][1]):
                    for b, a in zip(walk[:-1][::-1], walk[1:][::-1], strict=True):
                        swap(a, b)
                detector = [pre[ids[v]] for v in rec["receiver"]]
                for k, walk in enumerate(obj["paths"]):
                    source = walk[trial["stop"]]
                    a = int(source[0] == detector[0])
                    b = int(source[1] == detector[1])
                    assert trial["leaf_quarters"][k][column] == [
                        (a + b) ** 2,
                        (a - b) ** 2,
                        a + b,
                        a + b,
                    ]
