"""Relate the recorded angular displacements to the measured one-turn channel."""

import json
import re
from math import log, sqrt

import networkx as nx
import numpy as np

from . import pace_port as p
from . import pace_track as t

N = 2**27
COUNT = 10000
EPS = sqrt(2 * log(2 * COUNT / 0.001) / N) + 1e-10
LEAN = t.HERE.parents[4] / "Lean" / "Screen" / "PortFrameGram.lean"
BOOK = t.HERE / "pace_turns.json"


def generated():
    source, names, ports = p.wiring()
    route = p.private_frames(True)
    mouths, H = p.mouth_rays(ports)
    generators = p.charts.booked_generators()[:, :3, :3]
    panels = []
    for n, home in enumerate((6, 0)):
        rng = np.random.default_rng(2021235 + n)
        order = rng.permutation(12)
        F = route[home]
        plus = F @ generators[order] @ p.adj(F)
        rays = np.stack(
            [plus, F @ generators[np.array(p.charts._opposites())[order]] @ p.adj(F)],
            axis=1,
        )
        turns = F @ np.stack([p.charts.vertex(i)[:3, :3] for i in order]) @ p.adj(F)
        # Transport the selected end to the hub, then to this receiver.
        party = 1 - n
        angles = mouths[10 * party : 10 * (party + 1)]
        end = F @ p.adj(H)
        data = end @ angles @ p.adj(end)
        outcome = p.compare(rays[:, None], rays[None, :])
        incoming = p.compare(data[:, None], rays[None, :])

        def sample(x, rng=rng):
            # The signed filter also has a zero outcome. Toss a fair coin on zero.
            assert np.max(abs(x)) <= 1 + 1e-12
            return rng.binomial(N, ((1 + x) / 2).clip(0, 1)).tolist()

        def transitions(V, plus=plus):
            target = V[:, None] @ plus @ p.adj(V[:, None])
            return np.einsum("krij,tji->krt", target, plus).real

        def transported(V, rays=rays, data=data):
            y = V[:, None, None] @ data @ p.adj(V[:, None, None])
            return p.compare(y[:, :, None], rays[None, None, :]).mean(0)

        panels.append(
            {
                "receiver": names[home],
                "sends": [(i in p.A) == (home in p.A) for i, _ in p.EDGES],
                "one_pass": sample(2 * transitions(turns) - 1),
                "double_pass": sample(2 * transitions(turns @ turns) - 1),
                "pairs": sample(outcome),
                "contacts": sample(incoming),
                "one_mean": sample(transported(turns)),
                "double_mean": sample(transported(turns @ turns)),
            }
        )
    return {
        "source": source,
        "scope": "Simulated terminal filter counts after a booked turn about each private direction, and after two about the same direction. The last two settings independently randomize the turning direction uniformly.",
        "trials": N,
        "panels": panels,
    }


def incidence():
    # Compare the inferred graph with the pinned finite theorem input.
    rows = re.findall(
        r"^  \| (\d+) => \[([\d, ]+)\]", LEAN.read_text(), flags=re.MULTILINE
    )
    G = nx.Graph()
    assert len(rows) == 12
    for i, r in rows:
        G.add_edges_from((int(i), int(j)) for j in r.split(","))
    return G


def convert(q):
    raw = np.asarray(q)
    if not np.issubdtype(raw.dtype, np.integer) or raw.min() < 0 or raw.max() > N:
        raise ValueError("Invalid local counts")
    return 2 * raw / N - 1


def graph(record):
    # This inference sees pass/fail counts only, no signed inner products.
    score = convert(record)
    yes = score > 0.6
    if not (np.all(yes.sum(2) == 1) and np.all(yes.sum(1) == 1)):
        raise ValueError("Ambiguous turned ray")
    sums = yes.sum(0)
    if (
        np.any(sums % 2)
        or np.any(sums > 2)
        or np.any(sums != sums.T)
        or np.any(np.diag(sums) != 2)
    ):
        raise ValueError("Turn table is not reciprocal")
    A = sums // 2 - np.eye(12, dtype=int)
    return A


def infer(panel):
    A = graph(panel["one_pass"])
    B = graph(panel["double_pass"])
    mapping = next(
        nx.isomorphism.GraphMatcher(
            nx.from_numpy_array(A), incidence()
        ).isomorphisms_iter()
    )
    if np.any(A * B):
        raise ValueError("One and two turns have common neighbours")
    J = 1 - np.eye(12, dtype=int) - A - B
    if not np.all(J.sum(0) == 1) or not np.array_equal(J @ J, np.eye(12)):
        raise ValueError("No unique companion")
    G = np.eye(12) - J + (A - B) / sqrt(5)
    other = np.eye(12) - J - (A - B) / sqrt(5)
    np.testing.assert_allclose(G @ G, 4 * G, atol=1e-13)
    np.testing.assert_allclose(A @ G, sqrt(5) * G, atol=1e-13)
    pairs = convert(panel["pairs"])
    if np.max(abs(pairs - G)) >= EPS:
        raise ValueError("Wrong signed band")
    raw = convert(panel["contacts"])
    links = raw.argmax(1)
    if np.max(abs(raw - G[links])) >= EPS:
        raise ValueError("No matching arm")
    flip = 2 * np.asarray(panel["sends"], int) - 1
    disp = G[links] * flip[:, None] / 2
    one = (1 + sqrt(5)) / 6
    two = (1 - sqrt(5)) / 6
    errors = [
        float(np.max(abs(convert(panel[key]) - k * G[links])))
        for key, k in (("one_mean", one), ("double_mean", two))
    ]
    if max(errors) >= EPS:
        raise ValueError("Turn response differs from the forecast")
    pos = p.paths() @ disp
    if np.linalg.norm(pos[9] - pos[7] - disp[9]) > 1e-10:
        raise ValueError("Cycle does not close")
    faster = p.paths() @ (other[links] * flip[:, None] / 2)

    def distances(X):
        return np.linalg.norm(X[:, None] - X[None, :], axis=-1) ** 2

    return {
        "receiver": panel["receiver"],
        "private_to_lean": [int(mapping[i]) for i in range(12)],
        "adjacency": A.tolist(),
        "arms": links.tolist(),
        "squared_ranges": distances(pos).tolist(),
        "conjugate_ranges": distances(faster).tolist(),
        "max_pair_error": float(np.max(abs(pairs - G))),
        "max_contact_error": float(np.max(abs(raw - G[links]))),
        "max_one_and_two_errors": errors,
        "positions": pos.tolist(),
    }


def run():
    data = json.loads(BOOK.read_bytes())
    assert data["trials"] == N
    assert (
        sum(
            np.size(a[k])
            for a in data["panels"]
            for k in (
                "one_pass",
                "double_pass",
                "pairs",
                "contacts",
                "one_mean",
                "double_mean",
            )
        )
        <= COUNT
    )
    reports = [infer(pan) for pan in data["panels"]]
    reference = t.load("pace_frame")
    assert reference["source"] == data["source"]
    for r, g in zip(reports, reference["panels"], strict=True):
        assert r["receiver"] == g["home"]
        X = np.asarray(g["positions"])
        Y = np.asarray(r["positions"])[:7]
        d = np.linalg.norm(X[:, None] - X[None, :], axis=-1) ** 2
        r["max_seven_error"] = float(
            np.max(abs(d - np.array(r["squared_ranges"])[:7, :7]))
        )
        r["held_13"] = [
            float(d[0, 2]),
            r["squared_ranges"][0][2],
            r["conjugate_ranges"][0][2],
        ]
        assert r["max_seven_error"] < 0.0001
        assert np.max(abs(Y @ np.asarray(r["adjacency"]) - sqrt(5) * Y)) < 1e-12
    np.testing.assert_allclose(
        reports[0]["squared_ranges"], reports[1]["squared_ranges"], rtol=0, atol=1e-12
    )
    return {
        "source": data["source"],
        "inputs_sha256": t.digest(BOOK),
        "scope": "Booked turn and two-turn responses. The incidence and signed scores are compared independently. The instrument does not identify an unbooked relaxation rate.",
        "simultaneous_radius": EPS,
        "panels": reports,
    }


if __name__ == "__main__":
    import sys

    print(
        json.dumps(
            generated() if "--sample" in sys.argv else run(), indent=1, allow_nan=False
        )
    )
