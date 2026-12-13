"""Offline check of the registered sharp colour comparison. Python and NumPy."""

from hashlib import sha256
from itertools import combinations, product
import json
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent / "data"
MANIFEST = "af8af2c44fbe1e488c101cc5c00c36b556d5525c22e1cf24106615b139a4c7f3"
ORDER = (0, 16, 12)
COUNT = (0, 1, 2, 3, 4, 6, 16, 22, 37, 64, 1024)
SIGNS = np.array(list(product((1, -1), repeat=3)))
BASES = {
    "Z": np.eye(2),
    "X": np.array([[1, 1], [1, -1]]) / np.sqrt(2),
    "Y": np.array([[1, -1j], [1, 1j]]) / np.sqrt(2),
}
INDEX = [4, 2, 1]


def require(ok, why):
    if not ok:
        raise ValueError(why)


def same(a, b):
    np.testing.assert_allclose(a, b, rtol=0, atol=2e-11, equal_nan=False)


def source():
    raw = (ROOT / "manifest.json").read_bytes()
    require(sha256(raw).hexdigest() == MANIFEST, "manifest")
    info = json.loads(raw)
    file = ROOT / Path(info["journal"]).name
    digest = sha256(file.read_bytes()).hexdigest()
    require(digest == info["files"][info["journal"]]["sha256"], "archive")
    with np.load(file, allow_pickle=False) as z:
        rows, adj, reverse = (z[k] for k in ("primary_rows", "neighbors", "reverse"))
    ranks = np.ascontiguousarray(rows[:, 8:14]).view("<u2")
    peers = []
    for owner, row in enumerate(adj):
        links = {}
        for slot, peer in enumerate(row):
            j = int(reverse[owner, slot])
            require(adj[peer, j] == owner and reverse[peer, j] == slot, "reciprocity")
            enrolled = bool(
                int(rows[owner, 7]) & (1 << slot) and int(rows[peer, 7]) & (1 << j)
            )
            price = int(ranks[owner, slot])
            require(enrolled == bool(price) and price == ranks[peer, j], "enrollment")
            if enrolled:
                links[int(peer)] = price
        peers.append(links)
    require(peers[12] == {16: 6} and peers[16] == {12: 6, 0: 25}, "wrong contacts")
    contacts = sorted(([16, 12], [0, 16]), key=lambda e: peers[e[0]][e[1]])
    return dict(
        release=info["release"],
        level=1,
        seed=info["seed"],
        manifest_sha256=MANIFEST,
        archive_sha256=digest,
        enrolled=sum(map(len, peers)) // 2,
        central_gateways=list(peers[0]),
        home_loads_12_16_0=rows[[12, 16, 0], 0].tolist(),
        contacts=[dict(edge=e, priority=peers[e[0]][e[1]]) for e in contacts],
    )


def reconstruct(tables):
    require(set(tables) == {"ZZZ", "XXX", "XYY", "XXY"}, "settings")
    for p in tables.values():
        require(len(p) == 8 and min(p) >= 0, "probabilities")
        same(sum(p), 1)
    m = np.diag(np.array(tables["ZZZ"])[INDEX]).astype(complex)
    same(np.trace(m), 1)
    for i, j in combinations(range(3), 2):
        s = SIGNS[:, i] * SIGNS[:, j]
        v = (s @ tables["XXX"] - 1j * (s @ tables["XYY" if i == 0 else "XXY"])) / 2
        m[i, j], m[j, i] = v, v.conjugate()
    return m


def score(left, right):
    return (1 - np.trace(left @ right).real) / 2


def window_extrema(live, whole):
    minimum = live.min(axis=0)
    maximum = float(whole.max())
    require(min(minimum) > 0.17677669 and maximum == 0, "interference")
    return minimum, maximum


def replay(local, private):
    info = source()
    require(info == local["chart"] == private["source"], "chart")
    require(
        tuple(local["owners"]) == ORDER and private["owners"] == [0, 12, 16],
        "owner order",
    )
    require(
        private["links"] == [-1, -2] and private["outward_exterior"] == [3, 0, 0],
        "links",
    )
    require(local["answers"] == SIGNS.tolist() and local["tag"] == 2, "signs")
    identity = np.eye(3, dtype=complex)
    edges = [tuple(ORDER.index(h) for h in entry["edge"]) for entry in info["contacts"]]
    swaps = []
    for i, j in edges:
        v = identity[i] - identity[j]
        swaps.append(identity - np.outer(v, v))
    gates = [((1 - 1j) * identity + (1 + 1j) * s) / 2 for s in swaps]
    # One matrix per matched count. Columns are the three independent starts.
    live = [identity]
    whole = [identity]
    for n in range(1028):
        live.append(gates[n % 2] @ live[-1])
        whole.append(swaps[n % 2] @ whole[-1])
    scores = []
    for matrices in (live, whole):
        bounds = []
        for n in range(1028):
            i, j = edges[n % 2]
            bounds.append(
                np.maximum(*(abs(u[i] * u[j].conj()) for u in matrices[n : n + 2]))
            )
        scores.append(np.maximum(bounds[:-1], bounds[1:]))
    minimum, maximum = window_extrema(*scores)
    # Derive predicted sign frequencies from all four local product bases.
    expected = sorted(set(COUNT) | {n + 2 for n in COUNT})
    require([r["count"] for r in local["rows"]] == expected, "missing stop")
    full = {}
    for row in local["rows"]:
        n = row["count"]
        w = live[n][:, 0]
        for key, p in row["settings"].items():
            a, b, c = (BASES[k] for k in key)
            same(abs(np.kron(a, np.kron(b, c))[:, INDEX] @ w) ** 2, p)
        m = full[n] = reconstruct(row["settings"])
        same(m, np.outer(w, w.conj()))
        odd = [
            (m[i, i].real + m[j, j].real) / 2 - m[i, j].real
            for i, j in ((0, 1), (1, 2), (0, 2))
        ]
        same(odd, row["odd"])
        require(sum(odd[:2]) >= 1 / 3 - 2e-11, "spatial contrast")
        if n >= 2:
            copied = (
                live[n - 2] @ np.diag(abs(live[2][:, 0]) ** 2) @ live[n - 2].conj().T
            )
            same([score(copied, copied), row["marked_equal"]], [0.25, 0.25])
    require([r["count"] for r in local["comparison"]] == list(COUNT), "ages")
    for row in local["comparison"]:
        n = row["count"]
        same(
            [
                score(full[n], full[n]),
                score(full[n], full[n + 2]),
                row["equal"],
                row["apart"],
            ],
            [0, 0.25, 0, 0.25],
        )
    same([local["frozen_apart"], score(full[0], full[0])], [0, 0])
    uniform = np.ones(3) / np.sqrt(3)
    same(
        local["uniform_odd"],
        [abs(uniform[i] - uniform[j]) ** 2 / 2 for i, j in combinations(range(3), 2)],
    )
    require(
        [r["count"] for r in private["comparisons"]] == list(COUNT), "private stops"
    )
    for row in private["comparisons"]:
        v = live[row["count"]][:, 0]
        same(abs(v[[0, 2, 1]]) ** 2, row["position"])
        same(
            [abs(v[0] - v[1]) ** 2 / 2, sum(abs(v[:2]) ** 2) / 2], row["odd_and_marked"]
        )
        for j, k in enumerate(("Z", "X")):
            b = BASES[k]
            # Receiver blocks for the two answers, with and without a colour record.
            blocks = [a * np.eye(2) for a in v]
            intact = sum(abs(b @ r @ b.T) ** 2 for r in blocks)
            marked = sum(
                abs(b @ np.diag(proj) @ r @ b.T) ** 2
                for r in blocks
                for proj in np.eye(2)
            )
            same(intact, np.eye(2))
            same(marked, np.eye(2) if not j else np.ones((2, 2)) / 2)
            same(
                [np.trace(intact) / 2, np.trace(marked) / 2],
                [row["match_Z_X"][j], row["copy_Z_X"][j]],
            )
        same(row["blank_click"], 0)
    return dict(
        private_Z_X=[1, 1],
        copy_Z_X=[1, 0.5],
        contrast_floor="1/3",
        ages=[0, 0.25],
        marked_equal=0.25,
        three_stop_minima=np.round(minimum, 8).tolist(),
        whole_max=maximum,
        windows=1027,
        stored_stops=len(full),
    )


if __name__ == "__main__":
    print(
        json.dumps(
            replay(
                *(
                    json.loads((ROOT / f).read_bytes())
                    for f in ("local.json", "read.json")
                )
            ),
            sort_keys=True,
        )
    )
