"""Joint three-tag and central transfer experiment, retaining every v5 primary tape."""

import json
from itertools import pairwise, permutations
from math import pi
from pathlib import Path

import networkx as nx
import numpy as np

from ... import dynamics as v
from ...research.holography.receivers import glue, stream
from ..world.frames import admit

OUT = Path(__file__).with_suffix(".json")
PARK, *PATH = [
    1597150000 + j
    for j in (1107, 1106, 785, 796, 790, 1113, 1118, 1119, 1117, 1114, 1115)
]
ORDER = [sorted(PATH).index(h) for h in PATH]
RATE = pi / 4


def panel():
    run = stream.read_verified("manifest.json", stream.PIN, stream.ROOT)
    name = "catalogue/central.json"
    sha = run["files"][stream.SLICE + "/" + name]["sha256"]
    enrolled = {
        tuple(sorted(e["owners"])): e["depth"]
        for e in stream.read_verified(name, sha, stream.ROOT)
        if e["kind"] != "abstain"
    }
    stops = json.loads((stream.HERE / "central.json").read_text())
    assert stops["manifest_sha256"] == stream.PIN and stops["central_sha256"] == sha
    external = [PARK, *PATH]
    observed = {row["key"]: (row["versions"], point) for row, point in stops["report"]}
    versions, points = map(np.array, zip(*(observed[x] for x in external), strict=True))
    np.testing.assert_array_equal(versions, admit(external))
    np.testing.assert_array_equal(
        abs(points[:, None, :] - glue.ORIGINS).max(axis=2), versions
    )
    depths = [enrolled[tuple(sorted((i, j)))] for i, j in pairwise(external)]
    assert PATH[5] == stream.PANEL[0]
    # Separate shortest-path pilots use all the mutual contacts, including chords.
    visits = dict(
        nx.single_source_shortest_path_length(nx.Graph(list(enrolled)), PATH[5])
    )
    assert len(visits) == 15
    counts = [visits[h] for h in external]
    np.testing.assert_array_equal(counts, versions[:, 0])
    return {
        "release": run["release"],
        "job": run["job"],
        "seed": run["seed"],
        "shot": run["shot"],
        "manifest_sha256": stream.PIN,
        "central_sha256": sha,
        "joined_sha256": stops["joined_sha256"],
        "parked": PARK,
        "mobile": PATH,
        "depths": depths,
        "minimum_contacts": counts,
        "versions": versions.tolist(),
        "points": points.tolist(),
    }


def radii(points, axis):
    """Return quotient radii after recovering all seven counts from each local chart."""
    s = np.asarray(axis)
    y = np.asarray(points)[:, None, :] - glue.ORIGINS
    a = abs(y).max(axis=2)
    v = y - y[:, :, :1] * s / s[0]
    low = ((-a[:, :, None] - v) / s).max(axis=2)
    high = ((a[:, :, None] - v) / s).min(axis=2)
    t = np.where(np.arange(7) < 4, high, low)
    np.testing.assert_allclose(v + t[:, :, None] * s, y, atol=2e-12)
    x = np.asarray(points)
    return (abs(x[:, :, None] * s - x[:, None, :] * s[:, None]) / (s + s[:, None])).max(
        axis=(1, 2)
    )


def colour():
    """Restriction of five adjacent colour transpositions to the determinant orbit."""
    basis = sorted(set(permutations((1, 1, 2, 2, 3, 3))))

    def det(a, b, c):
        return (b - a) * (c - a) * (c - b) / 2

    d = np.array([det(*x[:3]) * det(*x[3:]) / 6 for x in basis])
    perms = np.array(
        [
            [basis.index(x[:i] + x[i : i + 2][::-1] + x[i + 2 :]) for x in basis]
            for i in range(5)
        ]
    )
    columns = [d]
    for u in columns:
        for p in perms:
            c = u[p]
            for vector in columns:
                c -= (c @ vector) * vector
            if (norm := np.linalg.norm(c)) > 1e-10:
                columns.append(c / norm)
    q = np.column_stack(columns)
    s = q.T @ q[perms]
    assert q.shape == (90, 5)
    np.testing.assert_allclose(q @ s, q[perms], atol=2e-14)
    tag = np.eye(5)
    for k in (0, 2, 4):
        tag = tag @ (np.eye(5) + s[k]) / 2
    paired = q[[x[::2] == x[1::2] for x in basis]]
    np.testing.assert_allclose(paired.T @ paired, tag / 3, atol=2e-14)
    return s, paired


def stock(arm, minority):
    pairing = {"N": (4, 5), "P": (5, 4)}
    rare, common = pairing[arm]
    word = np.ones(10, int)
    word[5] = 0
    word[[1, 4, 8]] = common
    word[(1, 4, 8)[minority]] = rare
    return rare, word


def triples(word):
    """All three consecutive triples in occupied order have two positives."""
    occupied = word[word != 0].reshape(-1, 3, 3)
    return ((occupied == 1).sum(axis=-1) == 2).all(axis=-1)


def identities(w):
    """The unordered stocks in each of three triples. The triples stay in order."""
    return np.sort(w[w != 0].reshape(3, 3), axis=1)


class Trial:
    def __init__(self, arm, depths):
        links = sorted(range(9), key=lambda i: depths[1 + i])
        self.edges = [(ORDER[i], ORDER[i + 1]) for i in links]
        self.seam = links.index(4)
        self.swaps, self.paired = colour()
        coins = []
        for minority in range(3):
            park, word = stock(arm, minority)
            self.park = v.Q[park]
            flux = self.park + np.cumsum([v.Q[j] for j in word])
            assert flux[-1] == 0
            labels = tuple(word[np.argsort(ORDER)])
            if not minority:
                s = v.Sector(self.edges, dict(enumerate(labels)), flux[links])
                self.sector = s
                lookup = {w: i for i, w in enumerate(s.words)}
            terms = v.primary(labels, self.edges, flux[links])
            assert len({tape for _, _, tape in terms}) == len(terms)
            for (w, f, _), amp in terms.items():
                i = lookup[w]
                assert s.fluxes[i] == f
                coins.append((i, amp / np.sqrt(3)))
        self.initial = np.zeros((len(s.words), len(coins), 5), complex)
        for k, (i, a) in enumerate(coins):
            self.initial[i, k, 0] = a
        self.w = np.array(s.words)[:, ORDER]
        self.tags = triples(self.w)
        self.q = np.array(v.Q)[self.w]
        f = np.array(s.fluxes)
        self.cuts = np.diff(
            f[:, np.argsort(links)], axis=1, prepend=self.park, append=0
        )
        np.testing.assert_array_equal(self.cuts, self.q)
        self.field = (self.park**2 + (f * f).sum(axis=1)) / 18
        self.gates = []
        for k, i in enumerate(links):
            p = s.swaps[k]
            d = (f[p, k] ** 2 - f[:, k] ** 2) / 216
            w = np.hypot(RATE, d)
            angle = np.exp(-1j * (RATE + (f[p, k] ** 2 + f[:, k] ** 2) / 216))
            stay = angle * (np.cos(w) + 1j * d * np.sin(w) / w)
            hop = angle * 1j * RATE * np.sin(w) / w
            both = (self.w[:, i : i + 2] == 1).all(axis=1)
            rank = (self.w[:, :i] == 1).sum(axis=1)
            self.gates.append((stay, hop, [both & (rank == r) for r in range(5)]))
        self.idle = np.exp(-1j * f**2 / 108)
        self.survival = {}

    def swap(self, x, k):
        z = x[self.sector.swaps[k]]
        for m, s in zip(self.gates[k][2], self.swaps, strict=True):
            z[m] = x[m] @ s
        return z

    def step(self, x, t, cut=False):
        active = self.sector.layers[t % 4]
        for k, (stay, hop, _) in enumerate(self.gates):
            if k in active and not (cut and k == self.seam):
                x = stay[:, None, None] * x + hop[:, None, None] * self.swap(x, k)
            else:
                x = self.idle[:, k, None, None] * x
        return x

    def marks(self, x):
        return (abs(x @ self.paired.T) ** 2).sum(axis=(1, 2)) * self.tags

    def read(self, x, r):
        prob = (abs(x) ** 2).sum(axis=(1, 2))
        assert abs(prob.sum() - 1) < 1e-11
        field = float(prob @ self.field)
        odd = [
            float((1 - np.vdot(x, self.swap(x, k)).real) / 2)
            for k in self.sector.layers[0]
        ]
        tagged = self.marks(x)
        out = {
            "field": field,
            "odd_A": odd,
            "total_A": field + 12 * RATE * sum(odd),
            "all_shell_thirds": np.bincount(r, weights=prob @ self.q).tolist(),
            "tag": float(tagged.sum()),
        }
        if tagged.sum() < 1e-14:
            return out
        out["tagged_site_thirds"] = (tagged @ self.q / tagged.sum()).tolist()
        for i in (5, 4):
            start = self.w[:, i] == 0
            mass = float(tagged @ start)
            hop = abs(self.gates[self.seam][1]) ** 2
            move = tagged * start * hop
            retained = same = 0.0
            for j in np.flatnonzero(move):
                if j not in self.survival:
                    self.survival[j] = self.keep(j)
                again, original = self.survival[j]
                retained += move[j] * again
                same += move[j] * original
            out[f"hole_at_{i}"] = {
                "tag": mass,
                "cross_and_tag": float(move.sum()),
                "cross_and_end_tag": float(retained),
                "cross_and_end_same": float(same),
                "same_price_layout": float(
                    tagged @ (start & (self.w[:, 1] > 1) & (self.w[:, 8] > 1))
                ),
            }
        return out

    def keep(self, j):
        """Starting after a sharp tag. Force the central transfer. Count terminal tags."""
        w = self.w[j].copy()
        w[w == 1] = [1, 1, 2, 2, 3, 3]
        original = identities(w)
        paths = [(w, j, 1.0)]
        # Each link is used once. The final word fixes every label current on the tree.
        for active in self.sector.layers:
            for k in active:
                i = ORDER.index(self.edges[k][0])
                more = []
                for a, j0, p in paths:
                    if a[i] == a[i + 1]:
                        more.append((a, j0, p))
                        continue
                    transfer = 1.0 if k == self.seam else abs(self.gates[k][1][j0]) ** 2
                    if transfer < 1:
                        more.append((a, j0, p * (1 - transfer)))
                    b = a.copy()
                    b[i : i + 2] = a[i : i + 2][::-1]
                    more.append((b, self.sector.swaps[k, j0], p * transfer))
                paths = more
        assert len({tuple(w) for w, _, _ in paths}) == len(paths)
        end = [(identities(w), p) for w, j0, p in paths if self.tags[j0]]
        return (
            sum(p for a, p in end if np.all(a[:, 0] == a[:, 1])),
            sum(p for a, p in end if np.array_equal(a, original)),
        )


def report():
    p = panel()
    r = np.array(p["versions"])[1:, 0]
    p["standard_radii"] = radii(p["points"], [1, 1, 1, 1]).tolist()
    p["other_radii"] = radii(p["points"], [30, 30, 10, 11]).tolist()
    visits = np.array(p["minimum_contacts"])[1:]
    tilted = np.array(p["other_radii"])[1:] <= 0.1
    arms = {}
    for arm in ("N", "P"):
        trial = Trial(arm, p["depths"])
        x = trial.initial
        rows = {}
        profiles = {}
        for t in range(17):
            weights = trial.marks(x)
            if t < 6:
                assert weights.sum() < 1e-26
            else:
                site = weights @ trial.cuts / weights.sum()
                profiles[str(t)] = [
                    float(weights.sum()),
                    *np.bincount(visits, weights=site).tolist(),
                    float(site[tilted].sum()),
                ]
            if t % 4 == 0:
                rows[str(t)] = trial.read(x, r)
            if t == 8:
                # Counterfactual replacement of each seven-way recorded placement
                # by one coherent preparation with the same sharp probabilities.
                alt = x.reshape(len(x), 3, 7, 5).sum(axis=2)
                coherent = float((abs(alt[trial.tags] @ trial.paired.T) ** 2).sum())
            if t < 16:
                x = trial.step(x, t)
        cut = trial.initial
        for t in range(16):
            cut = trial.step(cut, t, cut=True)
        arms[arm] = {
            "tape_columns": x.shape[1],
            "stops": rows,
            "tagged_profiles": profiles,
            "cut_tag_at_16": trial.read(cut, r)["tag"],
            "coherent_control_tag_at_8": coherent,
        }
    return {"panel": p, "arms": arms}


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
