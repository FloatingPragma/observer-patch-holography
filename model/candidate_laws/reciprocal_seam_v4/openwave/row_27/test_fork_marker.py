"""Registration, independent sparse word evolution, controls and probability ratios."""

from collections import defaultdict
import json
from itertools import combinations

from flint import ctx
import numpy as np
from scipy.sparse import csr_matrix, diags
from scipy.sparse.linalg import expm_multiply

from ... import dynamics
from ...cell import port_service
from . import aperture_delay as a
from . import fork_marker as f

n = f.pp.n
EDGES = ("CB", "CD", "DE", "GI", "DG", "GH", "BF", "BA")
FLUX = (-3, 0, 0, -1, 0, 2, -1, -1)


def names():
    return json.loads(n.OUT.read_bytes())["holders"]


def test_registration_and_directions():
    data = json.loads(n.reg.OUT.read_bytes())
    n.reg.verify(data)
    rows = {r["offset"]: r for r in data["records"]}
    holders = names()
    for ab, rank in zip(EDGES, [4, 5, 6, 9, 10, 11, 15, 26], strict=True):
        i, j = map(holders.get, ab)
        row = rows[i]
        k, slot = next(
            (k, s) for k, s in enumerate(row["slots"]) if s["neighbour"] == j
        )
        assert row["offers"] >> k & slot["other_offers"] >> slot["reply"] & 1
        assert slot["rank"] == rank == slot["reverse"]
        if ab in ("GH", "GI"):
            assert slot["port"] == (3 if ab == "GH" else 1)
    _, read = a.field()
    assert read(holders["H"])[8] == (a.V, True)
    p = np.asarray(port_service())[:, :3, :3]
    pilot = np.einsum("iab,jba->ij", p, p - p.conj()).real / 2
    np.testing.assert_allclose(
        pilot[[3, 1]] @ pilot[[3, 1]].T,
        [[1, -1 / np.sqrt(5)], [-1 / np.sqrt(5), 1]],
        atol=2e-13,
        rtol=0,
    )


def test_sparse_words_and_exchanged_origins():
    # One exceptional colour on H. Compare every amplitude at 11, without
    # the permutation tracing routine, for both choices of neutral tags.
    ids = names()
    with ctx.workprec(88):
        for j, state in enumerate(f.walks(), 1):
            for mark in (f.EMPTY, f.TAG):
                for k, first in [("H", 5), ("I", 6)]:
                    if j < first:
                        assert all(w[f.SITES.index(k)] != mark for w in state)
    terms = defaultdict(complex)
    for w, z in state.items():
        terms[w] += complex(z)
    for tag, blank in [(4, 0), (0, 4)]:

        def labels(w):
            return tuple(
                {f.EMPTY: blank, f.TAG: tag, f.LOWER: 5}.get(x, 1 + int(x == 0))
                for x in w
            )

        stock = dict(zip((ids[k] for k in f.SITES), labels(f.START), strict=True))
        tree = dynamics.Sector([(ids[x], ids[y]) for x, y in EDGES], stock, FLUX)
        assert [
            site for site, z in zip(tree.owners, tree.exterior, strict=True) if z
        ] == [a.H]
        assert sum(tree.exterior) == 3
        assert (
            tuple(tuple(EDGES[i] for i in segment) for segment in tree.layers)
            == f.LAYERS
        )
        ext = {
            tuple(w[tree.owners.index(ids[k])] for k in f.SITES): i
            for i, w in enumerate(tree.words)
        }
        answer = np.zeros(len(ext), complex)
        for w, z in terms.items():
            answer[ext[labels(w)]] += z
        u = np.zeros_like(answer)
        u[0] = 1
        index = np.arange(len(u))
        for j in range(11):
            live = tree.layers[j % 5]
            h = diags(tree.electric + len(live) * dynamics.RATE, format="csr")
            for i in live:
                h -= csr_matrix(
                    (np.full(len(u), dynamics.RATE), (index, tree.swaps[i])),
                    shape=h.shape,
                )
            u = expm_multiply(-1j * h, u)
        np.testing.assert_allclose(answer, u, rtol=0, atol=3e-14)


def test_held_ratio_and_unchanged_triples():
    data = f.report()
    assert data == json.loads(f.OUT.read_bytes())
    drive = np.asarray(data["fixed_local"]) / data["scale"]
    assert np.isclose(abs(drive).sum(), 1)
    for offset in (0, 3):
        for q in f.pp.S3:
            perm = list(range(6))
            perm[offset : offset + 3] = [x + offset for x in q]
            z = np.array(f.pp.moments(tuple(perm)), float)
            np.testing.assert_allclose(drive @ z[1:], 0, atol=1e-15)

    def rows(j):
        return {
            k: np.asarray(v) / data["scale"] for k, v in data["rows"][str(j)].items()
        }

    early = rows(6)
    for val in early.values():
        assert val[0] == val[5] and not np.any(val[6:])

    def exchange(price):
        k = np.hypot(np.pi / 4, price / 216)
        return (np.pi / 4 * np.sin(k) / k) ** 2

    h, i = exchange(5), exchange(-1)
    for origin in "DE":
        split = np.array([early[origin + x][5] for x in "HIG"])
        np.testing.assert_allclose(
            split / split.sum(), [h, (1 - h) * i, (1 - h) * (1 - i)], rtol=0, atol=1e-14
        )
    for x, y in combinations("HIG", 2):
        assert (
            abs(
                early["D" + x][5] * early["E" + y][5]
                - early["D" + y][5] * early["E" + x][5]
            )
            < 1e-15
        )
    late = rows(11)
    assert late["EI"][1] > 0 > late["EI"][6]
    assert abs(drive @ (late["EH"] + late["EI"])[6:]) < 2e-15
    assert np.asarray(data["control"])[3] / data["scale"] > 4.25e-5
    for key, d in [("Y1", np.array([1, 0, 0, 0])), ("control", drive)]:

        def ratios(sign):
            v = {k: w[5] + sign * (w[6:] @ d) / 16 for k, w in late.items()}
            # Independent factors for each origin and receiver may drift between arms.
            assert min(v.values()) > 0.033
            for k in v:
                v[k] *= (2 + sign * (k[0] == "D")) * (4 + sign * "HIG".index(k[1]))
            return np.log([v["E" + x] * v["DI"] / (v["EI"] * v["D" + x]) for x in "HG"])

        np.testing.assert_allclose(
            ratios(1) - ratios(-1),
            np.array(data[key][:2]) / data["scale"],
            atol=1e-13,
            rtol=0,
        )
