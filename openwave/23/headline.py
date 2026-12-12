"""Read the three archived OW-23 receipts. No producer or review code is loaded."""

from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
UNIT = 10**12
TOL = 2e-10  # numerical consistency, separate from the display precision


def load():
    pins = json.loads((HERE / "SOURCE_INPUTS.json").read_text())
    inputs = {}
    for path, source in pins["relocated"].items():
        data = (HERE / "data" / Path(path).name).read_bytes()
        assert sha256(data).hexdigest() == pins["sources_sha256"][source]
        inputs[Path(path).stem] = json.loads(data)
    primary = inputs["records"]
    raw_hash = sha256((HERE / "data/records.json").read_bytes()).hexdigest()
    assert primary["manifest_sha256"] == pins["manifest_sha256"]
    assert inputs["returns"]["source_sha256"] == raw_hash == inputs["elastic"]["initial_sha256"]
    assert all(x["divisions"] == UNIT for x in inputs.values())
    assert primary["wait"] == 11 and inputs["elastic"]["exterior_weight"] == UNIT // 4
    return inputs


def profiles(edges):
    # Diagonalize neighbour correlations, ordered from smooth to alternating.
    assert edges.shape == (105, 2)
    a = np.zeros((80, 80))
    u, v = edges.T
    a[u, v] = a[v, u] = 1
    assert a.sum() == 210 and not np.diag(a).any()
    root = np.sqrt(a.sum(axis=1))
    corr, basis = np.linalg.eigh(a / np.outer(root, root))
    assert abs(corr[-1] - 1) < 1e-12 and np.diff(corr).min() > .001
    phi = basis[:, :-1] / root[:, None]
    bins = np.searchsorted(np.cos(np.arange(3, 0, -1) * np.pi / 4), corr[:-1])
    groups = np.array([bins == j for j in range(3, -1, -1)]).T
    assert groups.sum(axis=0).tolist() == [12, 28, 25, 14]
    return phi, groups


def readings(rows, mean, total):
    """Check all three channels. Estimate absolute power only at resolved contrast."""
    assert sorted(x["outside_words"] for x in rows) == [list(s) for s in product(range(2), repeat=2)]
    ordinary = []
    for row in rows:
        for arm in ("coherent", "marked"):
            p = np.array(row[arm]["probabilities"]) / UNIT
            w = np.array(row[arm]["work_by_band"]) / UNIT
            assert p.shape == (2, 3) and w.shape == (2, 3, 4)
            assert min(p.min(), w.min()) >= 0
            assert np.max(abs(p.sum(axis=1) - 1)) < 2e-12
            assert np.max(abs(p[:, 1] - p[:, 2])) < 2e-12
            t = w.sum(axis=1)
            assert np.max(abs(t - total)) < 5e-12
            assert np.max(abs(w[:, 1] - w[:, 2])) < 2e-12
            z = 2 * p[:, 0] - 1
            d = 2 * w[:, 0] - t
            assert np.max(abs(d - np.outer(z, 2 * mean - total))) < 1e-11
            if arm == "marked":
                assert (z == 0).all() and np.max(abs(d)) < 3e-12
                continue
            assert z[0] > .586 and np.linalg.norm(z) > .94
            # Orthogonal projection with both measured quadratures.
            value = (t[0] + z @ d / (z @ z)) / 2
            assert np.max(abs((value - mean) / total)) < TOL
            ordinary.append(w[0, 0])
    return np.mean(ordinary, axis=0)


def replay(inputs):
    data = inputs["records"]
    edges = np.array(data["seams"])
    phi, groups = profiles(edges)
    grad = phi[edges[:, 0]] - phi[edges[:, 1]]
    assert [x["owners"] for x in data["targets"]] == [[1, 3], [10, 11], [25, 66]]
    assert [x["rank"] for x in data["targets"]] == [36, 32, 8]
    assert len(data["banks"]) == 2
    spare = sorted(set(range(80)).difference(*[s["owners"] for s in data["targets"]]))
    out = {}
    for kind in ("elastic", "returns"):
        trials = inputs[kind]["trials"]
        assert len(trials) == 24
        result = []
        for k, bank in enumerate(data["banks"]):
            refs = np.array((spare if k == 0 else spare[::-1])[:9]).reshape(3, 3)
            assert bank["compensators"] == refs.tolist()
            parts = []
            for i, (source, record) in enumerate(zip(data["targets"], bank["targets"], strict=True)):
                a, b = source["owners"]
                assert edges[source["seam"]].tolist() == [a, b]
                assert source["position"] == [UNIT // 2, UNIT // 2]
                responses = [record["untagged"], *record["sharp"]]
                for j in set(range(3)) - {i}:
                    u, l, r = [complex(*(2 * np.array(x["outside"][j]) / UNIT - 1)) for x in responses]
                    assert abs(r - l) > .065 and abs((u - l) / (r - l) - .5) < TOL
                E = np.array([x["signed"] for x in responses]) - record["removed"]["signed"]
                c = phi[refs[i]].mean(axis=0)
                m, l, r = -E @ grad / (3 * UNIT) + (c if kind == "elastic" else 0)
                x, y = phi[[a, b]] - (c if kind == "returns" else 0)
                assert np.max(abs(np.stack([m - (x+y)/2, l - x, r - y]))) < 1e-11
                G = ((x*x + y*y) / 2) @ groups
                S = m**2 @ groups
                I = ((l*l + r*r) / 2) @ groups
                assert min(G) > .01 and max(abs(I / G - 1)) < TOL
                assert max(abs(S / (((x+y)**2 / 4) @ groups) - 1)) < TOL
                assert max(abs(I - S - ((x-y)**2 / 4) @ groups)) < 1e-11
                subset = [v for v in trials if (v["bank"], v["receiver"]) == (k, i)]
                B = readings(subset, S, I)
                parts.append([S, I, G, B])
            S, I, G, B = np.sum(parts, axis=0)
            result.append({
                "power": (S / G).round(8).tolist(),
                "ordinary_blank": (B / I).round(8).tolist(),
                "inclusive": (I / G).round(8).tolist(),
                "loss_per_profile": ((I - S) / groups.sum(axis=0)).round(8).tolist(),
                "third_pair": (parts[2][0] / parts[2][2]).round(8).tolist(),
            })
        out[kind] = result
    for k in range(2):
        r = out["returns"][k]
        assert r["third_pair"][3] > r["third_pair"][2]
        assert r["power"][3] < .5 < r["power"][1]
        assert (r["power"][2] > .5) == (k == 0)
        assert r["loss_per_profile"] == out["elastic"][k]["loss_per_profile"]
        assert out["elastic"][k]["power"][1] > .5 > out["elastic"][k]["power"][2]
    # Algebraic return changes. No acquisition on these alternative circuits.
    a, b = np.array([t["owners"] for t in data["targets"]]).T
    x, y = (phi[t, None, :] - phi for t in (a, b))
    F = (((x+y)**2).sum(axis=0) @ groups) / (2 * ((x*x + y*y).sum(axis=0) @ groups))
    out["other_returns"] = [int((np.diff(F) > 0).any(axis=1).sum()), int((F.min(axis=1) >= .5).sum())]
    assert out["other_returns"] == [13, 68]
    return out


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O")
    print(json.dumps(replay(load()), indent=2))
