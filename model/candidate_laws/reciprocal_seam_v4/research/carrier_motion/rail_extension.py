"""Two longer pulse predictions and a bounded replay on five complete layers of the Q registration."""

import argparse
import json
from hashlib import sha256

import numpy as np
import sympy as sy

from .rail_caps import ACTIVE, HERE, Cut, collect, decode, digest, encode, qa, qr, read
from .rail_collar import rail_flux, rail_glue
from .rail_layers import X, positive, powers

OLD = ("rail_caps.json", "rail_layers.json", "rail_ninth.json")
DART_LIMIT = 2200


def prior():
    cap = read("rail_caps")
    full = [decode(z) for z in cap["responses"]] + [
        decode(read("rail_layers")["eighth_direct"]),
        decode(read("rail_ninth")["ninth_direct"]),
    ]
    return cap, full


def forecast():
    """Use nine pulse matrices only and X between one third and one."""
    return next_two(*prior())


def next_two(cap, full):
    idx = list(ACTIVE)
    P = decode(cap["static_projection"])
    m = powers([M[idx, idx] for M in full])
    order = len(m)
    prediction = {}
    for n in (order + 1, order + 2):
        # Keep only the determined degrees in the scaled Chebyshev basis.
        residual = sy.Poly(sy.chebyshevu(n - 1, X), X)
        width = 0
        tail = []
        for s in range(n - 1, order - 1, -1):
            p = sy.Poly(sy.chebyshevt(s, 3 * X - 2), X)
            c = residual.nth(s) / p.LC()
            residual -= p.mul_ground(c) if c.is_Integer else sy.Poly(c * p.as_expr(), X)
            width += abs(c)
            tail.append(str(c))
        assert residual.degree() < order
        centre = (
            P.T * sum((residual.nth(i) * x for i, x in enumerate(m)), sy.zeros(9)) * P
        )
        radius = full[1] * width
        prediction[str(n)] = {
            "centre": encode(centre),
            "width_per_first": str(width),
            "tail": tail,
            "max_radius": str(max(radius.diagonal())),
            "signs_fixed": sum(
                int(bool(centre[i, j] ** 2 > radius[i, i] * radius[j, j]))
                for i in range(14)
                for j in range(14)
            ),
        }
    return prediction, sha256(
        json.dumps(prediction, sort_keys=True, separators=(",", ":")).encode()
    ).hexdigest()


LOCK = "043ef54d3c10cf28f1b57f8914ada12678e84508a3bfa55c88d10cc3883b3074"


def archive():
    from .opening import slice

    source, _, _, cached, _ = rail_glue.inputs(True)
    folder = slice.BASE / source["run"]
    manifest = folder / "manifest.json"
    assert digest(manifest) == source["manifest_sha256"]
    data = json.loads(manifest.read_bytes())
    prior_hash = read("strand_chart")["hashes"]
    n = data["owners"]

    def table(key, dtype, m=0):
        key = "material/" + key
        path = folder / key
        info = data["files"][source["run"] + "/" + key]
        assert (
            info["sha256"] == prior_hash[key] and path.stat().st_size == info["bytes"]
        )
        return np.memmap(path, dtype, mode="r", shape=(n, m) if m else (n,))

    keys = table("keys.u64", "<u8")
    rows = table("rows.u8", "u1", 48)
    near = table("neighbors.u32", "<u4", 3)
    back = table("reverse.u8", "u1", 3)

    class Reader(dict):
        def __missing__(self, key):
            if len(self) >= DART_LIMIT:
                raise ValueError("exceeded the bounded comparison")
            j = int(np.searchsorted(keys, key))
            assert keys[j] == key
            values = []
            for slot in range(3):
                i = int(near[j, slot])
                k = int(back[j, slot])
                assert i < n and k < 3 and near[i, k] == j and back[i, k] == slot
                sign = 1 if int(rows[j, 7]) >> slot & int(rows[i, 7]) >> k & 1 else -1
                values.append(sign * int(keys[i]))
            if key in cached:
                assert cached[key] == values
            self[key] = values
            return values

    return Reader()


def region(cap, index):
    g = rail_flux.Chart(index)
    edges = list(map(tuple, cap["ordered_edges"]))
    for d in edges:
        g.face(*d)
        g.face(*d[::-1])
    sizes = [len(g.area)]
    for _ in range(5):
        for i in range(len(g.area)):
            for a, b in g.boundary[i]:
                g.face(b, a)
        sizes.append(len(g.area))
    assert sizes[:5] == read("rail_ninth")["face_counts"]
    return g, edges, sizes


def direct(g, edges, steps=11):
    # All columns and both signs of the pulse. One sharp background on the same registration.
    _, h, s, ids = qr.apparatus()
    start = qr.sharp(h, s, ids[0], False)
    c = Cut()
    out = [sy.zeros(14) for _ in range(steps + 1)]
    for i, d in enumerate(edges):
        a, b = [collect(c, g, start, t, d, steps) for t in (-1, 1)]
        for n in range(1, steps + 1):
            for j, e in enumerate(edges):
                out[n][i, j] = (a[n][0][e] - b[n][0][e]) / (2 * qa.PHASE)
    return out


def make(mount=False):
    cap, previous = prior()
    predictions, lock = forecast()
    assert lock == LOCK
    index = (
        archive()
        if mount
        else {i: r for i, *r in read("rail_extension")["registration"]}
    )
    g, edges, sizes = region(cap, index)
    assert len(index) <= DART_LIMIT
    observed = direct(g, edges)
    assert observed[:10] == previous
    result = {}
    ix = list(ACTIVE)
    P = decode(cap["static_projection"])
    for n in [10, 11]:
        data = predictions[str(n)]
        Z = observed[n]
        assert Z == P.T * Z[ix, ix] * P and Z == Z.T
        M = decode(data["centre"])
        width = sy.Rational(data["width_per_first"])
        V = previous[1] * width
        for sign in [-1, 1]:
            positive((V + sign * (Z - M))[ix, ix])
        assert all(bool(a * b > 0) for a, b in zip(Z, M, strict=True))
        result[str(n)] = {
            "table": encode(Z),
            "max_error": str(max(map(abs, Z - M))),
            "max_radius": data["max_radius"],
            "fixed_signs": data["signs_fixed"],
        }
    return {
        "scope": "2a. Same nine active launches and fourteen receivers. Sharp AD closure then opposite calibrated pulses. Two withheld field visits at exact resolution.",
        "source": cap["source"],
        "inputs": {f: digest(HERE / f) for f in OLD},
        "forecast_digest": lock,
        "returns": result,
        "face_counts": sizes,
        "registration": [[i, *index[i]] for i in sorted(index)],
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify-mount", action="store_true")
    print(json.dumps(make(parser.parse_args().verify_mount), indent=2))
