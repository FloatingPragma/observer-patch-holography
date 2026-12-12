"""Two endpoint allocations of the released one-quantum energy transfer."""

from pathlib import Path
import json
from math import factorial
import networkx as nx
import numpy as np
from scipy.stats import beta
from delay_pair import camera, field, need

HERE = Path(__file__).parent
N = 2**26
SEED = 1557806862
TESTS = ((143, 140, 13), (75, 72, 13), (75, 72, 24))
EPS = 0.01 / (2 * 2 * 8 * len(TESTS))


def interval(n):
    return [
        float(beta.ppf(EPS, n, N - n + 1)) if n else 0.0,
        float(beta.ppf(1 - EPS, n + 1, N - n)) if n < N else 1.0,
    ]


def bank(w, Z, c, D, rng):
    size = np.vdot(w, w).real
    a = Z @ w / np.sqrt(size)
    # All modes other than this one in the vacuum. The norm of each odd
    # number component on this mode follows from the coherent arms.
    p = [abs(c @ (a**n)) ** 2 / (factorial(n) * D) for n in range(1, 32, 2)]
    need(np.max(abs(a)) < 1 and sum(abs(c)) ** 2 / D < 200 and p[-1] < 1e-25, "Tail")
    single = sum(q / 4**i for i, q in enumerate(p))
    double = sum(p) - single
    s, d, _ = map(int, rng.multinomial(N, [single, double, 1 - single - double]))
    lo, hi = interval(s)
    low, high = interval(d)
    q = [size * max(0, lo - high), size * hi]
    need(q[0] <= size * p[0] <= q[1], "One-quantum interval")
    return dict(
        one_output=s,
        both_outputs=d,
        single=single,
        double=double,
        one_weighted=size * p[0],
        bounds=q,
    )


def run():
    chart, edges, faces, source, info, C, K, _, _ = camera()
    timed = json.loads((HERE / "timing.json").read_text())
    ids = sorted(nx.node_connected_component(nx.from_numpy_array(K), source))
    need(
        chart["manifest_sha256"] == timed["calibration"]["manifest_sha256"]
        and len(ids) == 103,
        "Aperture",
    )
    K = K[np.ix_(ids, ids)]
    k, V = np.linalg.eigh(K)
    nu = np.sqrt(k - k * k / 36)
    l = np.exp(-2j * np.arcsin(np.sqrt(k) / 6))
    z = 3 * V[ids.index(source)] * (nu - 1j * k / 6) / np.sqrt(36 * nu)
    times = timed["spacing"] * np.arange(timed["opportunities"])
    Z = z * l ** times[:, None]
    c = np.array(timed["coefficients"]) @ np.array([1, 1j])
    D = np.vdot(c, np.sinh(Z.conj() @ Z.T) @ c).real
    need(abs(1 / D - timed["single"]) < 1e-10, "Selection")
    rng = np.random.default_rng(SEED)
    reports = []
    for a, b, t in TESTS:
        i, j = ids.index(a), ids.index(b)
        (e,) = np.flatnonzero(C[:, a] * C[:, b])
        sign = int(K[i, j])
        need(sign == C[e, a] * C[e, b] and abs(sign) == 1, "Shared seam")
        graph = nx.from_numpy_array(K)
        graph.remove_edge(i, j)
        far = len(nx.node_connected_component(graph, j))
        need(far == (59 if a == 143 else 103), "Route")
        r = np.sqrt(9 / nu) * l**t
        x = (V[i] + sign * V[j]) * r * (1 + l) / 2
        magnetic = r * l * (k / 6 - 1j * nu)
        out = V[i] * magnetic
        into = -sign * V[j] * magnetic
        row = dict(faces=[a, b], stations=edges[e], comparison=t, far_size=far)
        for label, A, coeff, norm in [
            ("home", z[None, :], np.ones(1), np.sinh(np.vdot(z, z).real)),
            ("timed", Z, c, D),
        ]:
            entries = []
            for y in (out, into):
                plus, minus = [bank(x + sg * y, A, coeff, norm, rng) for sg in (1, -1)]
                bounds = [
                    (plus["bounds"][i] - minus["bounds"][1 - i]) / 6 for i in (0, 1)
                ]
                need(bounds[0] * bounds[1] > 0, "Unresolved sign")
                entries.append(
                    dict(
                        plus=plus,
                        minus=minus,
                        flow=(plus["one_weighted"] - minus["one_weighted"]) / 6,
                        bounds=bounds,
                    )
                )
            row[label] = entries
        reports.append(row)
    return dict(
        release=field.RELEASE,
        manifest=chart["manifest_sha256"],
        seed=SEED,
        trials=N,
        reports=reports,
    )


if __name__ == "__main__":
    import sys

    p = HERE / "flow.json"
    r = run()
    if "--write" in sys.argv:
        p.write_text(json.dumps(r, indent=2) + "\n")
    else:

        def check(a, b):
            if isinstance(a, dict):
                need(a.keys() == b.keys(), "Keys")
                for k in a:
                    check(a[k], b[k])
            elif isinstance(a, list):
                for x, y in zip(a, b, strict=True):
                    check(x, y)
            elif isinstance(a, float):
                need(abs(a - b) < 1e-10, "Rate")
            else:
                need(a == b, "Record")

        check(json.loads(json.dumps(r)), json.loads(p.read_text()))
    for row in r["reports"]:
        print(
            row["faces"],
            row["stations"],
            row["comparison"],
            [[x["bounds"] for x in row[label]] for label in ("home", "timed")],
        )
