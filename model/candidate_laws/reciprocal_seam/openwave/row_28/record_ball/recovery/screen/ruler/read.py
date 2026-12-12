"""Test the shape of a local optical ruler before assigning it a scale."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import isqrt
from pathlib import Path
from sympy import Matrix, diag

from .....light_area.collective import measure, single
from . import sky

HERE = Path(__file__).resolve().parent
OUT = 10**9


def transfer(data):
    _, cols, n, depth, _, _, graph, _, _ = data
    path, held, d = single.pilot.book(graph, single.SOURCE)
    assert [i for i, h in enumerate(depth) if h <= 1] == list(range(8))
    signs = single.pilot.signs(cols)
    movie = [d, *single.pilot.direct(cols, n, d, 2)]
    assert all(len(signs[e]) == 2 for f in movie[:-1] for e in f)
    k, info = single.decoder(cols[:8], movie)
    assert len(k) == 8 and all(k[i] * n[i] == Q(2, 3) for i in k)
    changed = list(n)
    changed[7] *= 2
    wrong = [d, *single.pilot.direct(cols, changed, d, 2)]
    bad, _ = single.decoder(cols[:8], wrong)
    assert wrong[:2] == movie[:2] and bad[7] * 2 == k[7]
    e = min(e for e in cols[7] if wrong[2].get(e, 0) != movie[2].get(e, 0))

    def line(film):
        return [str(f.get(e, 0)) for f in film]

    return dict(
        path=path,
        held=held,
        detector=info["detector"],
        anchor=info["first_read"],
        smallest_first=info["smallest_first"],
        corners=n[:8],
        coefficients=[str(k[i]) for i in range(8)],
        changed_edge=e,
        actual=line(movie),
        double_7=line(wrong),
    )


def exact(mats):
    D, m, W, R, B = mats
    # Lower certificate through complete face displacements.
    R = Matrix(R[:, :8].toarray())
    assert R.rank() == 7
    A = R[:, 1:]
    B = Matrix(B)
    C = B.T * A * (A.T * A).inv() * A.T * B / D.shape[0]
    # Upper certificate through all locally conserved edge currents.
    D, W = Matrix(D.toarray()), Matrix(W)
    U = diag(*map(int, m))
    X = W - U.inv() * D.T * (D * U.inv() * D.T).inv() * D * W
    assert D * X == Matrix.zeros(D.rows, 2)
    assert C == X.T * U * X / D.rows
    return [str(C[i, j]) for i, j in [(0, 0), (0, 1), (1, 1)]]


def eigenbounds(triple):
    a, b, c = map(Q, triple)
    tr = 2 * (a - b + c) / 3
    det = (a * c - b * b) / 3
    assert tr > 0 and det > 0
    disc = tr * tr - 4 * det
    res = 10**30
    root = isqrt(int(disc * res**2))
    x, y = Q(root, res), Q(root + 1, res)
    assert x * x <= disc < y * y
    return [(tr - y) / 2, (tr + x) / 2], [(tr - x) / 2, (tr + y) / 2]


def envelope(w):
    # Monotonicity of both ordered generalized eigenvalues under
    # congruence by H^(-1/2), followed by outward elementary bounds.
    lo, _ = eigenbounds(w["lower"])
    _, hi = eigenbounds(w["upper"])
    assert lo[0] > 0
    lower_squared = max(Q(1), lo[1] / hi[0])
    r = hi[1] / lo[0]
    assert lower_squared <= r
    lower = isqrt(int(lower_squared * OUT**2))
    upper = isqrt(int(r * OUT**2)) + 1
    return [lower, upper]


def gap(a, b):
    """Required maximum directional mismatch allowing an arbitrary scale."""
    x, y = (a, b) if a[0] > b[0] else (b, a)
    if x[0] <= y[1]:
        return 0
    return int(10**6 * Q(x[0] - y[1], x[0] + y[1]))


def audit(root=None):
    data = single.pilot.geometry(root)
    source, cols, _, depth, _, rows, g, parts, owners = data
    anchor = transfer(data)
    order = measure.frame(rows, g)
    evidence = single.pilot.HERE / "record.json"
    stored = json.loads(evidence.read_bytes())
    prior = json.loads((sky.screen.HERE / "record.json").read_bytes())
    assert source["manifests_sha256"] == stored["manifests"] == prior["manifests"]
    assert source["ports_sha256"] == stored["ports_sha256"] == prior["ports"]
    assert prior["sites"][1] == single.pilot.HOME
    shapes = sky.chart()
    trials = []
    for radius, w in enumerate(stored["windows"], 1):
        keep = [u for u in owners if all(depth[j] <= radius for j in parts[u].values())]
        estimates = measure.slots(rows, keep, order, parts, cols)
        fresh, _ = measure.certificates(estimates, Q(anchor["anchor"]) * -1)
        assert fresh == w
        if radius == 1:
            exact_C = exact(estimates)
            smallest = keep
            assert envelope(dict(lower=exact_C, upper=exact_C)) == envelope(fresh)
        rho = envelope(fresh)
        delta = {name: gap(rho, v["aspect"]) for name, v in shapes.items()}
        assert min(delta.values()) > 6000
        trials.append(
            dict(
                depth=radius,
                owners=len(keep),
                area=w["area_billionths"],
                aspect=rho,
                required_error_ppm=delta,
            )
        )
    assert len(trials) == 12
    return dict(
        release=source["release"],
        manifests=stored["manifests"],
        ports=stored["ports_sha256"],
        collective_sha256=sha256(evidence.read_bytes()).hexdigest(),
        scale=OUT,
        first_window=smallest,
        pulse=anchor,
        exact_C=exact_C,
        sky=shapes,
        windows=trials,
    )


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    ap.add_argument("--write", action="store_true")
    args = ap.parse_args()
    path = HERE / "record.json"
    text = json.dumps(audit(args.mounted), indent=2) + "\n"
    if args.write:
        path.write_text(text)
    assert text == path.read_text()
    print(
        "Two records calibrate eight responses. Twelve spatial windows distinguish both charts."
    )


if __name__ == "__main__":
    main()
