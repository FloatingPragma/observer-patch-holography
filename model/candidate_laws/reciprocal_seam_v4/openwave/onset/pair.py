"""Local onset witnesses on two-owner components of the complete Level 8 sphere."""

import argparse
from hashlib import sha256
import json
from math import cos, pi, sqrt
from pathlib import Path

import numpy as np

from ...dynamics import Sector
from ...runner import check
from ..slice202.complete import PINS, ROOT

HERE = Path(__file__).resolve().parent
HORIZON = 8


def acquire(root):
    path = root / "level8"
    raw = (path / "manifest.json").read_bytes()
    assert sha256(raw).hexdigest() == PINS[8]
    m = json.loads(raw)
    size = m["owners"]
    assert size == 20 * 4**8 == m["reporting_owners"]

    def read(name):
        data = (path / "material" / name).read_bytes()
        assert (
            sha256(data).hexdigest() == m["files"][f"level8/material/{name}"]["sha256"]
        )
        return data

    assert json.loads(read("electric-summary.json"))["shot"] == 0
    r = np.frombuffer(read("rows.u8"), "u1").reshape(size, 48)
    e = np.frombuffer(read("electric.i8"), "i1").reshape(size, 8)
    n = np.frombuffer(read("neighbors.u32"), "<u4").reshape(size, 3)
    back = np.frombuffer(read("reverse.u8"), "u1").reshape(size, 3)
    # A single offer at an endpoint is unnecessary. Test both ballots.
    degree = np.zeros(size, dtype=int)
    for s in range(3):
        j = n[:, s]
        t = back[:, s]
        assert (n[j, t] == np.arange(size)).all() and (back[j, t] == s).all()
        mutual = (r[:, 7] >> s) & (r[j, 7] >> t) & 1
        assert ((r[:, 4 + s] >> 4 == 1) == (r[:, 3] == s)).all()
        assert np.array_equal(mutual, r[:, 4 + s] >> 4 <= 1)
        degree += mutual
    selected = np.flatnonzero((degree == 1) & (r[:, 3] < 3) & (r[:, 0] == 2))
    pairs = []
    for i in selected:
        j = n[i, r[i, 3]]
        if degree[j] == 1:
            ids = [int(i), int(j)]
            pairs.append(
                dict(
                    owners=ids,
                    primary=r[ids, :14].tolist(),
                    electric=e[ids].tolist(),
                    neighbors=n[ids].tolist(),
                    reverse=back[ids].tolist(),
                )
            )
    return dict(
        release=m["release"], seed=m["seed"], manifest_sha256=PINS[8], pairs=pairs
    )


def kernel(pair):
    a, b = pair["owners"]
    s, t = (row[3] for row in pair["primary"])
    x, y = pair["electric"]
    ranks = []
    for i, j, k, reverse, code in ((0, 1, s, t, 18), (1, 0, t, s, 24)):
        r = pair["primary"][i]
        assert r[:2] == [2 - 2 * i, 1] and r[4 + k] == code and r[7] >> k & 1
        assert [u for u in range(3) if r[4 + u] < 32] == [k]
        assert pair["neighbors"][i][k] == pair["owners"][j]
        assert pair["reverse"][i][k] == reverse
        ranks.append(r[8 + 2 * k] + 256 * r[9 + 2 * k])
    assert ranks[0] == ranks[1] > 0
    assert x[5] == -3 and y[5] == 0 and sorted([x[6], y[6]]) == [-3, 0]
    assert x[s] == -y[t] == x[6] - x[5] == y[5] - y[6]
    if x[7] == -128:
        assert x[3:5] == y[3:5] == [-128, -128] and y[7] == -128
    else:
        assert x[7] == s and y[7] == t
        assert x[3] == -y[3] == 3 - x[s] and x[4] == -y[4] == x[s]
    sector = Sector([(a, b)], {a: 5 if x[6] else 4, b: 5 if y[6] else 4}, [x[s]])
    assert sector.fluxes == ((x[s],), (3 - x[s],))
    sign = 1 if x[s] == 0 else -1
    probabilities = []
    for n in range(HORIZON + 1):
        v = sector.evolve(n)
        odd = float(abs(v[0] - v[1]) ** 2 / 2)
        probabilities.append(
            dict(changed=float(abs(v[1]) ** 2), oriented=sign * (1 - 2 * odd))
        )

    def two_readings(first, last):
        joint = np.zeros((2, 2))
        for k, w in enumerate(sector.evolve(first)):
            branch = np.zeros(2, complex)
            branch[k] = 1
            joint[k] = abs(w) ** 2 * abs(sector.evolve(last - first, branch)) ** 2
        return float(joint[0, 1] + joint[1, 0]), float(joint[:, 1].sum())

    p02 = two_readings(0, 2)[0]
    p03 = two_readings(0, 3)[0]
    p23 = two_readings(2, 3)[0]
    marked = two_readings(1, 2)[1]
    assert p02 - p03 - p23 > 0.00219
    assert p02 - marked > 0.497
    return dict(aligned=probabilities, changes=[p02, p03, p23], marked_at_two=marked)


def invert(values):
    """One delay weight from each consecutive stop, starting at stop one."""
    c = cos(2 * sqrt((pi / 4) ** 2 + (1 / 24) ** 2))
    h = (pi / 4) ** 2 / ((pi / 4) ** 2 + (1 / 24) ** 2) * (1 - c) / 2
    out = []
    p = [0, 0, 0, *values]
    for j in range(3, len(p)):
        delta = p[j] - (1 + 2 * c) * (p[j - 1] - p[j - 2]) - p[j - 3]
        out.append(float(delta / h - (out[-1] if out else 0)))
    return out


def result(source):
    assert source["manifest_sha256"] == PINS[8]
    histories = [kernel(pair) for pair in source["pairs"]]
    for history in histories[1:]:
        check(histories[0], history)
    p = np.array([x["changed"] for x in histories[0]["aligned"]])
    o = np.array([x["oriented"] for x in histories[0]["aligned"]])
    # Test a distribution of delays with a residual tail after the last stop.
    delay = np.array([0.25, 0, 0.375, 0, 0, 0.125, 0, 0.125])
    changed, oriented = (np.convolve(t, delay)[1 : HORIZON + 1] for t in (p, o))
    estimated = invert(changed)
    np.testing.assert_allclose(estimated, delay, atol=1e-13, rtol=0)
    np.testing.assert_allclose(oriented, changed / (3 * pi), atol=1e-13, rtol=0)
    return dict(
        source=source,
        **histories[0],
        delayed=dict(
            weights=delay.tolist(),
            changed=changed.tolist(),
            oriented=oriented.tolist(),
            inferred=estimated,
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--mounted", action="store_true")
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__ or (args.write and not (args.archive or args.mounted)):
        parser.error("Enable assertions and use the archive to write")
    path = HERE / "pair.json"
    source = (
        acquire(args.archive or ROOT)
        if args.archive or args.mounted
        else json.loads(path.read_bytes())["source"]
    )
    data = result(source)
    if args.write:
        path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")
    check(data, json.loads(path.read_bytes()))
    print(len(source["pairs"]), "isolated openings", data["aligned"][1])
