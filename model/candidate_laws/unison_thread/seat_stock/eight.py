"""Compare local history distributions, then compute the shared seat geometry."""

from collections import Counter
from fractions import Fraction as Q
from io import BytesIO
from itertools import combinations
import json
from math import cos, log, pi, sin, tan
from zipfile import ZipFile

import numpy as np

from . import eight_run as r

INNER = (295, 292, 293, 212)
OUTER = (294, 213, 300, 221)
SITES = INNER + OUTER


def check(value, msg):
    if not value:
        raise ValueError(msg)


def packets(view=r.VIEW, experiment=r):
    meta = json.loads((view / "manifest.json").read_bytes())
    check(
        list(meta["cases"]) == list(experiment.BOOK)
        and all(meta[k] == v for k, v in experiment.pin().items() if k != "numpy"),
        "settings",
    )
    with ZipFile(view / "recordings.zip") as f:
        check(f.namelist() == [k + ".npz" for k in experiment.BOOK], "inventory")
        for key, mask in experiment.BOOK.items():
            row = meta["cases"][key]
            raw = f.read(key + ".npz")
            seals = row["seals"]
            check(
                row["setting"] == mask
                and r.s.sha256(raw).hexdigest() == row["file"]
                and len(row["full"]) == 64
                and row["writes"] >= 6
                and [s["receiver"] for s in seals] == [0, 319, 294, 295]
                and len({s["active_sha256"] for s in seals}) == 1
                and all(s["last_repair"] == row["writes"] < s["seal"] for s in seals),
                "delivery",
            )
            if experiment is r and not mask:
                check(
                    r.prior.cases(r.prior.ROOT)[r.KEY]["seals"] == seals[:2], "baseline"
                )
            with np.load(BytesIO(raw)) as a:
                yield mask, dict(a)


def labels(p):
    w = p["word"][4].astype(int)
    lab = p["lab"][4]
    for h, b, c, d, e in ((295, 294, 292, 293, 212), (294, 295, 213, 300, 221)):
        check(
            lab[h].tolist() == [b, c, d]
            and lab[c, 1:].tolist() == [h, e]
            and lab[d, 2] == h
            and lab[e, 2] == c,
            "slots",
        )
        check(
            w[h, 0] // 27 == 1 + (h == 295)
            and w[c, 1] // 27 == w[d, 2] // 27 == w[e, 2] // 27 == 1,
            "inputs",
        )
    seats = w[list(SITES), 2] // 3 % 3 - 1
    check(np.all(seats >= 0) and np.sum(seats) == 1, "single double")
    i = int(seats.argmax())
    return i, tuple(w[list(SITES)].ravel()), tuple(w[list(INNER)].ravel())


def detector(p, h):
    """One symbol per active write. No external completion or seal time."""
    return tuple(
        (tuple(lab), tuple(w), int(sign))
        for lab, w, sign in zip(
            p["lab"][:, h], p["word"][:, h], p["hand"][:, h], strict=True
        )
    )


def rank(rows):
    basis = {}
    for row in rows:
        y = list(map(Q, row))
        for j in range(len(y)):
            if not y[j]:
                continue
            if j not in basis:
                basis[j] = [v / y[j] for v in y]
                break
            y = [v - y[j] * u for v, u in zip(y, basis[j], strict=True)]
    return len(basis)


def compare(data):
    # Each row of M counts masks with the same received local string in four
    # groups of sixteen. The conditional channel is M/16. In mixtures over
    # the four groups total probability is fixed, so subtract one dimension.
    longest = max(len(seq) for seq, _ in data)
    trends = []
    pairs = {}
    for t in range(5, longest + 2):
        by_seat = [Counter(seq[:t] for seq, k in data if k == j) for j in range(4)]
        check(all(c.total() == 16 for c in by_seat), "exterior stock")
        rows = sorted([c[u] for c in by_seat] for u in set().union(*by_seat))
        overlap = []
        for i, j in combinations(range(4), 2):
            name = f"{OUTER[i]}-{OUTER[j]}"
            v = sum(min(z[i], z[j]) for z in rows)
            overlap.append(v)
            if v < 16:
                pairs.setdefault(name, t)
        # Rayleigh quotients relative to fully visible seat information, at
        # equal mixture weights. Use an orthonormal basis of the zero-sum plane.
        h = np.array([[1, 1, -1, -1], [1, -1, 1, -1], [1, -1, -1, 1]]) / 2
        m = np.array(rows, dtype=float)
        g = h @ m.T @ (m / m.sum(1)[:, None]) @ h.T / 16
        summary = dict(
            rank=rank(rows) - 1,
            patterns=len(rows),
            overlap=overlap,
            best_correct=sum(map(max, rows)),
            retained=np.linalg.eigvalsh(g).round(10).tolist(),
            histogram=[
                list(k) + [v] for k, v in sorted(Counter(map(tuple, rows)).items())
            ],
        )
        if not trends or trends[-1]["result"] != summary:
            trends.append(dict(close=t, result=summary))
    return dict(first_distinction=pairs, through=longest + 1, changes=trends)


def geometry(chi):
    # Radius a=2 L sqrt(q). p=1-q. Radians in the natural square-root chart.
    q = 0.5
    a = 2 * q**0.5
    b = chi - sin(chi) * cos(chi)
    phi = sin(chi) ** 2 - 1.5 * b / tan(chi)
    return dict(
        chi=chi,
        area=4 * pi * a * a * sin(chi) ** 2,
        volume=2 * pi * a**3 * b,
        fixed_volume_slope=-16 * pi * phi,
        required_gain=log(4) / (16 * pi * phi),
        fixed_chi_slope=-16 * pi * sin(chi) ** 2,
    )


def report(view=r.VIEW):
    counts = Counter()
    joint = set()
    inside = set()
    symbols = {295: [], 294: []}
    rows = []
    winners = None
    for mask, p in packets(view):
        i, w, u = labels(p)
        signs = np.unpackbits(p["winner"][4])[r.EDGES]
        if mask == 0:
            winners = signs.copy()
        np.testing.assert_array_equal(winners ^ signs, (mask >> np.arange(7)) % 2)
        counts[SITES[i]] += 1
        joint.add(w)
        inside.add(u)
        n = len(p["word"])
        rows.append([mask, SITES[i], n])
        if i >= 4:
            for h in symbols:
                symbols[h].append((detector(p, h), i - 4))
    check(
        sorted(counts.values()) == [16] * 8 and len(joint) == 8 and len(inside) == 5,
        "stock sizes",
    )
    return dict(
        arms=len(rows),
        active_writes=sum(row[2] for row in rows),
        counts={str(s): counts[s] for s in SITES},
        seat_words=len(joint),
        inside_words=len(inside),
        local_given_outside={str(h): compare(data) for h, data in symbols.items()},
        geometry=[geometry(chi) for chi in (0.2, 0.4)],
        masks=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=1))
