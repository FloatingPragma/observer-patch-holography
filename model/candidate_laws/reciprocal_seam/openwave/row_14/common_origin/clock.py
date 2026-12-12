"""Common clock for the two probe values before the probe is read."""

from collections import Counter
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path
import sys

import networkx as nx
import numpy as np

from ...row_13.coherent_exit import support
from ...row_13.uniform_release import measure as release
from ...row_13.common_motion import move
from .read import compare
from ....electric import repair_terms, swap_term

HERE = Path(__file__).resolve().parent
OW13 = HERE.parent.parent / "row_13"
TREE = [
    (9, 6),
    (9, 11),
    (9, 37),
    (6, 7),
    (6, 20),
    (11, 10),
    (37, 39),
    (37, 78),
    (10, 36),
]
GUARDS = [12, 19, 45]
S = 10**12


def file(p):
    return json.loads((OW13 / p).read_bytes())


def pin(p):
    return sha256((OW13 / p).read_bytes()).hexdigest()


def certificates(g, m):
    tree = nx.Graph(TREE)
    assert nx.is_tree(tree) and set(tree) == set(release.END)
    trials = []
    for a, b in TREE:
        assert g.has_edge(a, b) and {a, b}.isdisjoint(GUARDS)
        for bit in range(2):
            terms = [v for v in repair_terms(6, 0) if v.collar[0] == bit]
            assert len(terms) == 2 and {v.flux for v in terms} == {0, 3}
            for v in terms:
                w = swap_term(v.left, v.right, v.flux)
                assert (w.left, w.right, w.flux) in [
                    (u.left, u.right, u.flux) for u in terms
                ]
            assert terms[0].amplitude == -terms[1].amplitude
        q = np.zeros(80, dtype=object)
        q[a] = -3
        q[GUARDS] = 1
        # Signed opening drop and the price of the strict write at this seam.
        e = F(int((m.exact[a] - m.exact[b]) @ q), m.den)
        work = (9 + 6 * e) / 18
        trials.append(dict(link=[a, b], drop=str(e), price=str(work)))
    return tree, trials


def pairs(sites):
    n = list(support.sharp_words(0))
    p = list(support.sharp_words(1))
    for a, x in enumerate(n):
        for i in range(9):
            if x[i] != -3:
                continue
            y = list(x)
            y[i], y[9] = y[9], y[i]
            b = next(b for b, v in enumerate(p) if list(v) == y)
            yield a, b, sites[i], np.array(x, dtype=object), np.array(y, dtype=object)


def layout(tree, m, sites, source, baseline):
    port = sites[-1]

    def gradient(q):
        return F(int(q @ m.exact[np.ix_(sites, sites)] @ q), 18 * m.den)

    opening = [
        next(z for z in source["outcomes"] if z["layout"] == sites and z["charge"] == t)
        for t in (0, 1)
    ]
    r = max(F(z["uniform_residual_upper"]) for z in opening)
    a = r * r / 36
    # Squared mode norm <= r^2 / 36. Detector displacement <= 2 sqrt(a).
    phase_work_error = 60 * a
    rows = list(pairs(sites))
    assert len(rows) == 162
    for i in (0, 1):
        assert Counter(z[i] for z in rows) == Counter({k: 2 for k in range(81)})
    assert Counter(z[2] for z in rows) == Counter({k: 18 for k in sites[:-1]})
    assert all((u == v).sum() == 8 for _, _, _, u, v in rows)
    paths = {i: nx.shortest_path(tree, i, port) for i in sites[:-1]}
    depth = max(map(len, paths.values())) - 1
    for i in sites[:-1]:
        key = ",".join(map(str, sorted([i, port], key=release.END.index)))
        t = F(baseline["comparisons"][key]["unit_squared_norm"])
        assert 9 * t <= (2 * r) ** 2
    # Read N minus P as a whole formation contrast with the companion included.
    charge = [gradient(n) - gradient(p) for *_, n, p in rows]
    exact = sum(charge) / 162
    for i, k in enumerate((3, 4)):
        assert sum(gradient(z[k]) for z in rows) / 162 == F(
            opening[i]["minimum_gradient"]
        )
    work = F(opening[0]["released_work"]) - F(opening[1]["released_work"])
    assert abs(work - exact) <= 2 * a
    assert max(map(abs, charge)) < 3
    # 10^-5 radians per measured ratio, 10^-5 work per calibration.
    total = phase_work_error + 6 * (depth + 1) * F(1, 10**5) + depth * F(1, 10**5)
    leaf = 7
    mask = F(9, 50)
    # E_extra = V dot q / 3. Only holder 7 has a nonzero V.
    biased = (
        sum(
            x + mask * F(int(n[sites.index(leaf)] - p[sites.index(leaf)]), 3)
            for x, (*_, n, p) in zip(charge, rows, strict=True)
        )
        / 162
    )
    if port == 9:
        assert biased == exact - mask / 9 and biased < 0 < exact
    assert abs(exact) > total and abs(work) > total
    return dict(
        sites=sites,
        paths={str(k): v for k, v in paths.items()},
        bridges=len(rows),
        largest_depth=depth,
        mean_n_minus_p=str(exact),
        whole_field_n_minus_p=str(work),
        shifted_mean=str(biased),
        positive=sum(x > 0 for x in charge),
        min_overlap_ppb=int((1 - 8 * a) * 10**9),
        mode_bias_upper=-(-phase_work_error * S // 1),
        with_resolution_upper=-(-total * S // 1),
        marker=next(
            dict(neutral=a, positive=b, from_site=i, neutral_minus_positive=str(x))
            for (a, b, i, n, p), x in zip(rows, charge, strict=True)
            if i == 7 or port == 7
        ),
    )


def run(mounted=False):
    data, g = support.source(mounted)
    move.chart(g, mounted)
    m = release.Meter(g)
    src = file("uniform_release/readings.json")
    ref = file("contrast_floor/readings.json")
    assert all(
        z["sphere_sha256"] == data["sphere_sha256"]
        and z["level1_manifest_sha256"] == support.MANIFEST
        for z in (src, ref)
    )
    assert src["release"] == data["release"]
    tree, standards = certificates(g, m)
    ans = dict(
        release=data["release"],
        manifest_sha256=support.MANIFEST,
        archive_sha256=data["sphere_sha256"],
        unit=S,
        sha256={
            p: pin(p)
            for p in [
                "uniform_release/readings.json",
                "uniform_source/readings.json",
                "contrast_floor/readings.json",
            ]
        },
        guards=GUARDS,
        standards=standards,
        phase_resolution="1/100000",
        calibration_resolution="1/100000",
        added_at_7="9/50",
    )
    for tag, s in (("port9", release.END), ("port7", release.NEUTRAL)):
        ans[tag] = layout(tree, m, list(s), src, ref)
    for tag in ("port9", "port7"):
        r = ans[tag]
        r["clock"] = compare(g, standards, r, list(pairs(r["sites"])), file)
    return ans


if __name__ == "__main__":
    result = run("--archive" in sys.argv)
    dest = HERE / "result.json"
    if "--write" in sys.argv:
        dest.write_text(json.dumps(result, indent=2) + "\n")
    assert result == json.loads(dest.read_bytes())
    for p in ("port9", "port7"):
        r = result[p]
        print(
            p,
            [
                float(F(r[k]))
                for k in ["mean_n_minus_p", "whole_field_n_minus_p", "shifted_mean"]
            ],
            r["with_resolution_upper"] / S,
        )
