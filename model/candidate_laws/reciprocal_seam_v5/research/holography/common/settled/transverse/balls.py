"""Independent local contact ruler and matched-ball test on sharp v5 forks."""

import argparse
import csv
import io
import json
from collections import Counter
from hashlib import sha256
from itertools import combinations
from pathlib import Path

import numpy as np

from ..relay.check import frames, glue, stream

ROOT = Path(__file__).resolve().parent
FILES = ROOT.parent / "relay"
PIN = "5cc55fb3b2e8f6fb2c2df29b631fab140f9583c2e4ee43d72348e034eb8ae61a"
A, B, C, D = range(4)
ROUTE = [C, A, B, D]


def rows():
    stream.inputs()
    receipt = json.loads((FILES / "receipt.json").read_text())
    assert receipt["inputs"]["manifest"] == stream.PIN
    with np.load(FILES / "examples.npz", allow_pickle=False) as f:
        forks = f["fork"]
    assert (
        sha256(forks.tobytes()).hexdigest() == PIN == receipt["fork"]["records_sha256"]
    )
    # B's own input to A-B is the background. No terminal report enters.
    b = forks["offer"][:, B]
    before = b["rank"].argsort(axis=1)[:, 1]
    ix = np.arange(len(b))
    assert np.all(b["rank"][ix, before] > 0)
    assert np.array_equal(forks["peer"][ix, B, before], forks["index"][:, A])
    mask = (b["pair"][ix, before] & 3) == 0
    assert mask.sum() == 249
    return forks[mask]


def contacts(q):
    # Held checks of reported paths and potential shortcuts, including outside the sample.
    n = q["index"]
    p = q["peer"]
    attended = q["offer"]["rank"] > 0
    absent = ((p < 0) & attended).any(axis=2)
    assert len(set(n.ravel())) == n.size
    for i, j in combinations(range(4), 2):
        ij = (p[:, i] == n[:, j, None]) & attended[:, i]
        ji = (p[:, j] == n[:, i, None]) & attended[:, j]
        step = abs(ROUTE.index(i) - ROUTE.index(j))
        assert np.all(ij.sum(axis=1) == (step == 1)) and np.all(
            ji.sum(axis=1) == (step == 1)
        )
        if step == 1:
            assert np.array_equal(
                q["offer"]["rank"][:, i][ij], q["offer"]["rank"][:, j][ji]
            )
        # Every pair here has at least one complete active neighbour list in the block.
        assert not (absent[:, i] & absent[:, j]).any()
        same = (
            (p[:, i, :, None] == p[:, j, None, :])
            & attended[:, i, :, None]
            & attended[:, j, None, :]
        )
        assert np.all(same.any(axis=(1, 2)) == (step == 2))
    return attended.sum(axis=2)


def charts(q):
    v = q["joined"].ravel()
    r, b = v["c"].astype(np.int32), v["b"].astype(np.int32)
    z = stream.decode(v)
    version = np.column_stack([r, *(r - t for t in z[:3]), b, b - z[3], b - z[4]])
    args = (
        r,
        b,
        [(1 + t) // 2 for t in z[:3]],
        glue.signs((v["reports"] >> 10) & 3, (v["reports"] >> 14) & 3),
    )
    x = glue.chart(*args)
    other = glue.ORIGINS.copy()
    other[4:, 2] -= 1670
    charts = []
    for g, anchors in ((x.T, glue.ORIGINS), (glue.wide(x, *args, 1674).T, other)):
        assert np.array_equal(np.abs(g[:, None] - anchors).max(axis=2), version)
        for axis in (1, 2):
            ref = frames.coordinates(g - anchors[0], axis)
            for k, a in enumerate(anchors):
                h = frames.coordinates(g - a, axis)
                assert np.array_equal(
                    frames.recover(h, version[:, k], k < 4, axis) + a, g
                )
                assert np.all(h - ref == (h - ref)[0])
            charts.append(ref.reshape(len(q), 4, 3))
    return version.reshape(len(q), 4, 7), np.array(charts)


def independent_basis(h, degree):
    # In scan order choose only non-leaf D sites and use B-D steps alone.
    keep = []
    for i, v in enumerate(h):
        if degree[i, D] == 1:
            continue
        if not keep:
            new = v.any()
        elif len(keep) == 1:
            new = np.cross(h[keep[0]], v).any()
        else:
            new = v @ np.cross(h[keep[0]], h[keep[1]])
        if new:
            keep.append(i)
            if len(keep) == 3:
                return keep
    raise AssertionError("Insufficient directions")


def coordinates(delta, basis):
    # Rows of basis are the observed unit references. Integer Cramer inversion.
    u, v, w = basis
    adj = np.array([np.cross(v, w), np.cross(w, u), np.cross(u, v)]).T
    den = u @ adj[:, 0]
    assert abs(den) == 2
    coef = delta @ adj
    assert not (coef % den).any()
    result = coef // den
    assert np.array_equal(result @ basis, delta)
    return result


def signature(v):
    # Quadratic length as constant plus the three unknown off-diagonal entries.
    i, j, k = map(int, v)
    return i * i + j * j + k * k, 2 * i * j, 2 * i * k, 2 * j * k


def signature_table(unit):
    table = Counter()
    for i in range(unit.shape[1]):
        for s in range(3):
            table[tuple(signature(k) for k in unit[:, i, s])] += 1
    return [{"count": c, "length_forms": k} for k, c in table.most_common()]


def analysis():
    q = rows()
    degree = contacts(q)
    v, g = charts(q)
    diff = v[:, D] - v[:, C]
    endpoints = (diff[:, 0] == diff[:, 4]) & (abs(diff[:, 0]) == 3)
    # Check intervening versions and all five other receivers.
    assert np.all(
        np.diff(v[endpoints][:, ROUTE], axis=1) == diff[endpoints, 0, None, None] // 3
    )
    dx = np.diff(g[:, :, ROUTE], axis=2)
    refs = independent_basis(dx[2, :, 2], degree)
    bases = dx[2:, refs, 2]
    unit = np.stack([coordinates(dx[j], bases[j % 2]) for j in range(4)])
    line = (dx == dx[:, :, 2:]).all(axis=(2, 3)) & (dx[:, :, 2] != 0).any(axis=2)
    assert np.array_equal(endpoints, line.all(axis=0))
    held = endpoints.copy()
    held[refs] = False
    assert np.all(np.sum(unit[:, endpoints] ** 2, axis=3) == 1)
    assert np.all(unit[:, endpoints] == unit[:, endpoints, 2:])

    # Common angular calibration chosen at the maximum determinant of its interval.
    gram4 = np.array([[4, -3, 2], [-3, 4, 0], [2, 0, 4]])
    lens = ((unit @ gram4) * unit).sum(axis=3)
    good = (lens == 4).all(axis=0)
    mix = np.sum(unit[0] ** 2, axis=2) == 2
    assert good[mix].all()
    mixed = [(int(i), int(j)) for i, j in np.argwhere(mix)]
    assert mixed[0] == (79, 2)
    assert not endpoints[79] and degree[79, D] > 1
    calib = refs + [79]
    exact = (degree[:, D] == 1) & endpoints
    witness = []
    for i in np.flatnonzero(exact):
        witness.append(
            {
                "roster": int(i),
                "names_ABCD": q["joined"]["k"][i].tolist(),
                "degrees_ABCD": degree[i].tolist(),
                "versions_ABCD": v[i].tolist(),
                "step_in_charts": dx[:, i, 2].tolist(),
            }
        )
    roster = io.StringIO()
    t = csv.writer(roster, lineterminator="\n")
    t.writerow(
        [
            "roster",
            "A",
            "B",
            "C",
            "D",
            "degree_A",
            "degree_B",
            "degree_C",
            "degree_D",
            *[f"delta_{int(x)}" for x in stream.PANEL],
            "reference",
            "exact_four_charts",
            "held_direction_narrow",
            "held_direction_wide",
            "unit_CA",
            "unit_AB",
            "unit_BD",
        ]
    )
    for i, row in enumerate(q):

        def axis(z, idx=i):
            return int(np.argmax(abs(unit[z, idx, 2]))) + 1 if held[idx] else ""

        t.writerow(
            [
                i,
                *row["joined"]["k"],
                *degree[i],
                *diff[i],
                int(i in calib),
                int(endpoints[i]),
                axis(0),
                axis(2),
                *good[i].astype(int),
            ]
        )
    return {
        "manifest_sha256": stream.PIN,
        "all_forks_array_sha256": PIN,
        "receivers": list(stream.PANEL),
        "forks": len(q),
        "full_contact_paths": len(q),
        "D_leaf": int((degree[:, D] == 1).sum()),
        "receipt_lower_three_by_n": {
            str(k): int(a)
            for k, a in sorted(Counter((abs(diff) == 3).sum(axis=1)).items())
        },
        "all_charts_by_chart": line.sum(axis=1).tolist(),
        "signed_screen_and_exact_all": int(endpoints.sum()),
        "D_leaf_and_screen": witness,
        "references": refs,
        "wide_reference_steps": bases.tolist(),
        "held": int(held.sum()),
        "held_basis_multiplicities": np.abs(unit[:, held, 2]).sum(axis=1).tolist(),
        "length_forms": signature_table(unit),
        "mixed_links": mixed,
        "maximum_common_unit_links": int(good.sum()),
        "all_links_unit_forks": int(good.all(axis=1).sum()),
        "collapsed_control_ABCD": q["joined"]["k"][abs(diff).min(axis=1) == 3][
            ~endpoints[abs(diff).min(axis=1) == 3]
        ].tolist(),
    }, roster.getvalue()


def main():
    p = argparse.ArgumentParser()
    p.add_argument("--save", action="store_true")
    save = p.parse_args().save
    obj, csvs = analysis()
    for name, text in [
        ("results.json", json.dumps(obj, indent=2) + "\n"),
        ("forks.csv", csvs),
    ]:
        if save:
            (ROOT / name).write_text(text)
        else:
            assert (ROOT / name).read_text() == text
    print("Checked", obj["forks"], "forks and", obj["held"], "held calibrations")


if __name__ == "__main__":
    main()
