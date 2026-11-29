"""Pairwise, externally measured source targets for the finite radial attraction theorem."""

from collections import defaultdict
from itertools import product
import numpy as np
from astronomy import SPARC, EXPECTED
from common import digest, result

FIXED = np.array([1.0, 0.5, 0.7])
CORNERS = np.array(list(product((0.8, 1.2), (0.0, 1.0), (0.0, 1.4))))


def targets(rows, weights, speed_extra):
    r, v, e, gas, disk, bulge = rows.T
    cols = np.stack([u * abs(u) for u in (gas, disk, bulge)], axis=1)
    radial_cols = r[:, None] * cols
    lower = r * np.maximum(0, v - 5 * e - speed_extra) ** 2
    upper = r * (v + 5 * e + speed_extra) ** 2
    total_baryon = weights @ radial_cols[-1]
    lower_outer = lower[-1] - max(total_baryon)
    upper_outer = upper[-1] - min(total_baryon)
    inside = np.flatnonzero(r <= r[-1] / 2)
    annulus = None
    if len(inside):
        k = int(inside[-1])
        change = weights @ (radial_cols[-1] - radial_cols[k])
        annulus = [
            lower[-1] - upper[k] - max(change),
            upper[-1] - lower[k] - min(change),
        ]
    return dict(outer_GM=[lower_outer, upper_outer], outer_annulus_GM=annulus)


def run():
    assert all(digest(SPARC / name) == h for name, h in EXPECTED.items())
    selected = {
        r[:11].strip()
        for r in (SPARC / "table1.dat").read_text().splitlines()
        if int(r[112:115]) <= 2 and float(r[30:34]) >= 30
    }
    galaxies = defaultdict(list)
    for line in (SPARC / "table2.dat").read_text().splitlines():
        f = line.split()
        if f[0] in selected:
            galaxies[f[0]].append(list(map(float, f[2:8])))
    assert selected == galaxies.keys()
    rows = []
    for name in sorted(selected):
        data = np.array(sorted(galaxies[name], key=lambda v: v[0]))
        radii = data[:, 0]
        inside = radii[radii <= radii[-1] / 2]
        rows.append(
            dict(
                galaxy=name,
                r_outer_kpc=radii[-1],
                r_inner_kpc=inside[-1] if len(inside) else None,
                fixed=targets(data, FIXED[None, :], 0),
                wide=targets(data, CORNERS, 5),
            )
        )
    counts = {}
    for test in ("fixed", "wide"):
        annuli = [
            r[test]["outer_annulus_GM"] for r in rows if r["r_inner_kpc"] is not None
        ]
        counts[test] = dict(
            outer_positive=sum(bool(r[test]["outer_GM"][0] > 0) for r in rows),
            evaluable_pairs=len(annuli),
            annular_positive=sum(bool(a[0] > 0) for a in annuli),
            annular_negative=sum(bool(a[1] < 0) for a in annuli),
        )
    return dict(
        source_sha256=EXPECTED,
        units="kpc (km/s)^2",
        galaxies=len(rows),
        summary=counts,
        individual=rows,
    )


if __name__ == "__main__":
    result("galaxy-requirement", run())
