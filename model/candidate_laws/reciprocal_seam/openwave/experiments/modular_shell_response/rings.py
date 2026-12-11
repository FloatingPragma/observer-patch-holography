"""Compare three profile shapes at one outer pair per eligible SPARC galaxy."""

from collections import defaultdict
from fractions import Fraction as Q
from hashlib import sha256
from math import sqrt
from pathlib import Path
from statistics import median


def catalogue(*, all_galaxies=False):
    folder = Path(__file__).resolve().parents[6] / "code/cosmology/rar_deep_regime/data"
    meta = (folder / "table1.dat").read_text().splitlines()
    galaxies = {
        row[:11].strip()
        for row in meta
        if all_galaxies or (int(row[112:115]) <= 2 and float(row[30:34]) >= 30)
    }
    data = defaultdict(list)
    for line in (folder / "table2.dat").read_text().splitlines():
        name, _, r, v, dv, gas, disk, bulge, *_ = line.split()
        if name not in galaxies:
            continue
        r, v, dv, gas, disk, bulge = map(Q, (r, v, dv, gas, disk, bulge))
        baryons = (
            gas * abs(gas) + Q("0.5") * disk * abs(disk) + Q("0.7") * bulge * abs(bulge)
        )
        data[name].append((r, v, dv, baryons))
    return folder, data


def read():
    folder, data = catalogue()
    panel = []
    for name, rows in sorted(data.items()):
        rows.sort()
        if len(rows) < 2:
            continue
        outer = rows[-1]
        inner = min(rows[:-1], key=lambda row: abs(row[0] - outer[0] / 2))
        ratio = outer[0] / inner[0]
        if abs(ratio / 2 - 1) > Q(1, 20):
            continue

        def valid(row):
            r, v, dv, b = row
            # Adopt the existing deep SPARC threshold and the 10% speed-error cut.
            return (
                0 < dv <= v / 10
                and 0 < float(b / r) * 1e6 / 3.085677581491367e19 < 1.2e-11
                and (v - dv) ** 2 > b
            )

        if not all(map(valid, (outer, inner))):
            continue

        def interval(row):
            r, v, d, b = row
            return [r * (w * w - b) for w in (v - d, v, v + d)]

        a, b = interval(inner), interval(outer)
        low, point, high = b[0] / a[2], b[1] / a[1], b[2] / a[0]
        square_root_ratio_squared = ratio**3 * outer[3] / inner[3]
        panel.append(
            dict(
                name=name,
                radii_kpc=[float(inner[0]), float(outer[0])],
                radial_ratio=float(ratio),
                required_mass_ratio=float(point),
                speed_only_range=[float(low), float(high)],
                constant_compatible=low <= 1 <= high,
                baryon_square_root_ratio=sqrt(float(square_root_ratio_squared)),
                baryon_square_root_compatible=low**2
                <= square_root_ratio_squared
                <= high**2,
                linear_compatible=low <= ratio <= high,
            )
        )
    assert panel
    return dict(
        metadata_sha256=sha256((folder / "table1.dat").read_bytes()).hexdigest(),
        eligible=len(panel),
        baryon_square_root_compatible=sum(
            g["baryon_square_root_compatible"] for g in panel
        ),
        linear_compatible=sum(g["linear_compatible"] for g in panel),
        compact_compatible=sum(g["constant_compatible"] for g in panel),
        median_mass_per_radius_ratio=median(
            g["required_mass_ratio"] / g["radial_ratio"] for g in panel
        ),
        galaxies=panel,
    )
