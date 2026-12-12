"""A local CD(0,4) certificate on the fully enrolled face charts."""

import argparse
from collections import Counter
from hashlib import sha256
import json
from pathlib import Path

from ...sphere import Survey, SEED
from .local import canonical, geometry, certify, extension, direct, require, Q

HERE = Path(__file__).resolve().parent
MOTIFS = {"flat": canonical(6), "pole": canonical(5), "neighbor": canonical(6, True)}
PIN = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"


def scan(graph):
    names = {v: k for k, v in MOTIFS.items()}
    sites = {x: names[geometry(graph, x)] for x in sorted(graph)}
    digest = sha256(json.dumps(sites, separators=(",", ":")).encode()).hexdigest()
    return dict(
        counts=dict(Counter(sites.values())),
        first={k: next(x for x in sites if sites[x] == k) for k in MOTIFS},
        sites_sha256=digest,
    )


def sphere(level, manifest):
    row = next(r for r in manifest["runs"] if r["seed"] == SEED and r["level"] == level)
    m = Survey(level)
    chart = m.full
    require(
        m.k == 2**level and len(chart.seams) == m.dual.number_of_edges(),
        "Different enrollment",
    )
    for x in m.dual:
        require(
            len(chart.curl[x]) == m.dual.degree(x) == 6 * chart.areas[x],
            "Degree, incidence or area",
        )
        for y, data in m.dual[x].items():
            j = data["bond"]
            require(
                chart.curl[x][j] == -chart.curl[y][j] and abs(chart.curl[x][j]) == 1,
                "Different orientation",
            )
    result = scan(m.dual)
    require(
        result["counts"] == {"pole": 12, "neighbor": 60, "flat": 10 * m.k**2 - 70},
        "Unexpected census",
    )
    return dict(
        level=level,
        k=m.k,
        archive_sha256=row["archive_sha256"],
        owners=len(chart.owners),
        faces=len(m.dual),
        seams=len(chart.seams),
        **result,
    )


def run():
    raw = (HERE.parents[4] / "runs/manifest.json").read_bytes()
    meta = json.loads(raw)
    require(
        sha256(raw).hexdigest() == PIN
        and meta["release"] == "20261203-electric-seams-v1",
        "Wrong archive",
    )
    tables = {k: certify(s) for k, s in MOTIFS.items()}
    for d in (5, 6):
        s = canonical(d)
        require(direct(s, extension(s, [1] * d)) == (9, 6), "Missing equality case")
    seven = canonical(7)
    y = [2, 1, 0, -2, -2, 0, 1]
    data = extension(seven, y)
    val, ell = direct(seven, data)
    require((val, ell) == (Q(-18, 7), 0), "Insensitive to a sevenfold center")
    return dict(
        release=meta["release"],
        seed=SEED,
        manifest_sha256=PIN,
        spheres=[sphere(level, meta) for level in (3, 4)],
        motifs=tables,
        seven=dict(
            first=y, second=list(map(str, data[7:])), laplacian=0, gamma2=str(val)
        ),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    output = json.dumps(run(), indent=1) + "\n"
    if args.verify:
        require(
            output == (HERE / "readings.json").read_text(),
            "Different second rings or pivots",
        )
        print(
            "Verified 3,204 neighborhoods, CD(0,4), sharpness and the seven-sector failure."
        )
    else:
        print(output, end="")
