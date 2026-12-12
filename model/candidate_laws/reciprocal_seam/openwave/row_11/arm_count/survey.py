"""The central arm experiment uses enrolled paths. Keep the actual openings beside the replicas."""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

ROOT = 1569394661
# Each row starts at the root and ends at a fork, followed by the two weak sites.
FORKS = [
    ([1569394669, 1569394671, 1569394668], 1569394657, 1569394662),
    ([1569394669, 1569394671, 1569394670], 1569394658, 1569394665),
    (
        [1569394682, 1569394683, 1569394680, 1569394632, 1569394635],
        1569394633,
        1569394634,
    ),
    (
        [1569394682, 1569394683, 1569394681, 1569394686, 1569394687],
        1569394684,
        1569394685,
    ),
]
TIPS = [1569394466, 1569394473, 1569394577, 1569394582]
MANIFEST = "c13ed79a95c83f92dfc2f181ffbe23c0950550cdb9551cc4770e94538aed1cac"


def survey(run):
    digest = sha256((run / "manifest.json").read_bytes()).hexdigest()
    assert digest == MANIFEST
    m = run / "material"

    def arr(name, dtype, n):
        return np.memmap(m / name, dtype, mode="r").reshape(-1, n)

    ids = arr("keys.u64", "<u8", 1).ravel()
    rows = arr("rows.u8", "u1", 48)
    flux = arr("electric.i8", "i1", 8)
    nbr = arr("neighbors.u32", "<u4", 3)
    back = arr("reverse.u8", "u1", 3)
    core = arr("core-mask.u8", "u1", 1)
    sites = [x for _, a, b in FORKS for x in [a, b]]
    edges = []
    for stem, a, b in FORKS:
        path = [ROOT, *stem]
        edges.extend(zip(path, path[1:]))
        edges.extend([(stem[-1], a), (stem[-1], b)])
    edges = list(dict.fromkeys([*edges, *zip(sites, TIPS)]))
    owners = {ROOT, *(b for _, b in edges)}
    assert len(owners) == 25 and len(edges) == 24
    visits, measurements = {}, []
    for a in sorted(owners):
        i = ids.searchsorted(np.uint64(a))
        assert ids[i] == a and core[i, 0]
        measurements.append([a, int(rows[i, 0]), int(flux[i, 5]), int(flux[i, 6])])
        for slot, j in enumerate(nbr[i]):

            def rank(k, s):
                return int.from_bytes(
                    rows[k, 8 + 2 * s : 10 + 2 * s].tobytes(), "little"
                )

            r = rank(i, slot)
            if not r:
                continue
            t = int(back[i, slot])
            b = int(ids[j])
            assert (
                core[j, 0] and nbr[j, t] == i and back[j, t] == slot and rank(j, t) == r
            )
            assert (rows[i, 7] >> slot) & (rows[j, 7] >> t) & 1
            assert int(flux[i, slot]) == -int(flux[j, t]) and int(flux[i, slot]) != -128
            assert rows[i, 4 + slot] >> 4 == rows[j, 4 + t] >> 4
            x, y = sorted([a, b])
            visits[x, y] = [r, x, y, int(rows[i, 4 + slot]) >> 4]
    assert all(tuple(sorted(e)) in visits for e in edges)
    return dict(
        manifest=digest,
        release="20261203-electric-seams-v1",
        root=ROOT,
        sites=sites[:4] + [ROOT] + sites[4:],
        tree=edges,
        exterior=TIPS[:3],
        contacts=sorted(visits.values()),
        opening_load_opening_charge_final_charge=measurements,
    )


if __name__ == "__main__":
    print(json.dumps(survey(Path(sys.argv[1])), indent=2))
