"""Exact coordinates on the default v5 integral lift. Units here are 1/18."""

import json
from hashlib import sha256
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
FILES = ROOT / "research/holography/receivers"
PIN = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
JOIN = "3a599b0734dccb36c7b883f4596f3f28225eeebbaa343ae7e8cdcb4375cf5387"
CYCLE = (1597151118, 1597151119, 1597151117, 1597151114, 1597151115, 1597151113)
LEAF = 1597151106
SITES = (*CYCLE, LEAF)


def project(x):
    """Project along (1,0,1,1/9) onto x0=x1 and return 18 times the three coordinates."""
    a, b, c, d = x
    i = 9 * (a - c)
    k = 9 * (b - d) + a - b
    return i, 18 * b - i - k, k


def recover(code):
    """At most one integer preimage with -5 <= x2-x3 <= 2."""
    i, j, k = code
    gap = (k - i + 5) % 8 - 5
    b = (i + j + k) // 18
    a = b + (9 * gap + i - k) // 8
    c = a - i // 9
    x = (a, b, c, c - gap)
    if project(x) != tuple(code):
        raise ValueError("Off the strip lattice")
    return x


def distance(a, b):
    return sum(abs(x - y) for x, y in zip(a, b, strict=True))


def records():
    files = [
        json.loads((FILES / f"{name}.json").read_bytes())
        for name in ("central", "glue", "four")
    ]
    assert all((r["manifest_sha256"], r["joined_sha256"]) == (PIN, JOIN) for r in files)
    central, glue, four = files
    root = ROOT / "cloud/receipts/level202-r13952"
    manifest = (root / "manifest.json").read_bytes()
    assert sha256(manifest).hexdigest() == PIN
    contacts = (root / "catalogue/central.json").read_bytes()
    assert (
        sha256(contacts).hexdigest()
        == central["central_sha256"]
        == json.loads(manifest)["files"]["level202-r13952/catalogue/central.json"][
            "sha256"
        ]
    )
    assert glue["panel"] == four["receivers"]
    return central, glue, four, json.loads(contacts)


def exceptions(glue, four):
    """The near-B list exhausts all records outside far pattern 2."""
    hits = {}
    counts = [0] * 4
    for rec in four["near_b"]:
        key = rec["key"]
        p, q = rec["ports"][4], rec["ports"][6]
        pattern = 0 if p == 3 else 1 if p == 1 else 3 if q == 1 else 2
        if pattern == 2:
            continue
        b = rec["versions"][4]
        # glue.chart puts B and B+ at their anchors. Other exceptional
        # records have (x2,x3)=(D-4,D-4-b) or (D-4-b,D-4).
        if b <= 1:
            x = glue["anchors"][glue["panel"].index(key)]
            gap = x[2] - x[3]
        else:
            assert pattern in (1, 3)
            gap = b if pattern == 1 else -b
        counts[pattern] += 1
        assert key not in hits
        hits[key] = gap
    counts[2] = glue["patterns"][2]
    assert counts == glue["patterns"]
    assert sum(counts) == glue["origins"] == four["rows"]
    return hits


def report():
    central, glue, four, _ = records()
    lifts = {r["key"]: x for r, x in central["report"]}
    z = {h: project(lifts[h]) for h in SITES}
    pairs = [[a, b, distance(z[a], z[b]) // 18] for a, b in combinations(SITES, 2)]
    assert all(distance(z[a], z[b]) == 18 * d for a, b, d in pairs)
    return {
        "exceptional_gaps": exceptions(glue, four),
        "coordinates_times_18": z,
        "pairs": pairs,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
