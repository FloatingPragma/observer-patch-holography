"""Compare the two seals of a strict pair and audit the booked clock on its block."""

import argparse
import json
from math import cos, pi, sin, sqrt
from pathlib import Path

from scipy.stats import beta

from ..... import engine
from ...coherent_reference.split import measure as split
from ..pair import measure as pair
from ..star import measure as star

OUT = Path(__file__).with_name("readings.json")
A, H = star.A, star.H
J, P = 1553777040, 1553777052
SETTINGS = [(1, 97), (1, 98), (2, 98)]


def acquire(collider):
    pair.authenticate(collider)
    star_data = json.loads(star.OUT.read_text())["archive"]
    assert star.archive(collider) == star_data
    get = pair.l.native(pair.l.ARCHIVE, collider.resolve() / "docs/LSS")
    owners = {}
    get_rows = {}
    for i, x in zip(pair.INDICES, pair.SITES, strict=True):
        key, peers, _, _, r, e = get(i)
        assert x == key
        assert r[1] == 1 and tuple(r[0:2]) == (2 if x == A else 0 if x == H else 1, 1)
        details = dict(
            status=r[22],
            hand=r[33],
            raw=r[40] + 256 * r[41],
            returned=r[42] + 256 * r[43],
        )
        if r[22] == 1:
            assert r[24] == 30 and r[42] - r[40] == 84
            details.update(chart=r[24], trial=r[29], payload=r[2])
        else:
            assert (
                details["hand"] == 255
                and details["raw"] == details["returned"] == 65535
            )
        if x in (A, H):
            depth = [r[j] + 256 * r[j + 1] for j in (8, 10, 12)]
            assert depth[r[3]] == 17 and get(peers[r[3]])[0] in {A, H}
            details.update(
                primary_depth=depth, strict_slot=r[3], home=r[0], primary_flux=e[r[3]]
            )
        owners[str(x)] = details
        get_rows[x] = r
    a, h, recipient = (get_rows[x] for x in (A, H, star.B))
    assert a[45] == h[34] >> 2
    assert a[46] == (h[35] >> 1) + 2 * (h[36] >> 1)
    assert recipient[39] == 16 + 2 * (h[35] & 1) + (h[36] & 1)
    owners[str(A)].update(held_axis=a[45], held_bits=a[46])
    owners[str(H)].update(axes=h[34], joint=list(h[35:37]), collar=h[44])
    owners[str(star.B)].update(receiver_copy=recipient[39])

    # Restrict the comparison to chart and settings actually used by the three grants.
    b = pair.l.BLOCK
    size = json.loads(
        (collider / "docs/LSS/data/observer-directory/index.json").read_bytes()
    )["block"]
    assert size == 32768 and b == 1486
    bins = {key: [0] * 5 for key in SETTINGS}
    for i in range(b * size, (b + 1) * size):
        r = get(i)[4]
        key = r[2], r[40] + 256 * r[41]
        if r[22] != 1 or r[24] != 30 or key not in bins:
            continue
        assert r[42] + 256 * r[43] == key[1] + 84 and r[33] < 16
        counts = bins[key]
        counts[0] += 1
        for j in range(4):
            counts[j + 1] += r[33] >> j & 1
    return dict(owners=owners, chart_30_counts=list(bins.values()))


def journals(edges):
    sites = sorted({x for e in edges for x in e})
    neighbours = {x: set() for x in sites}
    for x, y in edges:
        neighbours[x].add(y)
        neighbours[y].add(x)
    # Local slot relabellings can alter tie breaks, never the seal version.
    ports = [
        list(enumerate(sites.index(y) for y in sorted(neighbours[x]))) for x in sites
    ]
    loads = [2 if x == A else 0 if x == H else 1 for x in sites]
    digest = set()
    for schedule in ("distance", "ascending", "descending"):
        result = engine.simulate(ports, loads, schedule=schedule)
        digest.add(result["journal_sha256"])
    assert len(digest) == 1
    return [
        engine.observer_journal(ports, loads, sites.index(x))["seal_version"]
        for x in (A, H)
    ]


def confidence(bins):
    result = []
    for (payload, n), (size, *hits) in zip(SETTINGS, bins, strict=True):
        intervals = []
        for j, k in enumerate(hits):
            tail = 0.01 / 24
            low, high = beta.ppf(tail, k, size - k + 1), beta.ppf(
                1 - tail, k + 1, size - k
            )
            theta = (5 - sqrt(5)) * pi / 12 * (n + 84 * (j // 2))
            predicted = 1 / 6 + (cos if j % 2 == 0 else sin)(theta) / (4 * sqrt(3))
            assert low < predicted < high
            intervals.append([round(float(v), 8) for v in (low, high)])
        result.append(intervals)
    assert result[0][0][0] > max(group[0][1] for group in result[1:])
    return result


def conditional():
    # Reuse the same two-stock echo, not the other geometry or outcome counts.
    _, terms, echo, receiver, pulses = split.apparatus()
    assert [r[3:] for r in pair.native.columns() if r[:3] == ["repair", 6, 0]] == terms
    cases = {}
    for name, delta, flag in [
        ("matched", 0, False),
        ("extra_H", 1, False),
        ("extra_A", -1, False),
        ("grant_disclosed", 1, True),
    ]:
        bins = [
            split.counts(echo, receiver, p, delta / 36, mark_blank=flag) for p in pulses
        ]
        cases[name] = [round(split.score(b), 12) + 0.0 for b in bins]
    return cases


def run(source):
    owners = source["owners"]
    assert [owners[str(x)]["status"] for x in (A, H)] == [3, 1]
    assert {int(x) for x, r in owners.items() if r["status"] == 1} == {H, J, P}
    edges = [(pair.SITES[i], pair.SITES[j]) for i, j in pair.EDGES]
    other = [(x, y) for x, y, *_ in json.loads(star.OUT.read_text())["links"]]
    horizons = [journals(links) for links in (edges, other)]
    assert all(h == a + 1 for a, h in horizons)

    # Extra recorded loads on s=(1,1) compared to b=(2,0).
    def contrast(ta, th):
        return (ta + th) - (2 * ta + 0 * th)

    separate = [contrast(a, h) for a, h in horizons]
    reunited = [contrast(max(a, h), max(a, h)) for a, h in horizons]
    assert separate == [1, 1] and reunited == [0, 0]
    return dict(
        release=pair.l.RELEASE,
        run=pair.l.RUN,
        manifest_sha256=pair.l.MANIFEST,
        directory_sha256=pair.l.INDEX,
        block=pair.l.BLOCK,
        source=source,
        chart_30_intervals=confidence(source["chart_30_counts"]),
        scope="Archive hands, closed-copy catalogue seals, supplied unequal-count detector controls.",
        seal_counts_A_H=horizons,
        separate_seal_contrast=separate,
        matched_residence_contrast=reunited,
        split_sensitivity=conditional(),
        measured_load_price=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Use assertions")
    text = json.dumps(run(acquire(args.collider)), indent=2) + "\n"
    if args.verify:
        assert OUT.read_text() == text
    else:
        OUT.write_text(text)
