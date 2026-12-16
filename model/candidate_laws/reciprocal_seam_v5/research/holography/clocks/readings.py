"""The seven v5 journals projected to local interval counts. Standard library only."""

import gzip
import json
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen

HERE = Path(__file__).resolve().parent
RUN = "level202-r13952"
RECEIPTS = HERE.parents[2] / "cloud" / "receipts"
JOB = "20261216-v5-r13952-02"
RELEASE = "20261216-recorded-seam-v5"
CAMPAIGN = "444802462d61062fa3ce4969997db5b008208a4d37e0c8d08a8825509cea250b"
CDN = f"https://dovybzrnzxfo1.cloudfront.net/local-replays/joined-law/{JOB}/observations/{RUN}/journals/"
C, B = 1597151118, 1565594273


def require(ok, what):
    if not ok:
        raise ValueError(what)


def verified(raw, digest):
    require(sha256(raw).hexdigest() == digest, "SHA-256 mismatch")
    return raw


def registration():
    def read(key, digest):
        return json.loads(verified((RECEIPTS / key).read_bytes(), digest))

    campaign = read("campaign.json", CAMPAIGN)
    card = campaign["runs"][RUN]
    doc = read(card["manifest"], card["sha256"])
    require(
        (
            doc["job"],
            doc["law"],
            doc["release"],
            doc["shot"],
            doc["seed"],
            doc["passes"],
        )
        == (JOB, "reciprocal_seam_v5", RELEASE, 0, 2026120202, 1),
        "campaign identity",
    )
    folder = RUN + "/journals/"
    files = doc["files"]

    def local(name):
        return read(folder + name, files[folder + name]["sha256"])

    histories = local("histories.json")
    hist = {r["receiver"]: r for r in histories["records"]}
    for a, r in hist.items():
        require(
            files[folder + str(a) + ".tsv.gz"]["sha256"] == r["histogram_sha256"], a
        )
    reports = local("exchanges.json")
    require(
        histories["exchanges_sha256"] == files[folder + "exchanges.json"]["sha256"],
        "exchanges",
    )
    d = {(a, b): n for a, b, n, _, _ in reports["rows"]}
    require(len(d) == 49 and len(hist) == 7 and d[C, B] == 3728, "panel")
    for a, b, n, p, l in reports["rows"]:
        require(d[b, a] == n and (a == b) == (n == 0) == (p == 3), "reciprocity")
        require(n <= hist[a]["productive_ticks"], "coverage")
        require(
            all(row[4] == l for row in reports["rows"] if row[1] == b), "shared load"
        )
    return doc, hist, d, card["sha256"]


def interval(shell, n):
    """Inclusive owner/commit count and strict ordered same-owner pairs."""
    require(0 <= n < len(shell), "interval")
    points = pairs = 0
    for r in range(n // 2 + 1):
        width = n + 1 - 2 * r
        points += shell[r] * width
        pairs += shell[r] * width * (width - 1) // 2
    return [points, pairs]


def crossing(series, m, D, limit, column):
    x, y, u, v = (column(series[n]) for n in (m, 2 * m, 2 * D, limit))
    return next(
        n for n in range(2 * D, limit + 1) if y * (column(series[n]) - u) > x * (v - u)
    )


def project(folder=None):
    doc, hist, d, manifest = registration()
    out = {}
    selected = {}
    gates = []
    for a, r in sorted(hist.items()):
        name = str(a) + ".tsv.gz"
        if folder is None:
            with urlopen(CDN + name, timeout=60) as f:
                raw = f.read(300000)
        else:
            raw = (Path(folder) / name).read_bytes()
        rows = [
            list(map(int, line.split()))
            for line in gzip.decompress(
                verified(raw, r["histogram_sha256"])
            ).splitlines()
        ]
        limit = r["productive_ticks"]
        require(
            len(rows) == limit + 1
            and all(
                len(row) == 13
                and row[0] == n
                and min(row) >= 0
                and sum(row[1:]) > 0
                and sum(row[10:]) == int(n == 0)
                for n, row in enumerate(rows)
            ),
            "productive versions",
        )
        shell = [sum(row[1:]) for row in rows]
        require(sum(shell) == r["origins"], "origin count")
        # A local partition with no alignment between receivers.
        step = limit // 64
        lengths = {step * 2**j for j in range(7)} | {64, 65, 4096, 4097}
        out[str(a)] = {str(n): interval(shell, n) for n in sorted(lengths)}
        if a == C:
            # Two successful relays. Values on each side of both predicted
            # changes of sign are retained to certify the integer boundaries.
            D = d[C, B]
            m = (limit - 2 * D) // 2
            require(
                (m, limit) == (3248, 13952)
                and 2 * m + D <= hist[B]["productive_ticks"],
                "echo span",
            )
            keep = {m, 2 * m, 2 * D, m + 2 * D - 2, limit}
            series = [[0] * 9]
            for row in rows[1:]:
                series.append(
                    [u + v for u, v in zip(series[-1], row[1:10], strict=True)]
                )

            # A single channel gives a necessary test. The full quadratic
            # certificate in compare.py checks every mixture at the boundary.
            gates = [
                crossing(series, m, D, limit, sum),
                max(
                    crossing(series, m, D, limit, lambda row, i=i: row[i])
                    for i in range(9)
                ),
            ]
            for n in gates:
                keep.update([n - 1, n])
            selected = {str(i): series[i] for i in sorted(keep)}
    return {
        "release": RELEASE,
        "campaign": JOB,
        "campaign_sha256": CAMPAIGN,
        "manifest_sha256": manifest,
        "run": RUN,
        "seed": doc["seed"],
        "shot": 0,
        "crossings": gates,
        "columns": ["owner_versions", "strict_same_owner_pairs"],
        "intervals": out,
        "central_ingress_then_load": selected,
    }
