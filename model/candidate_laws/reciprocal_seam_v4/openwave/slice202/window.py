"""Finite relay opportunities in seven certified Level 202 histories."""

from collections import Counter
from decimal import Decimal
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

OUT = Path(__file__).with_suffix(".json")
RUN = "receipts/level202-r13952/"
PINS = {
    RUN
    + "manifest.json": "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07",
    RUN
    + "level202-central.json": "f2e8ed75e0f4d2d4a1f8f7c642e890257711da709d4f973a49dcca38e531a7b1",
    "ranges.json": "a5e86b452c1ed78188ec8dc4837a34b5af91ecea6ae314af08c95a1dd912fe18",
    "../row_27/common_time.json": "432046b324952599d4bc932f2933b2c35cccd850f77a92c2a7d1f57d586fd2ff",
    "../row_27/score_clock_link.json": "83ea613f6795bac8dc9a4afe5cc9d3b484caf7cd947cab19ddab47e579226b21",
}


def load(name):
    raw = (OUT.parent / name).read_bytes()
    if sha256(raw).hexdigest() != PINS[name]:
        raise ValueError(name)
    return json.loads(raw)


def capacity(d, h, c, peers):
    """Earliest return, last dispatch and sequential round count."""
    length = max(d[c][i] + d[i][c] for i in peers)
    last = min(h[c] - length, *(h[i] - d[c][i] for i in peers))
    return length, last, max(0, 1 + last // length)


def duration(ticks):
    # CODATA 2022 Table XXXIII. The same conversion multiplies every tick.
    return dict(
        intervals=ticks,
        seconds=str(ticks * Decimal("5.391247e-44")),
        standard_uncertainty=str(ticks * Decimal("6.0e-49")),
    )


def read():
    manifest, centre, panel, clock, link = map(load, PINS)
    files = manifest["files"]
    assert (
        files["level202-r13952/level202-central.json"]["sha256"]
        == panel["central"]["receipt_sha256"]
        == PINS[RUN + "level202-central.json"]
    )
    assert (
        files["level202-r13952/level202-central-journal.npz"]["sha256"]
        == centre["journal_file_sha256"]
        == panel["central"]["journal_file_sha256"]
    )
    assert (
        manifest["seed"]
        == centre["base_seed"]
        == panel["central"]["seed"]
        == 2026120202
    )
    assert manifest["release"] == centre["release"] == panel["central"]["release"]
    assert (
        clock["manifest_sha256"] == PINS[RUN + "manifest.json"]
        and clock["panel_sha256"] == PINS["ranges.json"]
    )
    ids, d, h = panel["offsets"], panel["direct_records"], panel["productive_ticks"]
    assert (ids, d, h) == (clock["receivers"], clock["thresholds"], clock["last_entry"])
    base = int(centre["key_offset_base"])
    assert base + ids[0] == int(centre["observer_native_address"])
    assert ids[1:4] == centre["supplier_offsets_by_native_slot"]
    assert h[0] == centre["last_exact_version"] == manifest["last_exact_version"]
    stations = range(len(ids))
    assert all(d[i][j] == d[j][i] for i in stations for j in stations)
    first = max(map(max, d))
    last = min(h[i] - max(d[i]) for i in stations)
    assert [first, last] == clock["common_inclusive"]
    peers = range(1, len(ids))
    period, latest, count = capacity(d, h, 0, peers)
    limits = [min(h[i], h[0] - d[i][0]) for i in peers]
    extra = [max(0, 2 * period - h[0])] + [
        max(0, period + d[0][i] - h[i]) for i in peers
    ]
    winner = max(peers, key=lambda i: d[0][i] + d[i][0])
    histogram = Counter()
    repeatable = set()
    for c in stations:
        others = [i for i in stations if i != c]
        for size in range(1, len(ids)):
            for group in combinations(others, size):
                _, _, n = capacity(d, h, c, group)
                if c == 0:
                    histogram[n] += 1
                if n >= 2:
                    repeatable.add(tuple(sorted((c, *group))))
    top = max(map(len, repeatable))
    gap = link["by_conservation"]
    assert gap["second_B_count"] == 2 * gap["sweeps_to_A"] + 4
    return dict(
        pins=PINS,
        offsets=ids,
        last_entries=h,
        initial_reports=centre["origin_count"],
        observer_zero=duration(h[0]),
        common_inclusive=[first, last],
        common=duration(last - first),
        all_peers=dict(
            period=duration(period),
            latest_start=latest,
            rounds=count,
            bottleneck_offset=ids[winner],
            bottleneck_address=str(base + ids[winner]),
            relay_first=d[0][1:],
            relay_last=limits,
            extra_for_two=extra,
        ),
        subset_counts={str(n): histogram[n] for n in sorted(histogram)},
        largest_repeatable=[
            [ids[i] for i in g] for g in sorted(repeatable) if len(g) == top
        ],
        clock_test=duration(gap["second_B_count"]),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
