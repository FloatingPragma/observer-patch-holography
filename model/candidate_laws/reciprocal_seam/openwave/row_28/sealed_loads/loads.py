"""Distinguishable sampled load lists in the native sealed journal."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import combinations
import json
from math import comb, log
from pathlib import Path

import numpy as np

from .... import engine
from ..charge_routes import measure

HERE = Path(__file__).resolve().parent
RUNS = measure.RUNS
CENSUS = 20 * 4**202
PREFIX = RUNS / "level202-r7904/level202-central.json"
INDEX_HASH = "dd98ef3fee08a642666aa16e93f2113458f986dc3bd88e3c99f010314e80107a"
PREFIX_HASH = "8774e4f45dccb4a7ad942af396e649c7e0593d7b905d9a0d9d054588652500da"


def count(inventory):
    a, b, c = inventory
    return comb(a + b + c, a) * comb(b + c, b)


def decode(journal, through=None):
    known = {journal["owner"]: journal["initial_load"]}
    for v in journal["versions"]:
        if through is not None and v["version"] > through:
            break
        for d in v["deliveries"]:
            assert d["supplier_version"] + 1 == v["version"]
            for origin, value in d["readings"]:
                assert origin not in known and value in (0, 1, 2)
                known[origin] = value
    return known


def compare(ports, loads, packed, receiver):
    journal = engine.observer_journal(ports, loads, receiver)
    r = decode(journal)
    assert r == {
        j: (int(w) >> 2) & 3 for j, w in enumerate(packed[receiver]) if w != 65535
    }
    return journal, r


def small(row, archive=None):
    level = row["level"]
    assert row["seed"] == 2026120113 and level in (1, 2)
    folder = f"level{level}"
    file = RUNS / row["archive"]
    assert measure.digest(file) == row["archive_sha256"]
    if archive:
        measure.authenticate(archive / folder)
        assert measure.digest(archive / folder / file.name) == row["archive_sha256"]
    with np.load(file) as z:
        ports, loads = engine.native_inputs(
            z["neighbors"], z["reverse"], z["primary_rows"]
        )
        packed = z["first_receipts"]

    def check(owner, dist, slots):
        expected = packed[owner]
        arrived = expected != 65535
        assert np.array_equal(arrived, dist != engine.UNREACHABLE)
        items = 16 * dist[arrived] + 4 * np.array(loads)[arrived] + slots[arrived]
        assert np.array_equal(expected[arrived], items)

    for schedule in ["distance", "descending"]:
        result = engine.simulate(ports, loads, schedule=schedule, on_owner=check)
        assert result["journal_sha256"] == row["journal_sha256"]
    peer = ports[0][0][1]
    home, actual = compare(ports, loads, packed, 0)
    other, shared = compare(ports, loads, packed, peer)
    assert actual == shared
    # Preserve both receivers' own readings and all counts.
    a, b = next(
        (a, b)
        for a, b in combinations(sorted(set(actual) - {0, peer}), 2)
        if actual[a] != actual[b]
    )
    swap = loads.copy()
    swap[a], swap[b] = swap[b], swap[a]
    control = engine.observer_journal(ports, swap, 0)
    after = decode(control)
    assert after == decode(engine.observer_journal(ports, swap, peer))
    assert {i for i in actual if actual[i] != after[i]} == {a, b}
    counts = Counter(actual.values())
    assert counts == Counter(after.values())
    early = min(int(packed[0, j]) >> 4 for j in (a, b)) - 1
    assert decode(home, early) == decode(control, early)
    assert decode(home, early + 1) != decode(control, early + 1)
    inventory = [counts[i] for i in range(3)]
    m = count(inventory)
    return dict(
        level=level,
        seed=row["seed"],
        receiver_and_neighbour=[0, peer],
        seal_versions=[home["seal_version"], other["seal_version"]],
        components=row["component_sizes"],
        matched_receipt_cells=int(packed.size),
        whole_journal_sha256=row["journal_sha256"],
        archive_sha256=row["archive_sha256"],
        manifest_sha256=measure.LEVELS[folder],
        inventory=inventory,
        placements=str(m),
        log_placements_per_sphere_owner=round(log(m) / len(loads), 12),
        changed_addresses=[a, b],
        first_detected_by_receiver=early + 1,
    )


def lower_log(x):
    t = (x - 1) / (x + 1)
    assert 0 < t < 1
    return 2 * sum(t**k / k for k in range(1, 60, 2))


def bound(prefix_size):
    n = CENSUS
    m = Q(93, 100) * n - prefix_size
    delta = Q(1, 100000)
    typical = Q(2, 7) - delta
    h = lower_log(Q(7, 5)) + Q(2, 7) * lower_log(Q(5))
    assert (n + 1) < 2**410 and 2 * m * delta**2 > 400
    assert m * h - 820 > Q("0.74056") * n
    rare = lower_log(Q(7, 5)) + typical * lower_log(Q(5))
    assert m * rare > Q("0.74055") * n
    assert Q("0.00005") * n - 820 > 400
    assert Q(1, 10**104) + 3 * Q(10, 27) ** 400 < Q(1, 10**100)
    assert Q("0.7405") - Q("1.6309682414") / 4 > Q("0.33275")
    return dict(
        sphere_owners=str(n),
        iid_load_entropy_nats=round(float(h), 12),
        mean_conditional_nats_per_owner_exceeds="0.74056",
        likely_fixed_inventory_nats_per_owner_exceeds="0.7405",
        exceptional_probability_below="1e-100",
        insufficient_memory_success_exponent_exceeds="0.33275",
    )


def result(archive):
    index = RUNS / "manifest.json"
    assert measure.digest(index) == INDEX_HASH and measure.digest(PREFIX) == PREFIX_HASH
    release = json.loads(index.read_text())
    summary = json.loads(PREFIX.read_text())
    assert release["release"] == summary["release"] == measure.RELEASE
    for folder in [RUNS, archive] if archive else [RUNS]:
        measure.authenticate(folder / "level202-r7904")
    assert sum(summary["load_counts"]) == summary["origin_count"] > 367001
    assert not summary["closure_certified"]
    return dict(
        design_sha256=measure.digest(HERE / "DESIGN.md"),
        release=measure.RELEASE,
        index_sha256=INDEX_HASH,
        replays=[small(row, archive) for row in release["runs"][:2]],
        prefix=dict(
            manifest_sha256=measure.LEVELS["level202-r7904"],
            summary_sha256=PREFIX_HASH,
            observed=summary["origin_count"],
            version=summary["last_exact_version"],
            sealed=False,
        ),
        bound=bound(summary["origin_count"]),
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data = result(args.archive)
    out = HERE / "receipts.json"
    if args.write:
        with out.open("x") as f:
            f.write(json.dumps(data, indent=2) + "\n")
    else:
        assert data == json.loads(out.read_text())
        print("Seals, addresses, controls and bounds reproduced.")
